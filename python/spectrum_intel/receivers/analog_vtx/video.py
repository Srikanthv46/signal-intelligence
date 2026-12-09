"""Analog FM video (PAL / NTSC composite) -> a picture, one frame per block.

A *streaming* demodulator for a VTX that ``detect()`` already found: build it
from the detection, then feed it consecutive (or non-contiguous) IQ blocks;
every block that holds a vertical sync gives one full-height frame: luma, and
colour when the VTX sends a colour burst.

    demod = FieldDemodulator.from_fields(signal_fields)    # report decoded.fields
    demod = FieldDemodulator.from_emission(emission)       # detect() output
    frame = demod.process(iq, fs, fc)   # -> VideoFrame(image uint8 [2 x lines, 720], meta, rgb) or None

Per block:
  1. slice the VTX band (occupied band + BAND_MARGIN: a strong neighbour just outside the VTX's
     own band, e.g. a hopping control link, would otherwise capture the FM discriminator) and
     FM-discriminate it (Hz) from the low-passed lag-1 product (each phase step weighted by its
     power, so the FM clicks below threshold count little; colour uses the plain discriminator,
     whose subcarrier this filter would attenuate); flip so the sync tip is the minimum; low-pass
     to the luma bandwidth;
  2. line clock, as an H-PLL over the block (blocks need not be contiguous, so each is timed on
     its own): the sync phase from the line-folded waveform at the detector's rate, then every
     line's sync leading edge (placed by the 4.7 us sync box, timed by a short step filter) and a
     robust straight-line fit t_n = t0 + n T; a weak block's fit is weighted against the
     detector's rate (+-PRIOR_PPM);
  3. interference: steady tones on the video that are not line-locked (a drone's DC-DC ripple
     on the VTX: diagonal stripes) are found in the block spectrum (TONE_DB over the local
     median, >= TONE_LOCK_HZ from any multiple of fl/2), confirmed on the sync tips and back
     porches (picture content is absent there: a picture component is not a tone), their
     amplitude and phase fitted per TONE_WIN_S window on those blanking samples, and subtracted
     (meta "tones_hz");
  4. resample every line's active part onto a fixed grid -> raster (all lines of the block);
  5. levels as a TV: black = back-porch (blanking) level (+ NTSC setup), white from the sync
     depth (sync tip and porch: medians over every line's samples, LEVEL_MEDIAN: below the FM threshold clicks pull
     a mean toward the band centre, the sync tip most, and the picture went dark) (PAL 700 mV / 300 mV, NTSC 100 IRE / 40 IRE): steady from block to block (a
     picture's own white never sets it). A picture whiter than SYNC_COMPRESSED_MONO x that white
     has a compressed sync: its 99.5th percentile is the white then;
  6. vertical sync and field parity: broad-pulse lines (first or second half of the line below
     mid sync) form the field-sync run; a run starting with a full broad line is field 1 (odd),
     one starting mid-line is field 2 (even). Every field instance in the block follows from it
     (field 1 -> field 2: (L-1)/2 lines, field 2 -> field 1: (L+1)/2; a progressive camera has
     the same parity every field). The frame: the field with the most active lines in the block
     (primary) on its rows, the adjacent field on the other rows (2:1 interlace, field 1 on the
     even rows), weave where the two agree and the primary's line average where they differ
     (motion-adaptive, WEAVE_LO..WEAVE_HI), lines outside the block interpolated: a stable,
     full-height picture whatever the block's phase in the frame. No run of the right length: the field sync by
     level (_vbi_level, a weak VTX), then the loose test (_vbi_loose). Each run is moved to the best of +-1
     half-line by the whole field-sync pattern (_vbi_refine: the parity hangs on it), and the pattern is also
     matched at every half-line (_vbi_match, with the next field's sync 625 / 525 half-lines on): it wins when the
     threshold runs disagree with it (below the FM threshold they missed or misplaced the field sync in about half
     the blocks of a -1 dB synthetic VTX); the half-line levels from VBI_GRID samples per line;
  6b. interference bursts (Wi-Fi on the channel: slice power HIT_DB over its median) are refilled from
     CONCEAL_LINES earlier once the line clock is known, and their lines left out of the frame (the other field's
     lines fill the rows); edges jittering CLOCK_JIT_US or more: the detector's line rate;
  7. noise = robust spread of the flat sync tip / (white - black) (meta "noise"); above NOISY
     (about 5 dB in-band SNR, where FM clicks dominate) the lines are low-passed to NOISY_LUMA_HZ along the line
     (FM noise grows with frequency) and 3x3-median filtered, 5x5 above NOISY_HARD (dense clicks merge into blobs);
     frame rows a long burst left with neither field (runs over HOLD_GAP rows) are held from the last frame (meta
     "held_rows") instead of one line smeared down the frame. A denoised frame whose two fields' detail does not
     agree (_field_detail below NO_PICTURE, meta "picture_score": noise only) is replaced by the last frame for up to
     HOLD_MAX blocks (meta "held_frame"), else its noise is calmed to grey; interlaced / progressive is learnt on
     clean blocks only.

Colour (``rgb``, NTSC and PAL), on the frame's lines:
  8. the discriminator output low-passed to 5.8 MHz (keeps the chroma band, drops the 6.5 MHz
     audio subcarrier) is sampled on a line-locked grid of 1024 per line and mixed down with
     the line-locked subcarrier (NTSC 227.5 x fl, PAL 283.7516 x fl), then low-passed to 1 MHz
     -> complex chroma;
  9. per line, the burst phasor (mean over the burst gate), averaged over the +-3 nearest lines of
     the same parity (as a TV's burst PLL: a weak VTX gives a noisy burst on every line), is the
     phase reference (the gate tried at BURST_SHIFT_US after the standard's, strongest kept: cameras
     differ); PAL: the reference is the mean of the line's and the previous line's
     (the +-45 deg swing cancels), the swing's sign gives the V switch (+V on the lines whose burst
     is at +135 deg, ITU-R BT.470), and U, V are averaged
     over two lines (delay line);
 10. levels from the sync depth as in step 5; saturation from the burst (ACC): the burst stands
     for 20 IRE / 150 mV. A luma (chroma removed) whiter than SYNC_COMPRESSED x that white has a
     compressed sync (a weak VTX near the FM threshold): the depth is then scaled to the picture;
 11. Y = the line minus the re-modulated chroma; YUV -> RGB; above NOISY, Y is filtered as in step 7 and U, V are
     3x5-median filtered; the frame assembled as in step 6; saturation x the chroma's Wiener gain
     (r^2 - 1) / (r^2 - 1 + COLOR_GAIN_K), r the per-line burst / off-subcarrier ratio (meta "color_gain"): noisy
     colour fades to grey instead of confetti (grey is closer to the truth below r ~2);
 12. colour killer: rgb is None unless the field's burst, coherently averaged over the lines
     (lag-2 products, so slow phase drift and the PAL swing do not cancel it), is at least
     BURST_MIN times the same measure 1 MHz below the subcarrier, and the noise is at most
     NOISY_COLOR.

2 M samples at 61.44 MSps (32.5 ms) hold about 1.6 fields.
Ported from signal-vault's sigint demodulator; depends on spectrum_intel.core only.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.ndimage import convolve1d, median_filter, uniform_filter1d
from scipy import fft as sfft
from scipy.signal import firwin, oaconvolve

from spectrum_intel.core.dsp import Channelizer

# per standard: active-video start after the sync leading edge and its length, back-porch window
# (black level), active lines per field, nominal line rate, lines per frame, first active line of
# field 1 after the first line of its field-sync run (PAL line 23 = 22 after line 1; NTSC line 22 =
# 18 after line 4; field 2 starts one line later, after the half-line offset), broad-pulse half-lines
# per field sync (PAL 2.5 lines, NTSC 3)
STANDARDS = {
    "ntsc": dict(active_us=(10.9, 52.6), porch_us=(8.0, 9.2), lines=240, fl=15734.264, frame=525, first=18,
                 broad=6),
    "pal": dict(active_us=(10.2, 53.0), porch_us=(8.5, 10.0), lines=288, fl=15625.0, frame=625, first=22,
                broad=5),
}
WIDTH = 720
# colour: subcarrier / line rate, burst gate (us after the sync edge), burst amplitude as a fraction
# of the sync depth (NTSC 20 IRE / 40 IRE; PAL 150 mV / 300 mV), white and black above blanking as
# multiples of the sync depth (NTSC 100 IRE and 7.5 IRE setup / 40 IRE; PAL 700 mV / 300 mV)
CHROMA = {
    "ntsc": dict(k=227.5, burst_us=(5.6, 7.6), burst_per_sync=0.5, white_per_sync=2.5, black_per_sync=0.1875),
    "pal": dict(k=283.7516, burst_us=(5.9, 8.0), burst_per_sync=0.5, white_per_sync=7 / 3, black_per_sync=0.0),
}
LINE_GRID = 1024        # samples per line for the chroma
BURST_MIN = 4.0         # field burst / off-subcarrier amplitude (coherent over the field) for colour
BURST_HOLD = 3.0        # ... once colour is on (the previous block had it), kept down to this (hysteresis, as a
                        # TV's colour killer: a weak block between colour blocks stays in colour, no grey flicker)
SWING_MIN = 0.35        # PAL: or the burst's line-to-line swing (|mean of (-1)^l unit(zb[l] zb*[l-1])|: 1 for a
SWING_HOLD = 0.25       # +-45 deg PAL burst, 0 for anything the same on every line: sync ringing, edges; ~0.04 noise)
                        # at least this (hold: once colour is on). A camera with a half-amplitude burst behind a
                        # ringing sync edge has a field burst of 1.6-2.7 (a monochrome VTX: up to 1.6) but swing 0.8
BURST_SMOOTH = 3        # phase reference: mean burst of +-3 same-parity lines (a TV's burst PLL)
BURST_SHIFT_US = (0.0, 0.2, 0.4)   # burst gate offsets tried (us) after the standard gate
PRIOR_PPM = 2.0         # line rate: the detector's measurement, as a prior of this width (ppm)
CLOCK_JIT_US = 0.65     # ... the prior's rate alone when the sync edges jitter this much (us, robust)
SYNC_W_US = 5.1         # weak block: line start = folded sync trailing edge - this (us) until a clean block measured it
RISE_GATE = 0.35        # ... weak: sync-tip noise / sync depth of the folded line above this (clean blocks 0.28-0.31)
PIC_W_US = {"pal": 10.0, "ntsc": 9.1}   # ... line start to the picture (the step out of the back porch, us), until a
                        # clean block measured it (testdata: PAL 9.9-10.2, NTSC 9.0-9.6)
PIC_STEP = 0.25         # ... a clean block's picture step counts if this fraction of the sync depth
BLANK_SPAN_US = 7.0     # weak block: the line start searched this far (us) around the edge fit (blanking template)
BLANK_AGREE_US = 1.0    # ... the sync trailing edge sets it if within this (us) of the template's
BLANK_FINE_US = 0.5     # ... else the template, then the sync trailing edge from there if within this (us)
SYNC_COMPRESSED = 1.3   # colour: luma white / the sync depth's white above which the sync is compressed
SYNC_COMPRESSED_MONO = 1.45   # luma only (chroma peaks included): the same test
NOISY = 0.09            # sync-tip noise / (white - black) above which the field is 3x3-median filtered
NOISY_LUMA_HZ = 3.5e6    # ... and the luma low-passed to this along the line (FM noise grows with frequency)
NOISY_LUMA_TAPS = 15
NOISY_WHITE = True        # noisy: the span the wider of the sync-depth and the picture's own (white - black)
NOISY_WHITE_PCT = 95.0     # ... compressed sync: the picture white from this percentile of the denoised picture
NOISY_WHITE_Q = 0.76       # ... which sits this far up the black-white span (clean 2026-12-05 flight frames: 0.73-0.78;
                           # at 1.0 a weak frame came out over-bright, mid-grey at 0.67 vs 0.48, the sky clipped white)
NO_PICTURE = 0.15          # noisy: field-to-field detail correlation below this = no picture, only noise (flight: noise
                           # 0.03-0.11, weak pictures 0.22 up); the last frame is held (HOLD_MAX blocks), else calmed
HOLD_MAX = 5
NO_PICTURE_DIM = 0.35      # ... the noise's contrast about its mean (grey, not black: no dark frame, no glare)
NOISY_HARD = 0.3        # ... a 5x5 median above this (dense clicks merge into blobs a 3x3 median keeps)
COLOR_GAIN_K = 2.0       # soft colour killer (chroma Wiener gain), 0: off
NOISY_COLOR = 0.25      # ... above which colour is killed (synthetic scenes: grey is then closer to the truth)
BAND_MARGIN = 1.5e6     # slice half-width = half the occupied band (or the sync offset) + this
GUARD_IN_HZ = 5.0e6     # band edge: a neighbour above (core PSD - GUARD_DB) beyond this offset (and the
                        # VTX's own occupied edge) narrows
GUARD_DB = 4.0          # ... that side of the slice to just inside it (the chroma's lower FM sideband
                        # reaches -6.2 MHz: cut only for a neighbour that would capture the FM anyway)
GUARD_Q = 0.15          # ... measured in the frames where the VTX is at its other extreme (this fraction)
GUARD_FLOOR_DB = 3.0    # ... and this far over the slice's noise floor (M2M4: noise alone is no neighbour), or over the core
TONE_DB = 15.0          # interference tone: spectrum peak over the local median (dB)
TONE_LOCK_HZ = 1500.0   # ... and at least this far from any multiple of fl/2 (picture content)
TONE_BAND_HZ = (30e3, 3.2e6)
TONE_MAX = 6
TONE_WIN_S = 2e-3       # amplitude / phase fitted per window on the blanking (the ripple drifts)
TONE_REFINE_S = 0.25e-3 # ... then corrected per window from all samples (_refine_tracks)
TONE_BLANK_MIN = 0.5    # blanking-fitted amplitude / spectrum amplitude needed (else picture content)
TONE_BLANK_MAX = 3.0    # ... and at most this (its mean over the block: a ripple that moves the camera's own sync
                        # with it reads ~2x on the blanking, live 2026-12-01; _refine_tracks then sets the amplitude)
VBI_AGREE = 0           # field sync: a threshold run counts if this many half-lines from the whole pattern's (+-1 kept the
                        # threshold's parity: noisy strong blocks right 46 / wrong 11 of 60, the pattern's 47 / 10)
VBI_DEPTH = 0.35        # field-sync threshold: this fraction of the sync depth below black (broad pulses of an
                        # AC-coupled VTX sag above the line-sync tip: the weak 1.2 GHz VTX's sit at 0.36 of it)
EQ = True               # blind constant-modulus equaliser on the VTX slice before the discriminator (multipath)
EQ_TAPS = 9             # ... FIR taps at the slice rate (+-4 samples, ~+-270 ns at 15 MSps)
EQ_MU = 0.1             # ... block-LMS step (normalised by the block's input power x taps)
EQ_BLOCK = 128          # ... samples per update (tracks fading of a few hundred Hz)
EQ_PASSES = 2           # ... passes over the block (the first converges, the second is the output)
EQ_CLIP = 4.0           # ... |output|^2 clipped in the error (an interference burst cannot blow it up)
EQ_SKIP = 3.0           # ... blocks whose power is this far from the median are not adapted on
EQ_GATE_DB = 0.8        # ... only on a frequency-selective slice: the envelope's mean per instantaneous-frequency bin
                        # spread over this (dB). AWGN (synthetic, any SNR) <= 0.4; the weak 1.2 GHz VTX 1.2; PAL bench
                        # and flight 3-8 (multipath, the front end's own response)
EQ_GATE_BINS = 24
EQ_GATE_AVG = 16        # ... frequency and power averaged over this many samples first
HIT_DB = 10.0           # interference burst (Wi-Fi on the VTX channel): slice power, averaged over HIT_AVG_US, this far
HIT_AVG_US = 2.0        # ... over its median (an FM VTX is constant-envelope; fading stays under ~7.5 dB) captures the
HIT_PAD_US = 2.0        # ... discriminator: those samples (+- HIT_PAD_US) are refilled from CONCEAL_LINES earlier (the
CONCEAL_LINES = {"pal": 4, "ntsc": 2}   # subcarrier repeats there: PAL 4 x 283.75, NTSC 2 x 227.5 cycles) and the
                        # hit lines are left out of the frame (the other field's lines fill them)
HOLD_GAP = 8            # ... frame rows in a run longer than this that neither field fills: held from the last frame
TONE_AMP_HZ = 1000.0    # spectrum amplitude: the energy within +-this of the peak
HARM_SNR = 3.0          # a tone's harmonic is removed when its fit is this many times the fit noise
HARM_BINS = 64          # synchronous-average bins per ripple cycle (harmonics to 31, no aliasing)
HARM_TRACK = 20.0       # ... a harmonic this strong is tracked per TONE_REFINE_S window
VBI_LEVEL = (0.6, 0.45)  # field sync by level (_vbi_level): broad half-lines' median level (of the sync depth below black)
LEVEL_MEDIAN = True      # sync / black levels: median over every line (else the fold's mean)
VBI_MATCH = True         # field sync also by the whole pattern at every half-line (_vbi_match), it wins on disagreement
VBI_MATCH_Z = 8.0        # ... its peak this many robust deviations over the median score
VBI_MATCH_MAD = 0.03     # ... the robust deviation at least this (picture half-lines clip to a flat score)
VBI_MATCH_CLIP = -0.25   # ... levels clipped here below black (picture next to the blanking does not score)
VBI_MATCH_MIN = 0.3      # ... and the broad - equalising mean at least this (of the sync depth)
VBI_REFINE = True        # field sync position refined by the whole pattern (_vbi_refine)
VBI_GRID = 256           # field sync: samples per line of the half-line tests
VBI_LEVEL_PRE = 4        # ... all >= [0] and >= [1] above the max of this many half-lines before, or after
VBI_LOOSE = (0.45, 0.25, 0.35)    # field sync when the strict test finds none: `broad` half-lines whose low-fraction
                                  # mean >= [0] and min >= [1], the 2 half-lines each side < [2] (a noisy field sync)
WEAVE_LO, WEAVE_HI = 0.04, 0.12   # |weave - line average| (of white - black): full weave .. full average
# comb Y/C separation: in the line-locked demodulated chroma, luma detail near the subcarrier flips sign
# every COMB_STEP lines (PAL 2 x 283.7516 = 567.5, NTSC 227.5 cycles) while the colour does not (the
# PAL V switch is the same 2 lines apart): the mean over those lines cancels it (cross-colour) and
# halves the chroma noise power. Adaptive: a neighbour whose luma (smoothed over COMB_SMOOTH grid
# samples) differs by COMB_LO..COMB_HI of white - black counts fully .. not at all (vertical edges)
ELA_MAX = 2             # interpolated rows follow the edge direction (+-ELA_MAX pixels) found on the luma
ELA_BIAS = 0.02         # ... a slanted direction must beat the vertical one by this much (of white - black) per pixel
# edge-preserving noise reduction on the frame (_guided: a guided filter, box (2 ry + 1) x (2 rx + 1)):
# U, V guided by the luma (colour noise is not luma-shaped: it averages out, colour edges at luma edges
# stay), the luma by itself with eps = (LUMA_GF_K x the sync-tip noise)^2 (a clean VTX is barely touched)
CHROMA_GF = (3, 6, 0.03 ** 2)
LUMA_GF = (2, 2)
LUMA_GF_K = 2.0
COMB_STEP = {"pal": 2, "ntsc": 1}
COMB_LO, COMB_HI = 0.05, 0.12
COMB_SMOOTH = 9
COMB = True


@dataclass
class VideoFrame:
    image: np.ndarray                    # uint8 [rows, WIDTH], 0 = black (luma, chroma included)
    meta: dict = field(default_factory=dict)
    rgb: np.ndarray | None = None        # uint8 [rows, WIDTH, 3], None: no colour burst (or color=False)


def fm_discriminate(y: np.ndarray, fs: float) -> np.ndarray:
    """Instantaneous frequency (Hz) of a complex baseband signal."""
    return np.angle(y[1:] * np.conj(y[:-1])) * (fs / (2 * np.pi))


def fm_discriminate_weighted(y: np.ndarray, fs: float, cutoff_hz: float = 6e6, ntaps: int = 7) -> np.ndarray:
    """Instantaneous frequency (Hz) from the low-passed lag-1 product y[n] y*[n-1]: each sample's
    phase step is weighted by its power, so the low-amplitude samples where noise spins the phase
    (FM clicks below threshold) count little. Same output as fm_discriminate on a clean signal."""
    y = np.asarray(y, np.complex64)
    z = y[1:] * np.conj(y[:-1])
    h = firwin(ntaps, min(cutoff_hz / (fs / 2), 0.99)).astype(np.float32)
    c = ntaps // 2                                    # symmetric FIR, direct in complex64 (fastest)
    zp = np.pad(z, c)
    zf = h[c] * z
    for i in range(c):
        zf += h[i] * (zp[i:i + len(z)] + zp[2 * c - i:2 * c - i + len(z)])
    return np.angle(zf) * (fs / (2 * np.pi))


def lowpass(x: np.ndarray, fs: float, cutoff_hz: float, ntaps: int = 31) -> np.ndarray:
    h = firwin(ntaps, min(cutoff_hz / (fs / 2), 0.99))
    return oaconvolve(x, h, mode="same")


class FieldDemodulator:
    def __init__(self, center_hz: float, line_rate_hz: float, standard: str = "ntsc",
                 sync_hz: float | None = None, bw_hz: float | None = None, polarity: str = "sync_low",
                 color: bool = True):
        self.std = "pal" if str(standard).lower() == "pal" else "ntsc"
        self.p = STANDARDS[self.std]
        self.center_hz = float(center_hz)
        self.sync_hz = float(sync_hz if sync_hz is not None else center_hz)
        self.own_hb = max((bw_hz or 12e6) / 2, abs(self.sync_hz - self.center_hz))   # the VTX's own edge
        self.half_bw = self.own_hb + BAND_MARGIN
        self.rate0 = self.rate = float(line_rate_hz)   # rate0: the detector's measurement (sub-ppm)
        self.polarity = -1.0 if polarity == "sync_high" else 1.0
        self.color = bool(color)
        self._timing = None                            # set by raster(), used by chroma()
        self._progressive = None                       # learnt from blocks with two field syncs
        self._tracks, self._harm, self._e1 = [], None, []    # interference tones of the last block
        self._color_on = False                         # the colour killer's state (BURST_HOLD hysteresis)
        self._dropout = np.zeros(0, bool)              # per line of the last block: the signal dropped out
        self._hit = None                               # per discriminator sample of the block: interference burst
        self._clk = None                               # (t0, T) of the last block
        self._sync_w = SYNC_W_US * 1e-6                # line start to sync trailing edge (s), learnt on clean blocks
        self._pic_w = PIC_W_US[self.std] * 1e-6        # line start to the picture (s), learnt on clean blocks
        self._hold = None                              # frame rows of this block with no field to fill them (long burst)
        self._last = None                              # (luma, rgb) of the last frame: those rows are held from it
        self._held = 0                                 # blocks in a row shown as the last frame (no picture)

    @classmethod
    def from_fields(cls, f: dict) -> "FieldDemodulator":
        """From a report signal's decoded.fields (analog_vtx plugin)."""
        bw = f.get("bw_mhz")
        return cls(center_hz=float(f["center_mhz"]) * 1e6, line_rate_hz=float(f["line_rate_hz"]),
                   standard=f.get("standard", "ntsc"),
                   sync_hz=float(f["sync_tip_mhz"]) * 1e6 if f.get("sync_tip_mhz") else None,
                   bw_hz=bw * 1e6 if bw else None, polarity=f.get("polarity", "sync_low"))

    @classmethod
    def from_emission(cls, e) -> "FieldDemodulator":
        """From a detect() Emission."""
        return cls.from_fields({**e.features, "center_mhz": e.features.get("center_mhz", e.center_mhz)})

    def in_band(self, fs: float, fc: float) -> bool:
        return abs(self.center_hz - fc) + 2e6 < fs / 2

    # ------------------------------------------------------------------
    def process(self, iq: np.ndarray, fs: float, fc: float, ch: Channelizer | None = None) -> VideoFrame | None:
        if not self.in_band(fs, fc):
            return None
        hb = min(self.half_bw, fs / 2 - abs(self.center_hz - fc))
        if ch is None:   # the block trimmed to a fast FFT length (<= 1 % shorter): an awkward length costs 2-5x
            iq = np.asarray(iq, np.complex64)
            ch = Channelizer(iq[:_fast_len_below(len(iq))], fs, fc)
        y, ofs = ch.slice(self.center_hz, hb, _fast_fs(ch.L, fs, min(fs, max(2.4 * hb, 8e6))))
        eq = (0.0, False)                              # (spread dB, applied)
        y_raw = y
        hit = _hits(y, ofs)                            # interference bursts (Wi-Fi on the channel)
        if EQ:
            y, *eq = _cma(y, hit)
        dw = fm_discriminate_weighted(y, ofs) * self.polarity
        d = lowpass(dw, ofs, 4.8e6, 31).astype(np.float32)
        lo_e, hi_e = self._guard_edges(y, ofs, hb, hit)
        if lo_e > -hb or hi_e < hb:                    # a strong neighbour at a band edge: cut that side
            c2, hb2 = self.center_hz + (lo_e + hi_e) / 2, (hi_e - lo_e) / 2
            y, ofs = ch.slice(c2, hb2, _fast_fs(ch.L, fs, min(fs, max(2.4 * hb2, 8e6))))
            y_raw = y
            hit = _hits(y, ofs)
            if EQ:
                y, *eq = _cma(y, hit)
            dw = fm_discriminate_weighted(y, ofs) * self.polarity
            d = lowpass(dw, ofs, 4.8e6, 31).astype(np.float32)
        self._hit = None if hit is None else hit[:-1] | hit[1:]        # per discriminator sample
        img, meta = self.raster(d, ofs, dw, y_raw if eq[1] else None)
        if img is None:
            return None
        meta.update(standard=self.std, center_mhz=round(self.center_hz / 1e6, 3),
                    band_mhz=[round(lo_e / 1e6, 2), round(hi_e / 1e6, 2)], eq_db=round(float(eq[0]), 1),
                    equalized=bool(eq[1]))
        rgb = None
        if self.color:
            # chroma from the plain discriminator: the weighted one's short filter attenuates the
            # subcarrier against the noise (and chroma is killed where clicks matter, NOISY_COLOR);
            # luma from the weighted one (fewer clicks), its own chroma removed; 5.8 MHz keeps the
            # chroma band and drops the audio subcarrier (6.5 MHz)
            cut = min(5.8e6, 0.45 * ofs)
            # NTSC chroma from the slice as received: the equaliser's residual (time-varying) response puts phase
            # errors on the subcarrier that NTSC shows as hue (a yellow wall magenta); PAL's delay line cancels
            # them, and there the equalised chroma loses its multipath bands
            d0 = self._conceal(fm_discriminate(y if self.std == "pal" else y_raw, ofs) * self.polarity, ofs)
            rgb, cmeta = self.chroma(lowpass(d0, ofs, cut, 95).astype(np.float32), ofs,
                                     lowpass(self._conceal(dw, ofs), ofs, cut, 95).astype(np.float32),
                                     check_noise=self.std != "pal" and bool(eq[1]))
            meta.update(cmeta)
        if self._hold is not None and self._hold.any() and self._last is not None \
                and self._last[0].shape == img.shape:  # rows a long burst took from both fields: the last frame's
            img[self._hold] = self._last[0][self._hold]
            if rgb is not None:
                lr = self._last[1] if self._last[1] is not None else np.repeat(self._last[0][..., None], 3, 2)
                rgb[self._hold] = lr[self._hold]
            meta["held_rows"] = int(self._hold.sum())
        return VideoFrame(*self._no_picture(img, rgb, meta))

    def _no_picture(self, img, rgb, meta):
        """A frame with no picture (picture_score below NO_PICTURE: noise only) -> the last frame, up to HOLD_MAX in
        a row (meta held_frame True), else its noise at NO_PICTURE_DIM contrast about its mean (held_frame False);
        a frame with a picture is kept as the last one. -> (img, meta, rgb)."""
        if meta.get("picture_score", 1.0) < NO_PICTURE:
            if self._last is not None and self._last[0].shape == img.shape and self._held < HOLD_MAX:
                self._held += 1
                meta["held_frame"] = True
                return self._last[0].copy(), meta, None if self._last[1] is None else self._last[1].copy()
            calm = lambda a: (float(a.mean()) + NO_PICTURE_DIM * (a.astype(np.float32) - float(a.mean()))).astype(np.uint8)
            meta["held_frame"] = False
            return calm(img), meta, None if rgb is None else calm(rgb)
        self._held = 0
        self._last = (img.copy(), None if rgb is None else rgb.copy())
        return img, meta, rgb

    def _guard_edges(self, y, ofs, hb, hit=None):
        """Band edges (Hz from the VTX centre) clear of a strong neighbour. The block in 4.6 us frames:
        a frame where the VTX sits at its lowest frequency (sync tips: lowest GUARD_Q of frames by the
        strongest bin within its own band) puts none of its own energy at the upper edge, one at its highest none
        at the lower edge; there, the first frequency beyond the VTX's occupied edge (and GUARD_IN_HZ)
        whose mean PSD is within GUARD_DB of the VTX's core (median over |f| < 4 MHz of the block's
        mean PSD) is a neighbour: the edge goes
        0.3 MHz inside it, never inside the VTX's own edge, and GUARD_FLOOR_DB over the noise floor or over the core (below the FM
        threshold the noise at the edges is within GUARD_DB of a weak VTX's core: the slice was cut into its swing and
        the picture went dark). The slice edge (+-hb) when there is none."""
        n = 64
        m = len(y) // n
        g0 = max(GUARD_IN_HZ, self.own_hb)
        if hb <= g0 or m < 64:
            return -hb, hb
        win = np.hanning(n).astype(np.float32)
        Y = np.fft.fftshift(np.fft.fft(y[:m * n].reshape(m, n) * win, axis=1), axes=1)
        P = np.abs(Y) ** 2
        keep = None
        if hit is not None:                            # frames in an interference burst: left out
            keep = ~hit[:m * n].reshape(m, n).any(1)
            P = P[keep]
            if len(P) < 64:
                return -hb, hb
        f = (np.arange(n) - n // 2) * ofs / n
        core = float(np.median(P.mean(0)[np.abs(f) < 4e6]))
        # the noise floor per bin: the slice's noise power from the envelope's moments (an FM VTX is constant-envelope:
        # M2M4), x the window's energy; below the FM threshold the edges read within GUARD_DB of the core by noise alone
        a2 = np.abs(y[:m * n].reshape(m, n)) ** 2
        if keep is not None:
            a2 = a2[keep]
        p2, p4 = float(np.mean(a2, dtype=np.float64)), float(np.mean(np.square(a2, dtype=np.float64)))
        floor = (p2 - np.sqrt(max(2 * p2 * p2 - p4, 0.0))) * float(np.sum(win.astype(np.float64) ** 2))
        # where the VTX is in each frame: its strongest bin inside its own band (a strong neighbour
        # captures the discriminator in exactly the frames it is in, so that cannot tell)
        inb = np.flatnonzero(np.abs(f) < self.own_hb)
        fm = f[inb][np.argmax(P[:, inb], 1)]
        q_lo, q_hi = np.percentile(fm, [100 * GUARD_Q, 100 * (1 - GUARD_Q)])
        out = []
        for sgn in (-1, 1):
            far = fm >= q_hi if sgn < 0 else fm <= q_lo
            Pz = P[far].mean(0)
            g = ((sgn * f >= g0) & (sgn * f <= hb) & (Pz > core * 10 ** (-GUARD_DB / 10))
                 & ((Pz > floor * 10 ** (GUARD_FLOOR_DB / 10)) | (Pz > core)))
            e = hb if not g.any() else max(float(np.min(sgn * f[g])) - 0.3e6, g0)
            out.append(sgn * e)
        return out[0], out[1]

    def _clock(self, d, ofs):
        """The line clock of d -> (t0, T, the edge fit or None, _sync_rise or None): sync phase from the fold
        at the detector's rate (sync = lowest frequency after the flip), then every line's own sync edge (an
        H-PLL over the block), weighted against the detector's rate."""
        k = max(int(ofs // 4e6), 1)                    # coarse copy (~4 MSps) for the sync search
        dc = d[: len(d) // k * k].reshape(-1, k).mean(1)
        nbf = 512
        T = 1 / self.rate0
        prof = self._fold(dc, ofs / k, self.rate0, nbf)
        w = max(int(round(4.7e-6 / T * nbf)), 1)
        box = np.convolve(np.r_[prof, prof[:w]], np.ones(w) / w, "valid")[:nbf]
        t0 = int(np.argmin(box)) / nbf * T
        tm = rz = None
        for _ in range(2):
            tm = self._edge_fit(d, ofs, t0, T)
            if tm is None:
                break
            t0, T = tm[0], tm[1]
        if tm is not None:
            t0, T = self._prior_blend(t0, T, tm[2], len(d) / ofs, tm[3])
            rz = self._sync_rise(d, ofs, t0, T)
        return t0, T, tm, rz

    def raster(self, d: np.ndarray, ofs: float, dw: np.ndarray | None = None, yk: np.ndarray | None = None):
        """d: the weighted discriminator low-passed to 4.8 MHz (31 taps); dw: the same before the
        low-pass (the tones' harmonics are fitted on it, up to 5.8 MHz, for the colour too); yk: the slice
        before the equaliser (d is equalised), or None."""
        T_nom = 1 / self.rate
        if len(d) / ofs < 4 * T_nom:
            return None, {}
        k = max(int(ofs // 4e6), 1)
        cfs = ofs / k
        nbf = 512
        t0, T, tm, rz = self._clock(d, ofs)
        dk = d
        if yk is not None and len(yk) == len(d) + 1 and (rz is None or rz[1] >= RISE_GATE):
            # weak on the equalised slice: far below the FM threshold the equaliser (its noise-shaped, band-centred
            # response) can pull the sync tip up to the back porch and bend the blanking; the line clock then from
            # the slice before it (2026-12-05 flight: 1.4-5 us late, black read on the picture, the next sync on
            # the right edge; the sync-tip noise is no guide to which slice is right)
            dk = lowpass(fm_discriminate_weighted(yk, ofs) * self.polarity, ofs, 4.8e6, 31).astype(np.float32)
            t0, T, tm, rz = self._clock(dk, ofs)
        if rz is not None:
            if rz[1] < RISE_GATE:
                self._sync_w = rz[0]
                if rz[2] is not None:
                    self._pic_w = rz[2]
            else:                                      # weak: the sync trailing edge, if the whole blanking agrees
                tr = t0 + rz[0] - self._sync_w if abs(rz[0] - self._sync_w) < 1.5e-6 else None
                bf = self._blank_fit(dk, ofs, t0, T, self._sync_w, self._pic_w)
                if bf is None:
                    t0 = tr if tr is not None else t0
                elif tr is not None and abs(t0 + bf - tr) < BLANK_AGREE_US * 1e-6:
                    t0 = tr
                else:                                  # the sync sits at the porch: the blanking, then its trailing edge
                    t0 += bf                           # if that agrees
                    r2 = self._sync_rise(dk, ofs, t0, T)
                    if r2 is not None and abs(r2[0] - self._sync_w) < BLANK_FINE_US * 1e-6:
                        t0 += r2[0] - self._sync_w
        self.rate = 1 / T
        self._clk = (t0, T)
        if self._hit is not None and len(self._hit) == len(d):   # interference bursts: refilled (line clock known)
            d = self._conceal(d, ofs)
            dw = self._conceal(dw, ofs) if dw is not None else None
        dc = d[: len(d) // k * k].reshape(-1, k).mean(1)
        prof = self._fold(dc, cfs, self.rate, nbf)
        ph_us = ((np.arange(nbf) + 0.5) / nbf * T - (t0 - (k - 1) / 2 / ofs)) % T * 1e6
        a, b = self.p["porch_us"]
        sync = float(np.median(prof[(ph_us > 0.8) & (ph_us < 4.0)]))
        black = float(np.median(prof[(ph_us > a) & (ph_us < b)]))

        n_lines = int((len(d) / ofs - t0) / T) - 1
        if n_lines < 20:
            return None, {}
        if LEVEL_MEDIAN:                               # median over every line's samples: FM clicks pull a mean
            nl = np.arange(n_lines)[:, None] * T + t0  # (the fold) toward the band centre, the sync tip most
            at = lambda u: np.interp((nl + u[None, :] * 1e-6) * ofs, np.arange(len(d)), d)
            sync = float(np.median(at(np.linspace(0.8, 4.0, 16))))
            black = float(np.median(at(np.linspace(a, b, 8))))
        # interference tones (drone DC-DC ripple on the VTX), removed before anything uses the levels
        tones, self._tracks = self._cancel_tones(d, ofs, t0, T)
        self._harm = None
        if self._tracks:
            self._e1 = self._track_phasors(len(d), ofs, self._tracks)
            self._refine_tracks(d, ofs)
            self._harm = self._harmonics(dw if dw is not None else d, ofs, min(5.8e6, 0.45 * ofs))
            d = d - self._tone_synth(ofs, self._harm, (31, 4.8e6))
        a_us, len_us = self.p["active_us"]
        u = (a_us + np.arange(WIDTH) * (len_us / WIDTH)) * 1e-6
        t = t0 + np.arange(n_lines)[:, None] * T + u[None, :]
        raster = np.interp(t * ofs, np.arange(len(d)), d)
        runs = self._vbi_runs(d, ofs, t0, T, n_lines, black, sync)
        if not runs and dk is not d:                   # equalised, none found: from the clock's discriminator
            nl = np.arange(n_lines)[:, None] * T + t0
            atk = lambda u: np.interp((nl + u[None, :] * 1e-6) * ofs, np.arange(len(dk)), dk)
            runs = self._vbi_runs(dk, ofs, t0, T, n_lines, float(np.median(atk(np.linspace(a, b, 8)))),
                                  float(np.median(atk(np.linspace(0.8, 4.0, 16)))))
        fmap = self._frame_map(runs, n_lines, learn=rz is not None and rz[1] < RISE_GATE)
        hl = self._hit_lines(ofs, t0, T, n_lines)
        self._hold = None
        if hl is not None:                             # hit lines: the other field's lines fill their rows
            for key in ("pri", "sec"):
                r = fmap[key]
                fmap[key] = np.where((r >= 0) & hl[np.clip(r, 0, n_lines - 1)], -1, r)
            self._hold = _long_gaps(fmap, 2 * self.p["lines"])
        # noise: robust spread of the (flat) sync tip; below about 5 dB in-band SNR (noise > NOISY of
        # the black-white span) FM clicks dominate and a 3x3 median gives the better picture
        noise = self._sync_noise(d, ofs, t0, T, n_lines)
        used = np.unique(np.r_[fmap["pri"], fmap["sec"]])
        used = used[used >= 0]
        white = float(np.percentile(raster[used], 99.5))
        if white - black < 1e3:
            return None, {}
        rel = noise / (white - black)
        med = 0
        if rel > NOISY:
            med = 5 if rel > NOISY_HARD else 3
            raster = self._noisy_luma(raster, med)
            white = float(np.percentile(raster[used], 99.5))        # FM clicks do not set white
            if white - black < 1e3:
                return None, {}
            rel = noise / (white - black)
        # levels as a TV: from the sync depth, unless the picture shows the sync is compressed
        C = CHROMA[self.std]
        depth = black - sync
        blk = black + C["black_per_sync"] * depth
        span = (C["white_per_sync"] - C["black_per_sync"]) * depth
        compressed = depth <= 0 or white - blk > SYNC_COMPRESSED_MONO * span
        if compressed:
            blk, span = black, white - black
            if med and NOISY_WHITE_PCT < 99.5:         # noisy: residual clicks inflate the top percentile
                span = max((float(np.percentile(raster[used], NOISY_WHITE_PCT)) - black) / NOISY_WHITE_Q, span / 2)
        elif med and NOISY_WHITE:                      # below the FM threshold the sync tip is pulled toward the band
            span = max(span, white - blk)              # centre more than the picture: the picture's own white, if wider
        self._timing = dict(t0=t0, T=T, sync=sync, black=black, white=white, fmap=fmap, noise=rel, med=med)
        pic = _field_detail(raster, fmap) if med else None
        img = self._weave(((raster - blk) / span)[:, :, None].astype(np.float32), 0, fmap)[:, :, 0]
        img = _guided(img, img, *LUMA_GF, (LUMA_GF_K * rel) ** 2)
        img = (np.clip(img, 0, 1) * 255).astype(np.uint8)
        ppm = (self.rate / self.p["fl"] - 1) * 1e6
        meta = dict(line_rate_hz=round(self.rate, 3), line_rate_ppm=round(ppm, 1),
                    interference_lines=int(hl.sum()) if hl is not None else 0,
                    vsync=bool(fmap["vsync"]), lines=int(img.shape[0]), noise=round(float(rel), 3),
                    denoise=bool(med), field=fmap["field"], progressive=bool(fmap["prog"]),
                    tones_hz=[round(f, 1) for f in tones], sync_compressed=bool(compressed),
                    dropout_lines=int(self._dropout[used].sum()))
        if pic is not None:
            meta["picture_score"] = round(pic, 3)
        if tm is not None:
            meta["sync_jitter_us"] = round(tm[3], 3)
        return img, meta

    # ---- interference bursts ---------------------------------------------------
    def _conceal(self, x, ofs):
        """x (per discriminator sample) with the interference-burst samples (self._hit) refilled from
        CONCEAL_LINES lines earlier (later at the block start), in steps shorter than that (a burst longer than
        the shift is filled from its own refilled start). Linear interpolation keeps the subcarrier phase."""
        hit = self._hit
        if hit is None or len(hit) != len(x) or getattr(self, "_clk", None) is None:
            return x
        L = CONCEAL_LINES[self.std] * self._clk[1] * ofs
        st = int(L) - 1
        if st < 1:
            return x
        x = np.array(x, copy=True)
        n = len(x)
        e = np.flatnonzero(np.diff(np.r_[0, hit.view(np.int8), 0]))
        for s, t in zip(e[0::2], e[1::2]):             # runs [s, t)
            if s - L >= 0:
                a = s
                while a < t:
                    b = min(t, a + st)
                    src = np.arange(a, b) - L
                    i0 = np.floor(src).astype(np.int64); f = (src - i0).astype(x.dtype)
                    x[a:b] = x[i0] * (1 - f) + x[i0 + 1] * f
                    a = b
            elif t + L + 1 < n:
                b = t
                while b > s:
                    a = max(s, b - st)
                    src = np.arange(a, b) + L
                    i0 = np.floor(src).astype(np.int64); f = (src - i0).astype(x.dtype)
                    x[a:b] = x[i0] * (1 - f) + x[i0 + 1] * f
                    b = a
        return x

    def _hit_lines(self, ofs, t0, T, n_lines):
        """Per line 0..n_lines-1: an interference burst touches it, or None (no burst)."""
        hit = self._hit
        if hit is None:
            return None
        c = np.r_[0, np.cumsum(hit)]
        a = np.clip(np.round((t0 + np.arange(n_lines) * T) * ofs).astype(np.int64), 0, len(hit))
        b = np.clip(np.round((t0 + (np.arange(n_lines) + 1) * T) * ofs).astype(np.int64), 0, len(hit))
        return c[b] - c[a] > 0

    # ---- interference tones -------------------------------------------------
    def _cancel_tones(self, d, ofs, t0, T):
        """Steady tones on the video that are not line-locked -> (their frequencies, the fitted
        model to subtract, or None). Candidates: peaks of the block spectrum TONE_DB over the local
        median, TONE_LOCK_HZ or more from every multiple of fl/2. Fitted (with each segment's own
        level) on the blanking samples only -- the sync tip (0.8-4.2 us) and the back porch after
        the burst -- per TONE_WIN_S window, amplitude and phase interpolated between windows; a
        candidate whose blanking amplitude is under TONE_BLANK_MIN of its spectrum amplitude is
        picture content and is left alone."""
        n = len(d)
        N = 1 << int(np.floor(np.log2(n)))
        x = d[:N].astype(np.float32)
        x -= x.mean()
        win = np.hanning(N).astype(np.float32)
        S = np.abs(sfft.rfft(x * win)).astype(np.float64) ** 2
        binhz = ofs / N
        i0 = max(int(TONE_BAND_HZ[0] / binhz), 2)
        i1 = min(int(TONE_BAND_HZ[1] / binhz), len(S) - 2)
        seg = S[i0:i1]
        chk = max(int(10e3 / binhz), 16)
        m = len(seg) // chk
        if m < 3:
            return [], []
        med = np.median(seg[:m * chk].reshape(m, chk), 1)
        base = np.interp(np.arange(len(seg)), (np.arange(m) + 0.5) * chk, med)
        r = seg / np.maximum(base, 1e-30)
        pk = np.flatnonzero((r[1:-1] > r[:-2]) & (r[1:-1] >= r[2:]) & (r[1:-1] > 10 ** (TONE_DB / 10))) + 1
        half = self.rate / 2
        cands = []
        for k in pk[np.argsort(r[pk])[::-1]][:40]:
            j = k + i0
            la, lb, lc = np.log(S[j - 1:j + 2] + 1e-30)
            den = la - 2 * lb + lc
            f = (j + (0.5 * (la - lc) / den if den < 0 else 0.0)) * binhz
            q = f / half
            if abs(q - round(q)) * half < TONE_LOCK_HZ:
                continue
            # the blanking is sampled once per line: a tone a multiple of fl from a chosen one (its
            # line-rate sideband) cannot be told apart from it there
            if any(abs((f - g) / self.rate - round((f - g) / self.rate)) * self.rate < TONE_LOCK_HZ
                   for g, _ in cands):
                continue
            # a harmonic of a chosen tone is fitted with it (_tone_model), and so are the harmonic's line-rate
            # sidebands (the 411.8 kHz ripple's 2nd harmonic +- fl: 791 / 838 kHz, live 2026-12-01; fitted as
            # separate tones they took the blanking fit off and the ripple was rejected)
            if any(abs((f - h * g) / self.rate - round((f - h * g) / self.rate)) * self.rate < 200.0 * h
                   for g, _ in cands for h in range(2, max(int(f / g + 1.5), 2) + 1)):
                continue
            # spectrum amplitude (Hz) from the energy within +-TONE_AMP_HZ (Parseval): a ripple whose amplitude
            # follows the load spreads over several bins and its peak bin alone reads it low (0.55-0.8x, live)
            ka = max(int(TONE_AMP_HZ / binhz), 1)
            cands.append((f, 2 * np.sqrt(S[max(j - ka, 0):j + ka + 1].sum() / (N * float(np.sum(win.astype(np.float64) ** 2))))))
            if len(cands) >= TONE_MAX:
                break
        if not cands:
            return [], []
        # blanking samples: per line the sync tip and the back porch after the burst, each a segment
        n_lines = int((n / ofs - t0) / T) - 1
        segs = []
        for u0, u1 in ((0.8e-6, 4.2e-6), (self.p["porch_us"][0] * 1e-6 + 0.1e-6, self.p["porch_us"][1] * 1e-6 - 0.2e-6)):
            a = np.round((t0 + np.arange(n_lines) * T + u0) * ofs).astype(np.int64)
            L = int(round((u1 - u0) * ofs))
            segs.append((a, L))
        fr = np.array([f for f, _ in cands])
        nw = max(int(round(n / ofs / TONE_WIN_S)), 1)
        line_win = np.minimum((np.arange(n_lines) * T + t0) / (n / ofs) * nw, nw - 1).astype(int)
        A = np.zeros((nw, len(fr)), np.complex128)
        ok_w = np.zeros(nw, bool)
        for wi in range(nw):
            rows = np.flatnonzero(line_win == wi)
            idx, lens = [], []
            for a, L in segs:
                aa = a[rows]
                aa = aa[(aa >= 0) & (aa + L < n)]
                if len(aa) == 0 or L < 2:
                    continue
                idx.append((aa[:, None] + np.arange(L)[None, :]).ravel())
                lens.append(L)
            if not idx:
                continue
            ii = np.concatenate(idx)
            sg = np.concatenate([np.repeat(np.arange(len(v) // L0), L0) + off for v, L0, off in _seg_ids(idx, lens)])
            tt = ii / ofs
            cnt = np.bincount(sg)
            def demean(v):
                return v - (np.bincount(sg, v) / cnt)[sg]
            X = np.empty((len(ii), 2 * len(fr)))
            for q_, f in enumerate(fr):
                ph = 2 * np.pi * f * tt
                X[:, 2 * q_] = demean(np.cos(ph))
                X[:, 2 * q_ + 1] = demean(np.sin(ph))
            yv = demean(d[ii].astype(np.float64))
            if len(ii) < 4 * X.shape[1]:
                continue
            coef, *_ = np.linalg.lstsq(X, yv, rcond=None)
            A[wi] = coef[0::2] - 1j * coef[1::2]                           # Re(A e^{j w t})
            ok_w[wi] = True
        if not ok_w.any():
            return [], []
        amp_s = np.array([a for _, a in cands])
        amp_b = np.abs(A[ok_w]).mean(0)                  # magnitudes: the phase may drift over the block
        keep = (amp_b >= TONE_BLANK_MIN * amp_s) & (amp_b <= TONE_BLANK_MAX * amp_s)
        if not keep.any():
            return [], []
        tc = (np.arange(nw) + 0.5) * (n / ofs / nw)
        tracks = [(float(fr[q_]), tc[ok_w], A[ok_w, q_]) for q_ in np.flatnonzero(keep)]
        return [f for f, _, _ in tracks], tracks

    @staticmethod
    def _track_phasors(n, ofs, tracks):
        """Per tone: (unit phasor of its tracked phase w t + arg A(t), its amplitude |A(t)|),
        A interpolated between the fit windows."""
        tt = np.arange(n) / ofs
        out = []
        for f, tc, Aw in tracks:
            ua = np.interp(tt, tc, np.unwrap(np.angle(Aw)))
            out.append((np.exp(1j * (2 * np.pi * f * tt + ua)).astype(np.complex64),
                        np.interp(tt, tc, np.abs(Aw)).astype(np.float32)))
        return out

    def _refine_tracks(self, d, ofs):
        """The blanking fit confirms a tone but misjudges it by ~10 % (the VTX's video clamp resets the
        porch every line, so the ripple there is not the ripple in the picture): each tone's complex
        amplitude is corrected per TONE_REFINE_S window from all samples (picture content within
        +-1/TONE_REFINE_S of the tone is negligible)."""
        n = len(d)
        L = max(int(TONE_REFINE_S * ofs), 16)
        nw = n // L
        if nw < 2:
            return
        tt = np.arange(n) / ofs
        tc = (np.arange(nw) + 0.5) * L / ofs
        model = np.zeros(n, np.float64)
        for z, a1 in self._e1:
            model += np.real(a1 * z)
        res = np.asarray(d, np.float64) - model
        out = []
        for z, a1 in self._e1:
            E = (2 * res[:nw * L] * np.conj(z[:nw * L])).reshape(nw, L).mean(1)
            a = a1 + (np.interp(tt, tc, E.real) + 1j * np.interp(tt, tc, E.imag))
            m = np.maximum(np.abs(a), 1e-9)
            # the refined phase carries the harmonics too (an error grows h times there)
            out.append(((z * (a / m)).astype(np.complex64), m.astype(np.float32)))
        self._e1 = out

    def _harmonics(self, x, ofs, f_max):
        """The tones' harmonics in x: the ripple is one periodic waveform, so harmonic h follows
        h x the tone's tracked phase. Synchronous averaging: x folded on that phase (HARM_BINS bins,
        mean over the block's ~10^4 ripple cycles: the picture averages out), its DFT bin h the
        harmonic (corrected for the bin width); kept when HARM_SNR x the fold's noise (2 std(x) /
        sqrt(n)), else 0; one HARM_TRACK x the noise is tracked per window instead.
        -> per tone (f, [c_2, c_3, ...]) (a constant or a per-sample array each)."""
        xs = np.asarray(x, np.float64)
        xs = xs - xs.mean()
        noise = 2 * float(xs.std()) / np.sqrt(len(xs))
        out = []
        for (f, _, _), (e1, _) in zip(self._tracks, self._e1):
            th = np.angle(e1[:len(xs)]).astype(np.float64)
            b = np.minimum(((th + np.pi) * (HARM_BINS / (2 * np.pi))).astype(np.int64), HARM_BINS - 1)
            m = np.bincount(b, xs, HARM_BINS) / np.maximum(np.bincount(b, minlength=HARM_BINS), 1)
            thc = -np.pi + (np.arange(HARM_BINS) + 0.5) * (2 * np.pi / HARM_BINS)
            H = min(int(f_max // f), HARM_BINS // 2 - 1)
            hs = np.arange(2, H + 1)
            c = 2 / HARM_BINS * (np.exp(-1j * hs[:, None] * thc[None, :]) @ m) / np.sinc(hs / HARM_BINS)
            c = np.where(np.abs(c) > HARM_SNR * noise, c, 0j)
            # strong harmonics wander on their own: tracked per TONE_REFINE_S window (all samples) as
            # the fundamental; the weak ones keep the block's average (scaled with |A(t)|)
            cs = list(c)
            strong = np.flatnonzero(np.abs(c) > HARM_TRACK * noise)
            if len(strong):
                L = max(int(TONE_REFINE_S * ofs), 16)
                nw = len(xs) // L
                if nw >= 2:
                    tt = np.arange(len(xs)) / ofs
                    tc = (np.arange(nw) + 0.5) * L / ofs
                    z = e1[:len(xs)].astype(np.complex128)
                    for k in strong:
                        zh = z ** hs[k]
                        E = (2 * xs[:nw * L] * np.conj(zh[:nw * L])).reshape(nw, L).mean(1)
                        cs[k] = (np.interp(tt, tc, E.real) + 1j * np.interp(tt, tc, E.imag)).astype(np.complex64)
            out.append((f, cs))
        return out

    def _tone_synth(self, ofs, harm, fir=None, harm_only=False):
        """The tones' model on the block grid: per tone Re(sum_h g(h f) c_h z^h) with z its tracked
        phasor, c_1 = |A(t)| and g the response of a low-pass `fir` = (ntaps, cutoff) applied to the
        signal the harmonics were fitted on (1 without); the harmonics scale with |A(t)| / its mean.
        Horner: one product per harmonic."""
        n = len(self._e1[0][0])
        model = np.zeros(n, np.float32)
        for (f, cs), (z, a1) in zip(harm, self._e1):
            g = np.ones(len(cs) + 1)
            if fir is not None:
                taps = firwin(fir[0], min(fir[1] / (ofs / 2), 0.99))
                k = np.arange(fir[0]) - fir[0] // 2
                g = np.array([float(np.sum(taps * np.cos(2 * np.pi * h * f * k / ofs))) for h in range(1, len(cs) + 2)])
            rel = a1 / np.float32(max(float(a1.mean()), 1e-9))   # constant harmonics scale with |A(t)|
            q = np.zeros(n, np.complex64)
            nz = [k for k, c in enumerate(cs) if np.ndim(c) or c != 0]
            top = nz[-1] + 2 if nz else 1                       # highest harmonic kept
            for h in range(top, 1, -1):                         # z (c_2 + z (c_3 + ...))
                c = cs[h - 2]
                c = np.complex64(c) * rel if np.ndim(c) == 0 else c
                q = (q + np.float32(g[h - 1]) * c) * z
            if not harm_only:
                q = q + g[0] * a1
            model += np.real(q * z)
        return model

    # ---- vertical sync, field parity, frame assembly -------------------------
    def _vbi_runs(self, d, ofs, t0, T, n_lines, black, sync):
        """Field-sync runs: lines whose first (6-32 us) or second (33-62 us) half sits below mid (VBI_DEPTH of
        the sync depth below black: broad pulses; equalising pulses and the line sync are too short), in
        half-lines: a field sync is `broad` broad half-lines starting at a line start (field 1) or mid-line
        (field 2). -> [(line of the first broad half-line, field)]. A run cut by the block's start is placed
        from its end (its length is known). None found: _vbi_level, then _vbi_loose."""
        depth = black - sync
        mid = black - VBI_DEPTH * depth
        G = VBI_GRID
        uf = np.arange(G) / G * T
        h1, h2, h3, h4 = (G * 6) // 64, G // 2, (G * 33) // 64, (G * 62) // 64
        full = np.interp((t0 + np.arange(n_lines)[:, None] * T + uf[None, :]) * ofs, np.arange(len(d)), d)
        low = full < mid
        frac = np.empty(2 * n_lines)
        frac[0::2] = low[:, h1:h2].mean(1)
        frac[1::2] = low[:, h3:h4].mean(1)
        half = frac > 0.5
        Lh = self.p["broad"]
        runs, i, nh = [], 0, len(half)
        drop = np.zeros(nh, bool)
        while i < nh:
            if half[i]:
                j = i
                while j + 1 < nh and half[j + 1]:
                    j += 1
                n = j - i + 1
                if n > Lh + 2:                                   # far longer than a field sync: the signal dropped out
                    drop[i:j + 1] = True
                if i == 0 and j < nh - 1 and n <= Lh + 1:        # cut by the block start
                    s = j - Lh + 1
                elif j == nh - 1 and i > 0 and n <= Lh + 1:      # cut by the block end
                    s = i
                elif i > 0 and j < nh - 1 and abs(n - Lh) <= 1:
                    s = i
                else:
                    s = None
                if s is not None:
                    runs.append((s // 2, 1 if s % 2 == 0 else 2))
                i = j + 1
            else:
                i += 1
        self._dropout = drop[0::2] | drop[1::2]          # per line
        lv = None
        if nh > Lh + 4 and depth > 0:
            lv = np.empty(nh)                            # level per half-line: 0 black (blanking), 1 sync tip
            lv[0::2] = np.median(full[:, h1:h2], 1)
            lv[1::2] = np.median(full[:, h3:h4], 1)
            lv = (black - lv) / depth
        if not runs and lv is not None:
            runs = self._vbi_level(lv, Lh)
        if not runs and nh > Lh + 4:
            runs = self._vbi_loose(frac, Lh)
        if runs and lv is not None and VBI_REFINE:
            runs = self._vbi_refine(lv, runs, Lh, drop)
        if lv is not None and VBI_MATCH:
            P = None if self._progressive else self.p["frame"]   # half-lines per field
            m = self._vbi_match(lv, Lh, P)
            if m is not None:                            # the threshold runs on the same half-line (modulo a field),
                Pm = P or 2 * self.p["frame"]            # else the pattern's (one half-line off is the other field)
                keep = [(a, f) for a, f in runs
                        if abs((c := 2 * a + f - 1) - m - round((c - m) / Pm) * Pm) <= VBI_AGREE]
                runs = keep or [(m // 2, 1 if m % 2 == 0 else 2)]
        return runs

    @staticmethod
    def _vbi_match(lv, Lh, P):
        """Field sync by the whole pattern at every half-line: S(c) = mean of the Lh broad half-lines from c minus
        the mean of the Lh equalising half-lines each side (levels clipped at VBI_MATCH_CLIP) (half-lines outside the block left out; a broad part of
        at least 3 and one equalising side of at least 3 needed), plus S(c +- P) (the next / previous field sync,
        P half-lines per field, interlaced) where inside the block. Picture never sits below black at sync level,
        so the peak stands out where a threshold test on single half-lines fails (a noisy broad half-line reading
        low, blank lines reading low). -> first broad half-line, or None when the peak is not VBI_MATCH_Z robust
        deviations over the median score nor VBI_MATCH_MIN of the sync depth. No dropout test: a weak VTX's noisy
        blanking reads as one."""
        nh = len(lv)
        pad = 2 * Lh
        v = np.r_[np.full(pad, np.nan), np.maximum(lv, VBI_MATCH_CLIP), np.full(pad + 1, np.nan)]
        ok = np.isfinite(v)
        cs = np.r_[0.0, np.cumsum(np.where(ok, v, 0.0))]
        cn = np.r_[0, np.cumsum(ok)]
        c = np.arange(nh)
        i = c + pad                                      # index of half-line c in v

        def win(a, b):                                   # mean, count of v[a:b]
            n = cn[b] - cn[a]
            return (cs[b] - cs[a]) / np.maximum(n, 1), n
        br, nb = win(i, i + Lh)
        pre, npre = win(i - Lh, i)
        post, npost = win(i + Lh, i + 2 * Lh)
        wpre, wpost = (npre >= 3).astype(float), (npost >= 3).astype(float)
        eq = (pre * wpre + post * wpost) / np.maximum(wpre + wpost, 1)
        S = np.where((nb >= 3) & (wpre + wpost > 0), br - eq, np.nan)
        J = np.where(np.isfinite(S), S, 0.0)
        if P is not None and P < nh:
            Sz = np.where(np.isfinite(S), S, 0.0)
            J = J.copy()
            J[:-P] += Sz[P:]
            J[P:] += Sz[:-P]
        J = np.where(np.isfinite(S), J, -np.inf)
        if not np.isfinite(J).any():
            return None
        m = int(np.argmax(J))
        Jf = J[np.isfinite(J)]
        med = float(np.median(Jf))
        mad = max(float(np.median(np.abs(Jf - med))) * 1.4826, VBI_MATCH_MAD)
        if (J[m] - med) / mad < VBI_MATCH_Z or S[m] < VBI_MATCH_MIN:
            return None
        return m

    @staticmethod
    def _vbi_refine(lv, runs, Lh, drop):
        """Each field sync's first broad half-line moved to the best of +-1 (the field parity hangs on it): the
        template of the whole field sync, Lh broad half-lines (level 1) between Lh equalising half-lines each side
        (level 0), scored by the broad mean minus the equalising means (half-lines outside the block left out). A
        threshold test moves a run by one half-line when a noisy broad half-line at its edge reads low (or an
        equalising one high); the template uses every half-line of the pattern. Runs at a dropout are kept."""
        nh = len(lv)

        def mean(a, b):
            a, b = max(a, 0), min(b, nh)
            return float(lv[a:b].mean()) if b > a else None

        def score(c):
            br = mean(c, c + Lh)
            pre, post = mean(c - Lh, c), mean(c + Lh, c + 2 * Lh)
            if br is None or (pre is None and post is None):
                return -np.inf
            eq = [v for v in (pre, post) if v is not None]
            return br - sum(eq) / len(eq)

        out = []
        for line, f in runs:
            s = 2 * line + (f - 1)
            if s < 0 or s >= nh or drop[max(s - 1, 0):min(s + Lh + 1, nh)].any():
                out.append((line, f))
                continue
            sc = {c: score(c) for c in (s - 1, s, s + 1) if 0 <= c < nh}
            c = max(sc, key=lambda k: (sc[k], k == s))
            out.append((c // 2, 1 if c % 2 == 0 else 2))
        return out

    @staticmethod
    def _vbi_level(lv, Lh):
        """Field syncs from the level (median per half-line, 0 black .. 1 sync tip) when the strict test finds
        none: Lh half-lines all at VBI_LEVEL[0] or more, standing VBI_LEVEL[1] or more above the quieter side: the
        VBI_LEVEL_PRE half-lines before them or those after (the equalising pulses, at black there). One side is
        enough: a weak VTX's blanking lines can sit at sync level for a few lines after the field sync (the strict
        test called that run a dropout), and its noisy equalising pulses can read half a sync depth on one side.
        Scored by the broad mean minus the quiet side's maximum. -> [(line, field)] of the best only: a second one is
        placed to +-1 half-line at best, which cannot tell an interlaced field (625 half-lines) from a progressive
        one (624 / 626), and the field order is learnt from two field syncs."""
        from numpy.lib.stride_tricks import sliding_window_view
        hi, gap = VBI_LEVEL
        k = VBI_LEVEL_PRE
        if len(lv) < Lh + 2 * k + 1:
            return []
        W = sliding_window_view(lv, Lh)                  # W[s] = lv[s:s + Lh]
        Q = sliding_window_view(lv, k).max(1)            # Q[s] = max lv[s:s + k]
        s = np.arange(k, len(lv) - Lh - k + 1)
        bmin = W[s].min(1)
        quiet = np.minimum(Q[s - k], Q[s + Lh])
        ok = (bmin >= hi) & (bmin - quiet >= gap)
        cand = s[ok]
        score = W[cand].mean(1) - quiet[ok]
        if not len(cand):
            return []
        c = int(cand[int(np.argmax(score))])
        return [(c // 2, 1 if c % 2 == 0 else 2)]

    @staticmethod
    def _vbi_loose(frac, Lh):
        """Field syncs too noisy for the strict test (a half-line under 0.5 breaks its run): windows of Lh
        half-lines whose low fraction averages VBI_LOOSE[0] with none under VBI_LOOSE[1], quiet (under
        VBI_LOOSE[2]) for 2 half-lines on each side (equalising pulses; not inside a dropout); the best
        first, non-overlapping. -> [(line, field)] in time order."""
        from numpy.lib.stride_tricks import sliding_window_view
        m_min, w_min, quiet = VBI_LOOSE
        W = sliding_window_view(frac, Lh)                # W[s] = frac[s:s + Lh]
        Q = sliding_window_view(frac, 2)
        s = np.arange(2, len(frac) - Lh - 2)
        ok = ((W[s].mean(1) >= m_min) & (W[s].min(1) >= w_min) & (Q[s - 2].max(1) < quiet)
              & (Q[s + Lh].max(1) < quiet))
        cand = s[ok]
        score = W[cand].mean(1)
        chosen = []
        for k in np.argsort(-score, kind="stable"):
            c = int(cand[k])
            if all(abs(c - o) >= Lh + 4 for o in chosen):
                chosen.append(c)
        return [(c // 2, 1 if c % 2 == 0 else 2) for c in sorted(chosen)]

    def _frame_map(self, runs, n_lines, learn=True):
        """Which block line goes on which frame row. -> dict(pri, sec: block line of each field row
        (-1: not in the block) for the primary field (most lines in the block) and the adjacent
        one, pri_rows / sec_rows: their frame rows, field, prog, vsync). Interlaced or progressive is learnt
        only on clean blocks (learn): below the FM threshold two noisy field syncs read the same parity, and once
        progressive the runs are searched without the interlaced pattern and it never came back (2026-12-05 flight:
        every other clean frame woven with the wrong field for the rest of the flight)."""
        NL, Lf, A = self.p["lines"], self.p["frame"], self.p["first"]
        P12, P21 = (Lf - 1) // 2, (Lf + 1) // 2
        j = np.arange(NL)
        if not runs:                                   # no field sync: rolling picture, line doubled
            rows = np.where(j + 1 < n_lines, j + 1, -1)     # from line 1, as below (colour needs the line before)
            return dict(pri=rows, sec=np.full(NL, -1), pri_rows=2 * j, sec_rows=2 * j + 1, field=0,
                        prog=False, vsync=False)
        if len(runs) >= 2 and learn:
            (a, fa), (b, fb) = runs[0], runs[1]
            if fa == fb and abs(b - a - P12) <= 2:
                self._progressive = True
            elif fa != fb:
                self._progressive = False
        prog = bool(self._progressive)
        period = (runs[1][0] - runs[0][0]) if prog and len(runs) >= 2 else P12

        def step(n, f, sgn):
            if prog:
                return n + sgn * period, f
            if sgn > 0:
                return n + (P12 if f == 1 else P21), 3 - f
            return n - (P21 if f == 1 else P12), 3 - f
        inst = [runs[0]]
        while True:
            n, f = step(*inst[0], -1)
            if n + A + 1 + NL <= 1:
                break
            inst.insert(0, (n, f))
        while True:
            n, f = step(*inst[-1], +1)
            if n + A >= n_lines:
                break
            inst.append((n, f))
        rows = []
        for n, f in inst:
            r = n + A + (1 if (f == 2 and not prog) else 0) + j
            rows.append(np.where((r >= 1) & (r < n_lines), r, -1))
        cnt = [int((r >= 0).sum()) for r in rows]
        ip = int(np.argmax(cnt))
        nb = [i for i in (ip - 1, ip + 1) if 0 <= i < len(rows)]
        isec = max(nb, key=lambda i: cnt[i]) if nb else None
        fp = 1 if prog else inst[ip][1]
        sec = rows[isec] if isec is not None else np.full(NL, -1)
        if prog:
            pri_rows = sec_rows = 2 * j
        else:
            pri_rows = 2 * j + (fp - 1)
            sec_rows = 2 * j + (2 - fp)
        return dict(pri=rows[ip], sec=sec, pri_rows=pri_rows, sec_rows=sec_rows, field=fp, prog=prog,
                    vsync=True)

    @staticmethod
    def _weave(Lines, base, fm):
        """Frame [2 NL, W, C] from per-line values Lines[n - base] (channel 0 decides motion):
        the primary field on its rows, the adjacent field on the others where it agrees with the
        primary's line average (weave), the average where it does not (bob); rows not in the block
        interpolated from their neighbours."""
        NL = len(fm["pri"])
        H = 2 * NL
        out = np.zeros((H,) + Lines.shape[1:], np.float32)
        have = np.zeros(H, bool)
        inr = lambda v: np.where((v >= base) & (v < base + len(Lines)), v, -1)   # lines outside Lines: missing
        pri, sec = inr(fm["pri"]), inr(fm["sec"])
        if fm["prog"]:
            src = np.where(pri >= 0, pri, sec)
            ok = src >= 0
            out[fm["pri_rows"][ok]] = Lines[src[ok] - base]
            have[fm["pri_rows"][ok]] = True
        else:
            okp, oks = pri >= 0, sec >= 0
            out[fm["pri_rows"][okp]] = Lines[pri[okp] - base]
            have[fm["pri_rows"][okp]] = True
            rs = fm["sec_rows"]
            up, dn = rs - 1, rs + 1
            inb = (up >= 0) & (dn < H)
            both = oks & inb
            both[both] = have[up[both]] & have[dn[both]]
            wv = Lines[sec[oks] - base]
            out[rs[oks]] = wv
            if both.any():
                rb = rs[both]
                bob = _ela(out[rb - 1], out[rb + 1])
                diff = np.abs(out[rb][..., :1] - bob[..., :1])
                wgt = np.clip((diff - WEAVE_LO) / (WEAVE_HI - WEAVE_LO), 0, 1)
                out[rb] = out[rb] * (1 - wgt) + bob * wgt
            have[rs[oks]] = True
        if not have.any():
            return out
        vr = np.flatnonzero(have)
        miss = np.flatnonzero(~have)
        if len(miss):
            k = np.searchsorted(vr, miss)
            a = vr[np.clip(k - 1, 0, len(vr) - 1)]
            b = vr[np.clip(k, 0, len(vr) - 1)]
            wb = np.where(b != a, (miss - a) / np.maximum(b - a, 1), 0.0).astype(np.float32)
            wb = np.where(miss < vr[0], 1.0, np.where(miss > vr[-1], 0.0, wb)).astype(np.float32)
            shp = (-1,) + (1,) * (out.ndim - 1)
            out[miss] = out[a] * (1 - wb).reshape(shp) + out[b] * wb.reshape(shp)
            one = (b - a == 2) & (miss > a)                     # a single row between two: along the edge
            if one.any():
                out[miss[one]] = _ela(out[a[one]], out[b[one]])
        return out

    # ---- line clock -------------------------------------------------------------
    def _edge_fit(self, d, ofs, t0, T, win_us=3.0):
        """Every line's sync leading edge -> robust straight-line fit t_n = t0 + n T.
        Each edge is first placed by the 4.7 us box minimum (the sync is the lowest level, so a
        bright picture cannot pull it), then timed by a short step filter within +-0.6 us of it
        (its 0.5 us front window stays inside the 1.5 us front porch). Equalising and broad pulses
        start at the line start too. -> (t0, T, slope std error s, edge jitter us) or None."""
        n_lines = int((len(d) / ofs - t0) / T) - 1
        k, te = self._sync_edges(d, ofs, t0, T, max(n_lines, 0), win_us)
        if len(k) < 20:
            return None
        keep = np.ones(len(te), bool)
        for _ in range(4):                            # VBI half-line pulses, click-hit lines: outliers
            p = np.polyfit(k[keep], te[keep], 1)
            res = te - np.polyval(p, k)
            s = 1.4826 * float(np.median(np.abs(res[keep])))
            keep = np.abs(res) < max(3 * s, 0.05e-6)
            if keep.sum() < 20:
                return None
        kk = k[keep]
        se = float(np.std(res[keep]) / np.sqrt(max(np.sum((kk - kk.mean()) ** 2), 1.0)))
        return float(p[1]), float(p[0]), se, s * 1e6

    @staticmethod
    def _sync_rise(d, ofs, t0, T):
        """Sync trailing edge of the block's folded line (per-sample median over the lines; the step up
        into the long back porch, 1 us windows) -> (its time after t0 (s), sync-tip noise / sync depth),
        or None. Below the FM threshold single-line leading edges have a heavy late tail (clicks pull
        the box and the step through the short front porch: +0.2..0.5 us on the 2026-12-05 flight at
        -2..4 dB), so their fit runs late and the porch window reads picture (dark frames); the folded
        trailing edge stays within 0.04 us down to -2 dB."""
        n_lines = int((len(d) / ofs - t0) / T) - 1
        a = int(round(1e-6 * ofs))
        lo, hi = int(1.5e-6 * ofs), int(np.ceil(13.0e-6 * ofs))
        if n_lines < 20 or a < 2:
            return None
        nl = np.arange(n_lines)
        tl = (t0 + nl * T) * ofs
        i0 = np.floor(tl).astype(np.int64)
        ok = (i0 + lo >= 0) & (i0 + hi + 1 < len(d))
        if ok.sum() < 20:
            return None
        fr = (tl[ok] - i0[ok]).astype(np.float32)[:, None]
        idx = i0[ok][:, None] + np.arange(lo, hi + 1)[None, :]
        x = d[idx] * (1 - fr) + d[idx + 1] * fr
        p = np.median(x, 0)                                   # p[q]: offset (q + lo) / ofs - phase
        c = np.r_[0.0, np.cumsum(p, dtype=np.float64)]
        j = np.arange(max(a, int(3.5e-6 * ofs) - lo), min(len(p) - a, int(7.0e-6 * ofs) - lo))
        if len(j) < 3:
            return None
        m = (c[j + a] - c[j]) - (c[j] - c[j - a])
        q = int(np.clip(np.argmax(m), 1, len(m) - 2))
        y0, y1, y2 = m[q - 1], m[q], m[q + 1]
        den = y0 - 2 * y1 + y2
        frac = 0.5 * (y0 - y2) / den if den < 0 else 0.0
        tip = x[:, :int(2.0e-6 * ofs)]                        # 1.5-3.5 us: the sync tip
        bp = float(np.median(p[int(6.5e-6 * ofs) - lo:int(7.5e-6 * ofs) - lo]))
        depth = bp - float(np.median(tip))
        if depth <= 0:
            return None
        sn = 1.4826 * float(np.median(np.abs(tip - np.median(tip, 1, keepdims=True))))
        pw = None                                             # the step out of the back porch into the picture
        j2 = np.arange(int(8.0e-6 * ofs) - lo, min(len(p) - a, int(12.5e-6 * ofs) - lo))
        if len(j2) >= 3:
            m2 = (c[j2 + a] - c[j2]) - (c[j2] - c[j2 - a])
            q2 = int(np.clip(np.argmax(m2), 1, len(m2) - 2))
            if m2[q2] > PIC_STEP * depth * a:
                y0, y1, y2 = m2[q2 - 1], m2[q2], m2[q2 + 1]
                den = y0 - 2 * y1 + y2
                pw = (j2[q2] + (0.5 * (y0 - y2) / den if den < 0 else 0.0) + lo) / ofs
        return (j[q] + frac + lo) / ofs, sn / depth, pw

    @staticmethod
    def _blank_fit(d, ofs, t0, T, sw, pw):
        """Line-start shift of a weak block from its folded line (per-sample median over the lines):
        the profile a - b box(tau, tau + sw) - c box(tau, tau + pw) (sync below the back porch, the whole
        blanking below the picture; b, c >= 0, or b = 0 if the sync reads above the porch; least squares,
        sub-sample peak) over +-BLANK_SPAN_US -> the shift (s), or None. Far below the FM threshold clicks pull the sync tip up to the back porch (2026-12-05 flight:
        the equalised slice, and the slice itself at noise ~1): sync and porch read as one 10 us low, the
        edge fit lands anywhere in it and the sync trailing edge is the porch's (up to 5 us late: black
        read on the picture, a dark frame, the next sync on its right edge); the blanking template is not
        fooled by a sync at porch level."""
        span = BLANK_SPAN_US * 1e-6
        n_lines = int((len(d) / ofs - t0) / T) - 1
        lo, hi = int(np.floor(-(span + 3e-6) * ofs)), int(np.ceil((span + pw + 3e-6) * ofs))
        n1, n2 = int(round(sw * ofs)), int(round(pw * ofs))
        if n_lines < 20 or n1 < 2 or n2 <= n1:
            return None
        tl = (t0 + np.arange(n_lines) * T) * ofs
        i0 = np.floor(tl).astype(np.int64)
        ok = (i0 + lo >= 0) & (i0 + hi + 1 < len(d))
        if ok.sum() < 20:
            return None
        fr = (tl[ok] - i0[ok]).astype(np.float32)[:, None]
        idx = i0[ok][:, None] + np.arange(lo, hi + 1)[None, :]
        p = np.median(d[idx] * (1 - fr) + d[idx + 1] * fr, 0)
        N = len(p)
        c = np.r_[0.0, np.cumsum(p, dtype=np.float64)]
        s = np.arange(int(np.ceil(-span * ofs)) - lo, int(span * ofs) - lo)
        s = s[(s >= 0) & (s + n2 <= N)]
        if len(s) < 3:
            return None
        G = np.array([[N, -n1, -n2], [-n1, n1, n1], [-n2, n1, n2]], np.float64)
        R = np.stack([np.full(len(s), c[-1]), c[s] - c[s + n1], c[s] - c[s + n2]])
        th = np.linalg.solve(G, R)
        sc = np.where((th[1] >= 0) & (th[2] >= 0), (th * R).sum(0), -np.inf)
        t2 = np.linalg.solve(G[np.ix_([0, 2], [0, 2])], R[[0, 2]])   # a sync pulled above the porch (b < 0): blanking only
        sc = np.where((th[1] < 0) & (t2[1] >= 0), (t2 * R[[0, 2]]).sum(0), sc)
        q = int(np.argmax(sc))
        if not np.isfinite(sc[q]):
            return None
        frac = 0.0
        if 0 < q < len(sc) - 1 and np.isfinite(sc[q - 1]) and np.isfinite(sc[q + 1]):
            y0, y1, y2 = sc[q - 1], sc[q], sc[q + 1]
            den = y0 - 2 * y1 + y2
            frac = 0.5 * (y0 - y2) / den if den < 0 else 0.0
        return (s[q] + frac + lo) / ofs

    @staticmethod
    def _sync_edges(d, ofs, t0, T, n_lines, win_us):
        """Sync leading edge time (s) of lines 0..n_lines-1 searched within +-win_us of t0 + n T:
        the 4.7 us box minimum, then a short step filter within +-0.6 us of it. -> (k, te)."""
        c = np.r_[0.0, np.cumsum(d, dtype=np.float64)]
        sw, a, b = (int(round(v * 1e-6 * ofs)) for v in (4.7, 0.5, 2.0))
        w, r = int(round(win_us * 1e-6 * ofs)), int(round(0.6e-6 * ofs))
        k = np.arange(n_lines)
        cen = np.round((t0 + k * T) * ofs).astype(np.int64)
        ok = (cen - w - r - a >= 0) & (cen + w + r + sw < len(d))
        k, cen = k[ok], cen[ok]
        if len(k) == 0:
            return k, np.zeros(0)
        i = cen[:, None] + np.arange(-w, w + 1)[None, :]
        j1 = i[np.arange(len(k)), np.argmin(c[i + sw] - c[i], 1)]
        i2 = j1[:, None] + np.arange(-r, r + 1)[None, :]
        m = (c[i2] - c[i2 - a]) / a - (c[i2 + b] - c[i2]) / b
        j = np.clip(np.argmax(m, 1), 1, m.shape[1] - 2)
        n = np.arange(len(j))
        y0, y1, y2 = m[n, j - 1], m[n, j], m[n, j + 1]
        den = y0 - 2 * y1 + y2
        frac = np.where(den < 0, 0.5 * (y0 - y2) / np.where(den < 0, den, -1.0), 0.0)
        return k, (i2[n, j] + frac) / ofs

    def _prior_blend(self, t0, T, se, dur, jit_us=0.0):
        """Weigh the block's line period against the prior (rate0, +-PRIOR_PPM): a weak block
        times its edges loosely. Edges jittering CLOCK_JIT_US or more give no usable slope (their errors
        are correlated: 2026-12-01 weak snapshots fitted -14..+73 ppm against the camera's +24): the
        prior's period is used. A clean fit that disagrees by more than 4 combined sigmas is kept as is
        (the VTX's clock moved since detection). The sync phase is held at mid-block."""
        T0 = 1 / self.rate0
        sp = PRIOR_PPM * 1e-6 * T0
        km = (dur / 2 - t0) / T
        if jit_us >= CLOCK_JIT_US:
            return t0 + km * (T - T0), T0
        if abs(T - T0) > 4 * np.hypot(se, sp):
            return t0, T
        Tn = (T / se ** 2 + T0 / sp ** 2) / (1 / se ** 2 + 1 / sp ** 2) if se > 0 else T
        return t0 + km * (T - Tn), Tn

    def _sync_noise(self, d, ofs, t0, T, n_lines):
        """Robust std (Hz) of the sync tip (1.0-3.8 us after the edge), each line's own level removed."""
        u = np.linspace(1.0e-6, 3.8e-6, 24)
        s = np.interp((t0 + np.arange(n_lines)[:, None] * T + u[None, :]) * ofs, np.arange(len(d)), d)
        return 1.4826 * float(np.median(np.abs(s - np.median(s, 1, keepdims=True))))

    # ---- colour -------------------------------------------------------------------
    def chroma(self, d: np.ndarray, ofs: float, dw: np.ndarray | None = None, check_noise: bool = False):
        """Colour frame of the lines raster() just mapped, from the discriminator output
        low-passed to 5.8 MHz (dw: the weighted discriminator, same filter, for the luma)
        -> (uint8 [rows, WIDTH, 3] or None, meta)."""
        tm = self._timing
        if tm is None:
            return None, {}
        cut = min(5.8e6, 0.45 * ofs)
        if self._tracks and self._harm is not None and len(self._e1[0][0]) == len(d):
            # the plain discriminator's harmonics are its own (the weighted one's short filter
            # attenuates them); the weighted one's were fitted before its low-pass
            d = d - self._tone_synth(ofs, self._harmonics(d, ofs, cut))
            if dw is not None:
                dw = dw - self._tone_synth(ofs, self._harm, (95, cut))
        C = CHROMA[self.std]
        T, fm = tm["T"], tm["fmap"]
        need = np.unique(np.r_[fm["pri"], fm["sec"]])
        need = need[need >= 1]
        if len(need) == 0:
            return None, dict(color=False)
        depth = tm["black"] - tm["sync"]                                  # luma "black" = blanking (porch)
        lines = np.arange(need[0] - 1, need[-1] + 1)                      # + the line before (PAL)
        tau = np.arange(LINE_GRID) * (T / LINE_GRID)
        tl = tm["t0"] + lines[:, None] * T + tau[None, :]
        ok = tl[-1, -1] * ofs < len(d) - 1
        if not ok or depth <= 0:
            return None, dict(color=False)
        if tm["noise"] > NOISY_COLOR:    # chroma is noise there: grey beats colour (colour killer)
            self._color_on = False
            return None, dict(color=False, color_killer="noise")
        if check_noise:                  # chroma from another slice than the luma (NTSC, equalised): its own noise
            n_l = int((len(d) / ofs - tm["t0"]) / T) - 1
            if self._sync_noise(d, ofs, tm["t0"], T, n_l) / max(tm["white"] - tm["black"], 1e-9) > NOISY_COLOR:
                self._color_on = False
                return None, dict(color=False, color_killer="noise")
        R = np.interp(tl * ofs, np.arange(len(d)), d)                     # Hz
        lo = np.exp(-2j * np.pi * (C["k"] / T) * tl)
        h = firwin(95, 1.0e6, fs=LINE_GRID / T)
        Cx = oaconvolve(2 * R * lo, h[None, :], mode="same", axes=1)        # complex chroma, Hz
        ca = cb = None
        if COMB:
            span0 = (C["white_per_sync"] - C["black_per_sync"]) * depth
            ca, cb = _comb_weights(R - np.real(Cx * np.conj(lo)), COMB_STEP[self.std], span0)
            Cx = _comb(Cx, ca, cb, COMB_STEP[self.std])
        tau_us = tau * 1e6
        # burst phasor from the gate alone (the 1 MHz chroma filter is ~6 us long: it would pull in
        # the sync edge and the picture); reference: the same gate 1 MHz below (audio is above).
        # Cameras place the burst up to ~0.4 us later than the standard (relative to the 50 % sync
        # edge): the gate is tried at BURST_SHIFT_US and the strongest field burst kept, as a TV's
        # generous burst gate
        best = None
        for sh in BURST_SHIFT_US:
            bg = (tau_us >= C["burst_us"][0] + sh) & (tau_us < C["burst_us"][1] + sh)
            Rg = R[:, bg] - R[:, bg].mean(1, keepdims=True)
            zb = (2 * Rg * lo[:, bg]).mean(1)
            lo_off = np.exp(-2j * np.pi * (C["k"] / T - 1.0e6) * tl[:, bg])
            zo = (2 * Rg * lo_off).mean(1)
            # field burst: |mean zb[l] conj zb[l-2]| is the burst power with the noise averaged out
            pb = np.abs(np.mean(zb[2:] * np.conj(zb[:-2])))
            po = np.abs(np.mean(zo[2:] * np.conj(zo[:-2])))
            # floored at its noise expectation (|mean of n noise products| ~ power / sqrt(n)): a
            # reference small by chance would make any gate look like a burst
            po = max(po, float(np.mean(np.abs(zo) ** 2)) / np.sqrt(max(len(zo) - 2, 1)))
            fld = float(np.sqrt(pb / max(po, 1e-18)))
            if best is None or fld > best[0]:
                best = (fld, sh, zb, zo)
        fld, sh, zb, zo = best
        ratio = np.abs(zb) / np.maximum(np.abs(zo), 1e-9)
        meta = dict(color=False, burst_ratio=round(float(np.median(ratio[1:])), 2), burst_field=round(fld, 2),
                    burst_gate_us=sh)
        swing = 0.0
        if self.std == "pal":
            q = zb[1:] * np.conj(zb[:-1])
            q = q / np.maximum(np.abs(q), 1e-30)
            swing = float(np.abs(np.mean(q * (-1.0) ** np.arange(len(q)))))
            meta["burst_swing"] = round(swing, 3)
        if (fld < (BURST_HOLD if self._color_on else BURST_MIN)
                and swing < (SWING_HOLD if self._color_on else SWING_MIN)):
            self._color_on = False
            return None, meta
        # phase reference: the burst averaged over same-parity neighbours
        zs = np.empty_like(zb)
        for par in (0, 1):
            z = zb[par::2]
            c = np.r_[0, np.cumsum(z)]
            i = np.arange(len(z))
            a, b = np.maximum(i - BURST_SMOOTH, 0), np.minimum(i + BURST_SMOOTH + 1, len(z))
            zs[par::2] = (c[b] - c[a]) / (b - a)
        # burst sin(ph + theta) mixes to e^{j(theta - pi/2)}: NTSC theta = pi, PAL pi -+ pi/4 (ITU-R BT.470:
        # +135 deg on the lines that carry +V, so the line whose burst lags the mean is the +V line)
        zn = zs / np.maximum(np.abs(zs), 1e-9)
        if self.std == "pal":
            ref = zn[1:] + zn[:-1]
            sw = np.where(np.angle(zn[1:] * np.conj(ref)) < 0, 1.0, -1.0)
        else:
            ref = zn[1:]
            sw = np.ones(len(ref))
        rot = np.exp(-1j * (np.angle(ref) - np.pi / 2))
        a_us, len_us = self.p["active_us"]
        u = a_us + np.arange(WIDTH) * (len_us / WIDTH)
        j = np.interp(u, tau_us, np.arange(LINE_GRID))                    # active part onto WIDTH columns
        j0 = np.minimum(j.astype(np.int64), LINE_GRID - 2); fr = j - j0
        def grid(A):
            return A[:, j0] * (1 - fr) + A[:, j0 + 1] * fr
        # luma (chroma removed), levels from the sync depth; a luma whiter than SYNC_COMPRESSED x the
        # white the sync depth allows means a compressed sync (weak VTX near the FM threshold, or the
        # VTX itself): the depth is then scaled to the picture
        if dw is not None:
            Rw = np.interp(tl * ofs, np.arange(len(dw)), dw)
            Cw = oaconvolve(2 * Rw * lo, h[None, :], mode="same", axes=1)
            if ca is not None:
                Cw = _comb(Cw, ca, cb, COMB_STEP[self.std])
            Yhz = grid((Rw - np.real(Cw * np.conj(lo)))[1:])
        else:
            Yhz = grid(R[1:] - np.real(Cx[1:] * np.conj(lo[1:])))
        rows = need - lines[1]
        def levels(dp):
            bl = tm["black"] + C["black_per_sync"] * dp
            return bl, (C["white_per_sync"] - C["black_per_sync"]) * dp
        black, span = levels(depth)
        wy = float(np.percentile(Yhz[rows], 99.5))
        compressed = wy - black > SYNC_COMPRESSED * span
        if compressed:
            depth *= (wy - black) / span
            black, span = levels(depth)
        meta["sync_compressed"] = bool(compressed)
        # ACC: the burst is burst_per_sync x the sync depth; chroma to luma units (white - black = 1)
        acc = C["burst_per_sync"] * depth / float(np.median(np.abs(zs[1:]))) / span
        Cn = Cx[1:] * (rot * acc)[:, None]
        U = -np.imag(Cn)
        V = np.real(Cn) * sw[:, None]
        if self.std == "pal":                                             # delay line
            Cp = Cx[:-1] * (np.r_[rot[:1], rot[:-1]] * acc)[:, None]
            swp = np.r_[-sw[:1], sw[:-1]]
            U = 0.5 * (U - np.imag(Cp))
            V = 0.5 * (V + np.real(Cp) * swp[:, None])
        Y = (Yhz - black) / span
        U, V = grid(U), grid(V)
        # FM noise rises with frequency: the chroma (4.4 MHz) is far noisier than the luma, its FM
        # clicks colour confetti; a 3x3 median at half the width (same-field lines; ~3x6 pixels)
        # removes them at no visible cost to the chroma's ~1 MHz detail. Below the FM threshold the
        # luma is median filtered too.
        U, V = (_chroma_median(A) for A in (U, V))
        if tm["med"]:
            Y = self._noisy_luma(Y, tm["med"])
        F = self._weave(np.stack([Y, U, V], -1).astype(np.float32), lines[1], fm)
        Y, U, V = F[..., 0], F[..., 1], F[..., 2]
        U, V = (_guided(Y, A, *CHROMA_GF) for A in (U, V))
        Y = _guided(Y, Y, *LUMA_GF, (LUMA_GF_K * tm["noise"]) ** 2)
        # soft colour killer: saturation x the chroma's Wiener gain from the per-line burst / off-subcarrier
        # ratio r (noise alone ~1): (r^2 - 1) / (r^2 - 1 + COLOR_GAIN_K); grey beats noisy colour below r ~2
        r2 = float(np.median(ratio[1:])) ** 2 - 1.0
        gain = max(r2, 0.0) / (max(r2, 0.0) + COLOR_GAIN_K) if COLOR_GAIN_K > 0 else 1.0
        U, V = U * gain, V * gain
        rgb = np.stack([Y + 1.140 * V, Y - 0.395 * U - 0.581 * V, Y + 2.032 * U], -1)
        meta.update(color=True, color_gain=round(gain, 2))
        self._color_on = True
        return (np.clip(rgb, 0, 1) * 255).astype(np.uint8), meta

    def _noisy_luma(self, A, med):
        """Luma rows [.., WIDTH] below the FM threshold: low-passed to NOISY_LUMA_HZ along the line (FM noise grows
        with frequency), then a med x med median (FM clicks; dense ones merge into blobs wider than 3 pixels)."""
        if NOISY_LUMA_HZ:
            px = WIDTH / (self.p["active_us"][1] * 1e-6)
            A = convolve1d(A, firwin(NOISY_LUMA_TAPS, min(NOISY_LUMA_HZ / (px / 2), 0.99)), axis=1, mode="nearest")
        return median_filter(A, med, mode="nearest")

    @staticmethod
    def _fold(d, fs, rate, nbf):
        ph = (np.arange(len(d)) / fs * rate) % 1.0
        b = (ph * nbf).astype(np.int64)
        return np.bincount(b, d, nbf) / np.maximum(np.bincount(b, minlength=nbf), 1)


def _long_gaps(fm, H):
    """Frame rows [H] in runs of more than HOLD_GAP rows that neither field fills (an interference burst over both
    fields' lines): interpolating across them smears one line down the frame; process() holds the last frame's."""
    have = np.zeros(H, bool)
    for key, rk in (("pri", "pri_rows"), ("sec", "sec_rows")):
        ok = fm[key] >= 0
        have[fm[rk][ok]] = True
    miss = ~have
    if not have.any() or not miss.any():
        return None
    edge = np.flatnonzero(np.diff(np.r_[0, miss.astype(np.int8), 0]))
    out = np.zeros(H, bool)
    for a, b in zip(edge[0::2], edge[1::2]):
        if b - a > HOLD_GAP:
            out[a:b] = True
    return out if out.any() else None


def _chroma_median(A):
    """3x3 median of a chroma plane at half its width, back to full width (linear)."""
    w = A.shape[1]
    h = median_filter(0.5 * (A[:, 0:w - 1:2] + A[:, 1::2]), 3, mode="nearest")
    x = np.arange(w) / 2.0 - 0.25
    i0 = np.clip(np.floor(x).astype(np.int64), 0, h.shape[1] - 1)
    i1 = np.minimum(i0 + 1, h.shape[1] - 1)
    fr = np.clip(x - np.floor(x), 0, 1).astype(A.dtype)
    return h[:, i0] * (1 - fr) + h[:, i1] * fr


def _guided(I, p, ry, rx, eps):
    """Guided filter (He et al.) of p with guide I over (2 ry + 1) x (2 rx + 1) boxes (edges repeated):
    per box the linear fit p ~ a I + b (a = cov(I, p) / (var(I) + eps)), the fits averaged. Where I is
    flat (var << eps) p is averaged; where I has an edge, p keeps the edge. float64 inside, float32 out."""
    from scipy.ndimage import uniform_filter
    I = np.asarray(I, np.float64)
    p = np.asarray(p, np.float64)
    eps = max(float(eps), 1e-8)                 # a noiseless synthetic block: no 0 / 0
    size = (2 * ry + 1, 2 * rx + 1)

    def box(a):
        return uniform_filter(a, size, mode="nearest")
    mI, mp = box(I), box(p)
    a = (box(I * p) - mI * mp) / (box(I * I) - mI * mI + eps)
    b = mp - a * mI
    return (box(a) * I + box(b)).astype(np.float32)


def _hits(y, ofs):
    """Interference bursts on the slice -> bool per sample (HIT_DB over the median power, padded) or None."""
    n = len(y)
    w = max(int(round(HIT_AVG_US * 1e-6 * ofs)), 1)
    if n < 4 * w:
        return None
    p = y.real.astype(np.float64) ** 2 + y.imag.astype(np.float64) ** 2
    c = np.r_[0.0, np.cumsum(p)]
    s = (c[w:] - c[:-w]) / w                         # s[i]: mean of p[i:i + w]
    m = float(np.median(s))
    if m <= 0:
        return None
    on = s > m * 10 ** (HIT_DB / 10)
    if not on.any():
        return None
    pad = int(round(HIT_PAD_US * 1e-6 * ofs))
    ci = np.r_[0, np.cumsum(on)]
    i = np.arange(n)
    a, b = np.clip(i - w + 1 - pad, 0, len(on)), np.clip(i + pad + 1, 0, len(on))   # windows touching sample i
    return ci[b] - ci[a] > 0


def _env_spread_db(y, hit=None):
    """Frequency selectivity of an FM slice: the mean envelope power per bin of the (EQ_GATE_AVG-averaged)
    instantaneous frequency, EQ_GATE_BINS bins over its mean +- 2.5 std; -> max / min of the populated bins (dB).
    A flat channel: 0 (noise only); multipath: the envelope follows the frequency. hit: samples left out."""
    x = np.asarray(y, np.complex128)
    if len(x) < 4 * EQ_GATE_AVG:
        return 0.0
    f = np.angle(x[1:] * np.conj(x[:-1]))
    p = x.real[1:] ** 2 + x.imag[1:] ** 2
    k = EQ_GATE_AVG
    cf = np.r_[0.0, np.cumsum(f)]
    cp = np.r_[0.0, np.cumsum(p)]
    fa = (cf[k:] - cf[:-k]) / k
    pa = (cp[k:] - cp[:-k]) / k
    if hit is not None:                                # windows touching an interference burst
        ch = np.r_[0, np.cumsum(hit[1:])]
        keep = ch[k:] - ch[:-k] == 0
        fa, pa = fa[keep], pa[keep]
        if len(fa) < 4 * EQ_GATE_AVG:
            return 0.0
    m, s = float(fa.mean()), float(fa.std())
    if s <= 0:
        return 0.0
    lo = m - 2.5 * s
    b = np.clip(np.floor((fa - lo) / (5.0 * s) * EQ_GATE_BINS), 0, EQ_GATE_BINS - 1).astype(np.int64)
    cnt = np.bincount(b, minlength=EQ_GATE_BINS)
    sm = np.bincount(b, pa, EQ_GATE_BINS)
    ok = cnt > len(fa) / EQ_GATE_BINS / 10
    if ok.sum() < 2:
        return 0.0
    mm = sm[ok] / cnt[ok]
    return float(10 * np.log10(mm.max() / max(mm.min(), 1e-30)))


def _cma(y, hit=None):
    """Blind constant-modulus equaliser (Godard p=2, block LMS), zero phase, of an FM slice. An FM VTX has a constant
    envelope; a frequency-selective channel (multipath: ground, walls, a moving drone fading at a few hundred Hz;
    the front end's own response) makes the envelope follow the instantaneous frequency: FM clicks, a noisy
    sync tip, washed-out and banded colour. The equaliser flattens the amplitude response. Its taps are kept
    conjugate-symmetric (a real response, no phase): CMA cannot see phase, and a free equaliser settled on
    +-100 deg phase responses that turned a blue tray orange. Live 2026-12-01: a night flight's worst hue bands
    24.8 -> 10.1; the weak 1.2 GHz VTX's sync-tip noise 0.81 -> 0.11; the blue trays bluer. Only on a
    frequency-selective slice (_env_spread_db >= EQ_GATE_DB; interference-burst samples, hit, left out). It stays on
    for a weak VTX: the sync tip gets a little noisier, but the picture's bright (high-frequency) parts come out
    of the noise (2026-12-01 weak 5740 MHz snapshots: off, they were speckle). Float64 throughout (C++ parity).
    -> (slice, spread dB, applied)."""
    x = np.asarray(y, np.complex128)
    n = len(x)
    s2 = float(np.median(np.abs(x) ** 2)) if n else 0.0
    spread = _env_spread_db(x, hit) if n >= EQ_BLOCK * 4 and s2 > 0 else 0.0
    if n < EQ_BLOCK * 4 or s2 <= 0 or spread < EQ_GATE_DB:
        return np.asarray(y, np.complex64), spread, False
    x = x / np.sqrt(s2)
    h = EQ_TAPS // 2
    xp = np.r_[np.zeros(h), x, np.zeros(h)]
    X = np.lib.stride_tricks.sliding_window_view(xp, EQ_TAPS)[:, ::-1]      # X[n, k] = x[n + h - k]
    nb = (n + EQ_BLOCK - 1) // EQ_BLOCK
    p2 = np.abs(x) ** 2
    pb = np.add.reduceat(p2, np.arange(0, n, EQ_BLOCK)) / np.diff(np.r_[np.arange(0, n, EQ_BLOCK), n])
    ref = float(np.median(pb))
    w = np.zeros(EQ_TAPS, np.complex128)
    w[h] = 1.0
    out = np.empty(n, np.complex128)
    for _ in range(EQ_PASSES):
        for bi in range(nb):
            a = bi * EQ_BLOCK
            Xb = X[a:a + EQ_BLOCK]
            o = Xb @ w
            out[a:a + EQ_BLOCK] = o
            if pb[bi] > EQ_SKIP * ref or pb[bi] < ref / EQ_SKIP:
                continue
            e = o * (np.minimum(o.real ** 2 + o.imag ** 2, EQ_CLIP) - 1.0)
            w = w - (EQ_MU / max(pb[bi] * EQ_TAPS, 1e-6)) * (Xb.conj() * e[:, None]).mean(0)
            w = 0.5 * (w + np.conj(w[::-1]))   # zero phase (conjugate-symmetric taps: a real response)
            g0 = w.sum().real
            if abs(g0) > 1e-12 and g0 < 0:
                w = -w
    return (out * np.sqrt(s2)).astype(np.complex64), spread, True


def _fast_len_below(n):
    """The largest length <= n with only small prime factors (scipy next_fast_len's), at most 1 % below
    (else n)."""
    m = n
    while m > 0.99 * n:
        if sfft.next_fast_len(m) == m:
            return m
        m -= 1
    return n


def _fast_fs(L, fs, want):
    """The slice rate at or just above `want` whose length (of a block of L samples at fs) has only
    small prime factors: the slice's inverse FFT is then fast (a prime length costs as much as the
    block's own FFT)."""
    M = sfft.next_fast_len(max(16, int(round(L * want / fs))))
    return M * fs / L


def _ela(U, D):
    """Edge-directed line average of the rows above (U) and below (D), [k, W, C]: per pixel the
    direction s in -ELA_MAX..ELA_MAX whose luma pair U[x + s], D[x - s] agrees best (|difference|
    summed over 3 pixels, + ELA_BIAS |s| per pixel), their mean, kept between U[x] and D[x] (a
    median with the vertical pair: no new extremes in texture or noise). Smooth diagonals where the
    plain average leaves stair steps."""
    u0, d0 = U[..., 0], D[..., 0]
    W = u0.shape[1]
    x = np.arange(W)

    def box3(a):
        p = np.pad(a, ((0, 0), (1, 1)), mode="edge")
        return p[:, :-2] + p[:, 1:-1] + p[:, 2:]
    best = box3(np.abs(u0 - d0))
    bd = np.zeros(u0.shape, np.int64)
    for sft in range(-ELA_MAX, ELA_MAX + 1):
        if sft == 0:
            continue
        iu, idn = np.clip(x + sft, 0, W - 1), np.clip(x - sft, 0, W - 1)
        c = box3(np.abs(u0[:, iu] - d0[:, idn])) + 3 * ELA_BIAS * abs(sft)
        better = c < best
        best = np.where(better, c, best)
        bd = np.where(better, sft, bd)
    iu = np.clip(x[None, :] + bd, 0, W - 1)
    idn = np.clip(x[None, :] - bd, 0, W - 1)
    rows = np.arange(len(U))[:, None]
    e = 0.5 * (U[rows, iu] + D[rows, idn])
    return np.clip(e, np.minimum(U, D), np.maximum(U, D)).astype(np.float32)


def _field_detail(raster, fm):
    """How much picture a noisy frame holds: the correlation of the two fields' detail (each line minus its
    own mean, smoothed over 8 samples: level bands and single clicks do not count) on the frame rows they share,
    the best of the pairing and its +-1 line neighbours (a wrong parity), or None without two fields. A
    picture's adjacent lines agree; noise in two fields 20 ms apart does not."""
    p, s = fm["pri"], fm["sec"]
    best = None
    for k in (-1, 0, 1):
        sk = s + k
        ok = (p >= 0) & (s >= 0) & (sk >= 0) & (sk < len(raster)) & (p < len(raster))
        if ok.sum() < 50:
            continue
        A = uniform_filter1d(raster[p[ok]], 8, axis=1, mode="nearest")
        B = uniform_filter1d(raster[sk[ok]], 8, axis=1, mode="nearest")
        A = A - A.mean(1, keepdims=True)
        B = B - B.mean(1, keepdims=True)
        den = float(np.sqrt((A * A).sum() * (B * B).sum()))
        if den > 0:
            c = float((A * B).sum()) / den
            best = c if best is None else max(best, c)
    return best


def _comb_weights(Yr, s, span):
    """Per line and grid sample, how much the line s above (a) and s below (b) count in the comb:
    1 where their luma (|difference| smoothed over COMB_SMOOTH samples, in units of span) is within
    COMB_LO, 0 beyond COMB_HI; 0 where the neighbour is outside the block."""
    from scipy.ndimage import uniform_filter1d
    n = len(Yr)
    a = np.zeros(Yr.shape)
    b = np.zeros(Yr.shape)
    if n > s and span > 0:
        dif = uniform_filter1d(np.abs(Yr[s:] - Yr[:-s]), COMB_SMOOTH, axis=1, mode="nearest") / span
        w = np.clip((COMB_HI - dif) / (COMB_HI - COMB_LO), 0, 1)
        a[s:] = w                      # line n with n - s
        b[:-s] = w                     # line n with n + s
    return a, b


def _comb(Cx, a, b, s):
    """Comb-filtered chroma: Cx + (a (Cx[n-s] - Cx) + b (Cx[n+s] - Cx)) / (2 max(1, a + b)):
    (C[n-s] + 2 C[n] + C[n+s]) / 4 with both neighbours, (C[n] + C[n+-s]) / 2 with one, C[n] alone."""
    up = np.zeros_like(Cx)
    dn = np.zeros_like(Cx)
    up[s:] = Cx[:-s] - Cx[s:]
    dn[:-s] = Cx[s:] - Cx[:-s]
    return Cx + (a * up + b * dn) / (2 * np.maximum(1.0, a + b))


def _seg_ids(idx, Ls):
    """(index block, segment length, id offset) per blanking segment kind, ids running on."""
    off = 0
    for v, L in zip(idx, Ls):
        yield v, L, off
        off += len(v) // L
