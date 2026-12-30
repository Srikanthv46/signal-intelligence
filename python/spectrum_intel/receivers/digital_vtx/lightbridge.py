"""DJI Lightbridge video downlink: matched search for its fixed comb-2 preamble (bench 2026-12-30).

The downlink is CP-OFDM with the 802.16e 10 MHz numerology: 1024-FFT at 11.2 MS/s (10.9375 kHz SCS, Tu 91.43 us),
CP 128 = 1/8, 864 used subcarriers (-432..+432, DC null, 9.46 MHz), bursts of irregular length (0.5-10 ms). Some
bursts start with one fixed 1024-sample symbol with energy on the even subcarriers only (two identical 512-sample
halves) and no cyclic prefix, every 14.000 ms (bench/ofdm_2427_20260130/preamble.py: the user's Phantom capture,
two instances 14.000 ms apart, correlation 0.91; the same symbol in testdata DJI_Phantom_4_20251119-182450, 14.0 ms
apart, same sequence on every sub-band). The blind CP scan finds the link only above a few dB in-band SNR;
correlating with the preamble (preamble.py engine) finds it below the noise.

Search: per slice of ~16.8 MS/s (+-7 MHz, every 3 MHz across 2.400-2.4835 and 5.725-5.850 GHz inside the
capture; carriers +-2 MHz around each centre, so the 9.46 MHz preamble stays inside its slice), delay-multiply
candidates folded over 14 ms, coherent check over every carrier, purity or carrier-by-carrier sequence coherence (a
multipath channel lowers the first: the Phantom 4 capture's preamble, purity 0.39, coherence 0.89), then the link's
other preambles 14 ms apart.
The whole band is always searched (a second, weaker Lightbridge beside a strong one is not skipped).

Walksnail / Artosyn AR8030 share the SCS and a comb-2 training symbol but not this preamble: Walksnail video is a
2048-FFT 18.9 MHz link at 5.8 GHz with a 7.163 ms frame; its correlation with this template is noise-like.
"""
from __future__ import annotations


from . import preamble as PR
from .lightbridge_tpl import IQ_INT8_B64, LENGTH, RATE

BANDS = ((2.400e9, 2.4835e9), (5.725e9, 5.850e9))   # Lightbridge 2.4 GHz; Lightbridge 2 also 5.8 GHz (research 02)
FRAME_S = 14.000e-3             # preamble period (bench: 14.000 ms in both captures)
TU_S, CP_S = 1 / 10937.5, 1 / 10937.5 / 8
PRE_S = LENGTH / RATE           # the preamble: one 1024-sample symbol, no CP (91.43 us)
BW_HZ = 865 * 10937.5           # -432..+432 subcarriers (9.46 MHz)
USED_SC = 864
D = 64                          # delay of the delay-multiply (samples at the slice rate): bench sweep
SLICE_RATE = 16.8e6
SLICE_HALF, SLICE_STEP, SLICE_EDGE = 7.0e6, 3.0e6, 4.5e6
MIN_FS = 14e6                   # the 9.46 MHz preamble and its slice need a capture this wide
Z_COH = 8.0                     # coherent check of a candidate
COH_MIN = 0.75                  # sequence coherence of a candidate failing purity (multipath): real 0.89-1.0 (two
                                # sessions), Walksnail video's comb-2 training symbol 0.47, other matches <= 0.61

SPEC = PR.Spec(name="lightbridge", b64=IQ_INT8_B64, length=LENGTH, rate=RATE, bands=BANDS, frame_s=FRAME_S,
               burst_s=PRE_S, bw_hz=BW_HZ, d=D, slice_rate=SLICE_RATE, slice_half=SLICE_HALF, slice_step=SLICE_STEP,
               slice_edge=SLICE_EDGE, min_fs=MIN_FS, n_fold=8, z_fold=3.5, n_raw=4, z_raw=6.0, z_coh=Z_COH,
               z_track=6.0, purity_gate=2.0, purity_min=0.5, coh_min=COH_MIN)
TPL = PR.template(SPEC)


def search(slicer, fs, fc, n, noise, log=None):
    """Lightbridge links in a block of n samples (preamble.search with SPEC). slicer(f_off, half_bw, rate) -> (y, ofs)
    (detector._slice32 on the block FFT); noise: the capture's noise floor, power per sample over fs.
    Returns [dict(center_off, ofs, bursts=[(t_s, z)], snr_db, z)] (bursts = preambles), strongest first."""
    return PR.search(SPEC, slicer, fs, fc, n, noise, log=log)


def frame_period(times):
    """Preamble period (s) from >= 2 preamble starts on the 14 ms lattice, or None."""
    return PR.frame_period(SPEC, times)
