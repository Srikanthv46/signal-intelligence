"""Microwave-oven detector (2400-2500 MHz).

A household oven's magnetron runs from the mains through a half-wave voltage doubler: it emits during one half
of every mains cycle (~7 ms on in each 20 ms at 50 Hz) and its frequency follows the anode voltage, so in each
burst one strong, noisy carrier rises a few MHz and falls back (an arch, "reverse U", in time-frequency). The
start and end of each half-cycle are wideband noise.

The detector reads the coarse STFT the energy detector already computed (1024-pt Hann, 60 kHz x 16.7 us at
61.44 MSps), so it adds no FFT:

1. bins inside 2400-2500 MHz and the inner 90 % of the capture; log power over each bin's median over time
   (every 4th frame), smoothed 4 frames x 3 bins; the contrast of each bin over its neighbours PEAK_SEP_HZ either
   side (a narrow carrier stands out, the inside of a wide Wi-Fi / OFDM signal does not);
2. per frame every contrast peak >= RIDGE_DB (up to MAX_PEAKS, >= PEAK_SEP_HZ apart), not only the strongest:
   a weak oven beside a strong Wi-Fi channel is still seen;
3. the peaks are linked into tracks (several at once): a peak continues the nearest active track < STEP_HZ away
   whose last peak is <= 0.4 ms earlier; a track of RUN_MIN_S..RUN_MAX_S with peaks in >= 80 % of its frames is a
   candidate;
4. it must move (median-filtered track spans SPAN_MIN_HZ..SPAN_MAX_HZ: Bluetooth / GFSK packets and carriers
   stay put) and is extended over the noisy start / end of the half-cycle (excess >= EXT_DB within EXT_HZ of
   where the track starts / ends, <= EXT_MAX_S each side);
5. on-time ON_MIN_S..ON_MAX_S (a burst cut by the block edge may be shorter);
6. bursts overlapping in time keep the stronger; two or more bursts spaced one mains period apart (20 ms at 50 Hz,
   16.7 ms at 60 Hz, within 3 ms) give the higher confidence; the mains frequency is named only when one of the two fits every spacing (the noisy
   burst starts jitter by ~2 ms, so 17-19.7 ms fits both).

Imports only numpy / scipy and spectrum_intel.core.
"""
from __future__ import annotations

import numpy as np

from spectrum_intel.core.emission import Emission

BAND_HZ = (2400e6, 2500e6)
INNER = 0.45                 # fraction of fs each side of the centre that is used
RIDGE_DB = 12.0              # peak: smoothed excess over the bin's median
CONTRAST_DB = 8.0            # peak: excess over the mean of its sides (PEAK_IN_HZ..PEAK_SEP_HZ either side)
PEAK_IN_HZ = 0.5e6           # the sides start this far from the peak (the carrier's own width)
PEAK_SEP_HZ = 1.5e6          # ... and end this far; peaks of one frame at least this far apart
MAX_PEAKS = 8                # peaks kept per frame (strongest contrast first)
STEP_HZ = 1.0e6              # max peak move between frames of one track
GAP_S = 0.4e-3               # max gap inside a track
MERGE_GAP_S = 1.0e-3         # one burst split by a dropout of the ridge: pieces this close, tracks within EXT_HZ
RUN_MIN_S, RUN_MAX_S = 2.5e-3, 12e-3
RUN_FILL = 0.8
SPAN_MIN_HZ, SPAN_MAX_HZ = 1.0e6, 15e6
TRACK_HALF = 7               # median filter of the track: 15 ridge frames (~0.25 ms)
EXT_DB = 9.0                 # extension over the noisy start / end of the half-cycle
EXT_HZ = 4e6                 # around where the track starts / ends; pieces' tracks this close merge
EXT_MISS = 3                 # frames without the ridge that end an extension
EXT_MAX_S = 2.5e-3
ON_MIN_S, ON_MAX_S = 3.5e-3, 11e-3
EDGE_MIN_S = 2.5e-3          # a burst cut by the block edge
MAINS = ((50.0, 20e-3), (60.0, 1 / 60))
MAINS_TOL_S = 3e-3
MIN_BINS = 64
CONF_PERIODIC, CONF_SINGLE = 0.8, 0.6


def stft_power(x: np.ndarray, fs: float, fc: float, nfft: int = 1024):
    """Standalone path (tests, bench): the pipeline's coarse STFT (detect.stft: non-overlapping Hann frames,
    single-precision scipy FFT)."""
    import scipy.fft as sfft
    n = len(x) // nfft
    w = np.hanning(nfft).astype(np.float32)
    S = sfft.fft(np.asarray(x[:n * nfft], np.complex64).reshape(n, nfft) * w, axis=1, workers=-1)
    P = (np.abs(sfft.fftshift(S, axes=1)) ** 2 / np.sum(w ** 2)).astype(np.float32)
    f = fc + (np.arange(nfft) - nfft // 2) * fs / nfft
    return P, f, nfft / fs


def _grid(P, f, fs, fc):
    """-> (Es, fr): smoothed excess (dB over each bin's median) and the bin frequencies; None when the capture has
    too few 2400-2500 MHz bins."""
    keep = np.where((np.abs(f - fc) < INNER * fs) & (f >= BAND_HZ[0]) & (f <= BAND_HZ[1]))[0]
    if len(keep) < MIN_BINS or P.shape[0] < 8:
        return None
    L = 10 * np.log10(P[:, keep] + np.float32(1e-20))           # float32: thresholds have dB margins
    E = L - np.median(L[::4], axis=0)
    c = np.cumsum(np.vstack([np.zeros((1, E.shape[1])), E]), axis=0)
    Es = (c[4:] - c[:-4]) / 4                                   # frame i covers frames i..i+3
    Es = (Es[:, :-2] + Es[:, 1:-1] + Es[:, 2:]) / 3             # bin j covers bins j..j+2 (centre j+1)
    return Es, f[keep][1:-1]


def _contrast(Es, cs, ri, ti, bj, d0, d1):
    """Excess of bins (ti, bj) over the higher of the mean excess d0..d1 bins to the left and to the right (cs[ri]:
    the cumulative sum of row ti of Es with a leading 0; a side outside the band is ignored), at most the excess.
    A narrow peak stands out from both sides, the inside or the edge of a wide signal does not; a floor raised by a
    strong neighbour's spill lowers both sides alike."""
    nb = Es.shape[1]
    e = Es[ti, bj]
    lo0, lo1 = np.maximum(bj - d1, 0), np.maximum(bj - d0 + 1, 0)            # left bins lo0..lo1-1
    hi0, hi1 = np.minimum(bj + d0, nb), np.minimum(bj + d1 + 1, nb)          # right bins hi0..hi1-1
    nl, nr = lo1 - lo0, hi1 - hi0
    with np.errstate(invalid="ignore", divide="ignore"):
        ml = np.where(nl > 0, (cs[ri, lo1] - cs[ri, lo0]) / np.maximum(nl, 1), -np.inf)
        mr = np.where(nr > 0, (cs[ri, hi1] - cs[ri, hi0]) / np.maximum(nr, 1), -np.inf)
    return np.minimum(e - np.maximum(ml, mr), e)


def _peaks(Es, d0, d1):
    """Per frame, every local maximum (over frequency) of the excess that is >= RIDGE_DB and stands out from its
    sides by >= CONTRAST_DB, highest contrast first, at least d1 bins apart, at most MAX_PEAKS:
    {frame: [bin, ...]}."""
    E1 = Es[:, 1:-1]
    ti, bj = np.nonzero((E1 >= RIDGE_DB) & (E1 >= Es[:, :-2]) & (E1 > Es[:, 2:]))
    bj = bj + 1
    out = {}
    if len(ti) == 0:
        return out
    rows = ti[np.concatenate([[0], np.flatnonzero(np.diff(ti)) + 1])]   # frames with candidates (ti is sorted)
    rmap = np.zeros(Es.shape[0], np.intp)
    rmap[rows] = np.arange(len(rows))
    cs = np.zeros((len(rows), Es.shape[1] + 1))                        # their cumulative sums only
    cs[:, 1:] = np.cumsum(Es[rows], axis=1)
    cv = _contrast(Es, cs, rmap[ti], ti, bj, d0, d1)
    m = cv >= CONTRAST_DB
    ti, bj, cv = ti[m], bj[m], cv[m]
    if len(ti) == 0:
        return out
    cut = np.flatnonzero(np.diff(ti)) + 1
    starts = np.concatenate([[0], cut])
    ends = np.concatenate([cut, [len(ti)]])
    for s0, s1 in zip(starts.tolist(), ends.tolist()):
        if s1 - s0 == 1:
            out[int(ti[s0])] = [int(bj[s0])]
            continue
        order = sorted(range(s0, s1), key=lambda k: (-cv[k], bj[k]))
        kept = []
        for k in order:
            b = int(bj[k])
            if all(abs(b - q) >= d1 for q in kept):
                kept.append(b)
                if len(kept) == MAX_PEAKS:
                    break
        out[int(ti[s0])] = kept
    return out


def _tracks(peaks, fr, dt):
    """Link the peaks of all frames into tracks: a peak continues the active track whose last peak is < STEP_HZ
    away (nearest; ties: the older track) and <= GAP_S earlier, else it starts a new track. Several tracks run at
    once, so a weak signal beside a strong one keeps its own track. -> [(frames, bins)]."""
    maxgap = int(GAP_S / dt)
    tracks, active = [], []
    for i in sorted(peaks):
        active = [t for t in active if i - tracks[t][0][-1] <= maxgap]
        used = set()
        for b in peaks[i]:
            best, bd = None, STEP_HZ
            for t in active:
                if t in used:
                    continue
                df = abs(fr[b] - fr[tracks[t][1][-1]])
                if df < bd:
                    best, bd = t, df
            if best is None:
                tracks.append(([i], [b]))
                active.append(len(tracks) - 1)
                used.add(len(tracks) - 1)
            else:
                tracks[best][0].append(i)
                tracks[best][1].append(b)
                used.add(best)
    return tracks


def _track(v):
    """Running median over 2 * TRACK_HALF + 1 values, the window truncated at the ends."""
    n, h = len(v), TRACK_HALF
    out = np.empty(n)
    if n > 2 * h:
        out[h:n - h] = np.median(np.lib.stride_tricks.sliding_window_view(v, 2 * h + 1), axis=1)
        idx = list(range(h)) + list(range(n - h, n))
    else:
        idx = range(n)
    for i in idx:
        out[i] = np.median(v[max(0, i - h):i + h + 1])
    return out


def _shape(tr):
    k = int(np.argmax(tr))
    pos = k / max(1, len(tr) - 1)
    rise, fall = tr[k] - tr[0], tr[k] - tr[-1]
    if rise >= 0.5e6 and fall >= 0.5e6:
        return "rise-fall", pos
    if rise >= 0.5e6:
        return "rising", pos
    if fall >= 0.5e6:
        return "falling", pos
    return "flat", pos


def measure(P, f, dt, fs, fc):
    """-> (bursts, diagnostics). Each burst: dict of frame indices, times, track and level."""
    g = _grid(P, f, fs, fc)
    if g is None:
        return [], {"reason": "fewer than 64 bins in 2400-2500 MHz or too few frames"}
    Es, fr = g
    n = Es.shape[0]
    df = fr[1] - fr[0]
    tracks = _tracks(_peaks(Es, int(round(PEAK_IN_HZ / df)), int(round(PEAK_SEP_HZ / df))), fr, dt)
    pieces, bursts, rejected = [], [], []
    ext_max = int(EXT_MAX_S / dt)
    for frames, bins in tracks:
        a, b = frames[0], frames[-1]
        dur = (b - a + 1) * dt
        if not (RUN_MIN_S <= dur <= RUN_MAX_S) or len(frames) < RUN_FILL * (b - a + 1):
            continue
        ff = fr[bins]
        tr = _track(ff)
        span = float(tr.max() - tr.min())
        if not (SPAN_MIN_HZ <= span <= SPAN_MAX_HZ):
            rejected.append({"t_s": round(a * dt, 5), "why": f"track span {span / 1e6:.2f} MHz"})
            continue
        # extension over the noisy start / end: excess >= EXT_DB within EXT_HZ of where the track starts (ends),
        # whatever is elsewhere in the band
        w0 = np.abs(fr - tr[0]) <= EXT_HZ
        w1 = np.abs(fr - tr[-1]) <= EXT_HZ
        a0, miss = a, 0
        while a0 > 0 and miss <= EXT_MISS and a - a0 < ext_max:
            a0 -= 1
            miss = 0 if Es[a0, w0].max() >= EXT_DB else miss + 1
        a0 += miss
        b0, miss = b, 0
        while b0 < n - 1 and miss <= EXT_MISS and b0 - b < ext_max:
            b0 += 1
            miss = 0 if Es[b0, w1].max() >= EXT_DB else miss + 1
        b0 -= miss
        pieces.append({"a": a0, "b": b0, "ta": a, "tb": b, "track": tr, "lv": Es[frames, bins], "lo": ff.min(),
                       "hi": ff.max()})
    pieces.sort(key=lambda p: (p["a"], p["lo"]))
    merged = []
    for p in pieces:
        q = merged[-1] if merged else None
        if q is not None and (p["a"] - q["b"]) * dt <= MERGE_GAP_S and p["lo"] - EXT_HZ <= q["hi"] \
                and p["hi"] + EXT_HZ >= q["lo"]:
            merged[-1] = {"a": q["a"], "b": max(q["b"], p["b"]), "ta": q["ta"], "tb": max(q["tb"], p["tb"]),
                          "track": np.concatenate([q["track"], p["track"]]),
                          "lv": np.concatenate([q["lv"], p["lv"]]), "lo": min(q["lo"], p["lo"]),
                          "hi": max(q["hi"], p["hi"])}
        else:
            merged.append(p)
    for p in merged:
        a0, b0, tr = p["a"], p["b"], p["track"]
        t0, t1 = a0 * dt, (b0 + 4) * dt                         # smoothed frame i spans frames i..i+3
        cut0, cut1 = a0 <= EXT_MISS + 1, b0 >= n - 2 - EXT_MISS     # the extension stops <= EXT_MISS short
        on_s = t1 - t0
        if not (cut0 or cut1) and not (ON_MIN_S <= on_s <= ON_MAX_S):
            rejected.append({"t_s": round(t0, 5), "why": f"on-time {on_s * 1e3:.2f} ms"})
            continue
        if (cut0 or cut1) and not (EDGE_MIN_S <= on_s <= ON_MAX_S):
            continue
        shape, pos = _shape(tr)
        span = float(tr.max() - tr.min())
        bursts.append({"a": a0, "b": b0, "t0": t0, "t1": t1, "cut_start": cut0, "cut_end": cut1,
                       "c0": p["ta"] * dt, "c1": p["tb"] * dt,
                       "f_lo": float(tr.min()), "f_hi": float(tr.max()), "span": span,
                       "level_db": float(np.median(p["lv"])), "shape": shape, "peak_pos": pos, "track": tr})
    # two tracks overlapping in time are one emitter per block: keep the stronger
    bursts.sort(key=lambda u: u["t0"])
    kept = []
    for u in bursts:
        if kept and u["t0"] < kept[-1]["t1"]:
            if u["level_db"] > kept[-1]["level_db"]:
                kept[-1] = u
            continue
        kept.append(u)
    return kept, {"n_tracks": len(tracks), "rejected": rejected}


def _spacings(bursts):
    """Burst-to-burst spacing from where the carrier starts (or ends, when a burst start is cut by the block edge):
    the noisy edges around it cannot be told from a strong neighbour's spill."""
    out = []
    for p, q in zip(bursts, bursts[1:]):
        if not p["cut_start"] and not q["cut_start"]:
            out.append(q["c0"] - p["c0"])
        elif not p["cut_end"] and not q["cut_end"]:
            out.append(q["c1"] - p["c1"])
    return out


def mains_of(sp):
    """The mains frequencies whose period (or a multiple of it) is within MAINS_TOL_S of the spacing."""
    out = []
    for hz, T in MAINS:
        k = max(1, int(round(sp / T)))
        if abs(sp - k * T) <= MAINS_TOL_S:
            out.append(hz)
    return out


def detect(x=None, fs=None, fc=None, spec=None) -> list[Emission]:
    """spec = (P, f, dt): the pipeline's coarse STFT; else it is computed from x."""
    if spec is None:
        spec = stft_power(x, fs, fc)
    P, f, dt = spec
    bursts, _ = measure(P, f, dt, fs, fc)
    if not bursts:
        return []
    sp = _spacings(bursts)
    # every spacing must fit a mains period; the mains frequency is named only when one fits all of them
    cand = [hz for hz, _ in MAINS if sp and all(hz in mains_of(s) for s in sp)]
    periodic = bool(sp) and all(mains_of(s) for s in sp)
    mains = cand[0] if len(cand) == 1 else None
    conf = CONF_PERIODIC if periodic else CONF_SINGLE
    out = []
    for k, bu in enumerate(bursts):
        tr = bu["track"]
        idx = np.linspace(0, len(tr) - 1, min(9, len(tr))).round().astype(int)
        feats = {
            "modulation": "unmodulated (magnetron)",
            "on_ms": round(bu["t1"] * 1e3 - bu["t0"] * 1e3, 2),
            "cut_by_block_edge": bu["cut_start"] or bu["cut_end"],
            "track_low_mhz": round(bu["f_lo"] / 1e6, 2), "track_high_mhz": round(bu["f_hi"] / 1e6, 2),
            "track_span_mhz": round(bu["span"] / 1e6, 2), "shape": bu["shape"],
            "peak_position": round(bu["peak_pos"], 2), "ridge_db": round(bu["level_db"], 1),
            "track_mhz": [round(float(tr[i]) / 1e6, 2) for i in idx],
            "spacings_ms": [round(s * 1e3, 2) for s in sp], "mains_gated": periodic, "mains_hz": mains,
            "mains_hz_candidates": cand,
        }
        lo, hi = bu["f_lo"] - 1e6, bu["f_hi"] + 1e6
        out.append(Emission("microwave_oven", "microwave_oven", bu["t0"] * 1e6, bu["t1"] * 1e6, lo / 1e6, hi / 1e6,
                            (lo + hi) / 2e6, round(bu["level_db"], 1), conf, None, feats))
    return out
