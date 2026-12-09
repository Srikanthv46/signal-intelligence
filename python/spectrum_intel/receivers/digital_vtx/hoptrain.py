"""Hopping links of any modulation from their energy bursts alone (research, 2026-11-27).

The blind CP-OFDM hop search (blind.blind_hops) only sees OFDM hops. The control links of most non-DJI drones that
fly in India (Skydroid T12 / T10 / H12 / H16 / H30, SIYI MK15E / MK32E, FT24, Autel's 1.2 MHz uplink:
research/drone_transmitters/20_non_dji_links.md) hop with bursts of an unpublished modulation. They are seen here
from the energy detector's time-frequency boxes:

1. bursts HOP_BW_MHZ wide and HOP_ON_MS long, not continuous, not cut by the capture edges;
2. grouped by width (+-WIDTH_TOL) and on-time (+-ON_TOL) around the widest-populated seed;
3. a train needs >= MIN_BURSTS bursts on >= 2 channels (centres more than half a width apart): a hopping
   transmitter, not one bursty carrier;
4. the hop period: the smallest observed start-to-start interval that explains >= LATTICE_FIT of the intervals as
   whole multiples (missed hops are allowed), least-squares refined;
5. catalog.hop_model(width, on-time, period) names the published models whose timing it matches.

Trains with a hop lattice and a catalog match are reported "-like" (research). An unmatched train (PLAN I3, research:
research/drone_transmitters/22_india_defence_drones.md; encrypted military / proprietary hopping links) is reported as
an unknown frequency-hopping link only when unknown_train_ok(): >= UNKNOWN_MIN_HOPS hops on >= UNKNOWN_MIN_CHANNELS
channels with lattice fit >= UNKNOWN_MIN_FIT, and not a Bluetooth BR/EDR slot lattice (<= BT_MAX_BW_MHZ wide, period a
whole number 1-6 of 625 us within BT_TOL); the plugin drops it where another receiver explains it. numpy only; the input is a list of (t0 s, t1 s, f0 Hz, f1 Hz, snr dB) boxes.

The energy detector's coarse spectrogram widens every box by about one window in time and a few bins in frequency
(+0.25 ms, +0.5 MHz on 1-6 MHz hops), more than the catalog tolerances; refine() re-measures each candidate's edges
from the IQ (half-power band edges of the burst's spectrum, half-power on-time of its band-limited envelope) and
splits a box that merged several bursts. Limitation: bursts touching in both time and frequency (adjacent channels,
overlapping on-times) are measured as one burst."""
from __future__ import annotations

import numpy as np
from scipy import fft as sfft

HOP_BW_MHZ = (0.8, 12.0)
HOP_ON_MS = (0.1, 4.0)
WIDTH_TOL = 0.15
ON_TOL = 0.2
MIN_BURSTS = 4
LATTICE_FIT = 0.7
LATTICE_TOL_S = 30e-6           # start jitter of an energy edge (coarse spectrogram 16.7 us)
EDGE_S = 50e-6                  # a burst this close to the capture start / end may be cut
REFINE_PAD_S = 0.2e-3           # IQ margin around a box: noise reference for the edges
REFINE_NFFT = 1024              # PSD resolution of the band-edge measurement (60 kHz at 61.44 MSps)
REFINE_SMOOTH_S = 10e-6         # envelope smoothing of the on-time measurement (at least 20 / bandwidth)
REFINE_SNR = 4.0                # a component / burst is > 6 dB above the floor of its box
REFINE_MIN_S = 50e-6            # shorter envelope runs are not bursts
GATE_BW_MHZ = (0.6, 16.0)       # coarse boxes considered (the spectrogram widens them)
GATE_ON_MS = (0.08, 5.0)
GATE_TOL = 0.4                  # loose width / on-time grouping of coarse boxes
MAX_REFINE = 120                # the strongest boxes refined per block (latency bound)
UNKNOWN_MIN_HOPS = 6            # PLAN I3: an unmatched train reported as an unknown hopping link
UNKNOWN_MIN_CHANNELS = 3
UNKNOWN_MIN_FIT = 0.8
BT_SLOT_S = 625e-6              # Bluetooth BR/EDR slot: 1 / 3 / 5-slot packets, 1600 hops/s
BT_MAX_BW_MHZ = 1.6
BT_TOL = 0.02


def _runs(mask, close=0):
    """[(a, b)] runs of True in mask, gaps of <= close samples bridged."""
    idx = np.flatnonzero(mask)
    if not len(idx):
        return []
    brk = np.flatnonzero(np.diff(idx) > close + 1)
    return list(zip(np.r_[idx[0], idx[brk + 1]].tolist(), (np.r_[idx[brk], idx[-1]] + 1).tolist()))


def _psd(seg, fs, fc):
    m = len(seg) // REFINE_NFFT
    blk = seg[:m * REFINE_NFFT].reshape(m, REFINE_NFFT)
    psd = np.fft.fftshift(np.mean(np.abs(np.fft.fft(blk * np.hanning(REFINE_NFFT), axis=1)) ** 2, axis=0))
    psd = np.convolve(psd, np.ones(3) / 3, "same")
    return psd, fc + (np.arange(REFINE_NFFT) - REFINE_NFFT // 2) * (fs / REFINE_NFFT)


def _edges(psd, freqs, lo, hi, floor):
    """Half-power band edges of the strongest component between lo and hi Hz, or None."""
    df = freqs[1] - freqs[0]
    sel = np.flatnonzero((freqs >= lo) & (freqs <= hi))
    if len(sel) < 3:
        return None
    k = sel[np.argmax(psd[sel])]
    above = psd > REFINE_SNR * floor
    if not above[k]:
        return None
    a, b = k, k + 1
    while a > sel[0] and above[a - 1]:
        a -= 1
    while b <= sel[-1] and above[b]:
        b += 1
    level = float(np.median(psd[a:b]))
    half = psd[a:b] > floor + 0.5 * (level - floor)
    r = max(_runs(half), key=lambda q: q[1] - q[0])
    return freqs[a + r[0]] - df / 2, freqs[a + r[1] - 1] + df / 2


def refine(iq, fs, fc, box):
    """Re-measure one energy box from the IQ. A box can hold several bursts the coarse spectrogram merged (touching
    in time or frequency): returns every burst found in it, [(t0, t1, f0, f1, snr_db)]."""
    t0, t1, f0, f1, _ = box
    n = len(iq)
    a = max(0, int((t0 - REFINE_PAD_S) * fs))
    b = min(n, a + sfft.next_fast_len(int((t1 + REFINE_PAD_S) * fs) - a))   # a fast FFT length
    seg = iq[a:b].astype(np.complex64)
    i0, i1 = int(t0 * fs) - a, int(t1 * fs) - a
    if i1 - i0 < REFINE_NFFT:
        return []
    psd, freqs = _psd(seg[i0:i1], fs, fc)
    floor = float(np.percentile(psd, 30))
    # frequency components of the box: runs above the floor, each component cut down to half power
    pad_f = 0.25 * (f1 - f0)
    comps = [(freqs[r[0]], freqs[r[1] - 1]) for r in _runs(psd > REFINE_SNR * floor, 1)
             if r[1] - r[0] >= 3 and freqs[r[1] - 1] >= f0 - pad_f and freqs[r[0]] <= f1 + pad_f]
    X = sfft.fft(seg.astype(np.complex128))    # float64: the floor sits ~40 dB under a burst, below float32 rounding
    fx = fc + sfft.fftfreq(len(seg), 1 / fs)
    out = []
    for lo, hi in comps:
        e = _edges(psd, freqs, lo, hi, floor)
        if e is None:
            continue
        Y = np.where((fx >= e[0]) & (fx <= e[1]), X, 0)
        p = np.abs(sfft.ifft(Y)) ** 2
        w = max(1, int(max(REFINE_SMOOTH_S, 20.0 / (e[1] - e[0])) * fs))
        c = np.cumsum(np.r_[0.0, p])                          # moving average (O(n), any window)
        p = (c[np.minimum(np.arange(len(p)) + (w + 1) // 2, len(p))] - c[np.maximum(np.arange(len(p)) - w // 2, 0)]) / w
        pfloor = max(float(np.percentile(p, 10)), 1e-30)
        for ra, rb in _runs(p > REFINE_SNR * pfloor, w):
            if rb - ra < REFINE_MIN_S * fs:
                continue
            level = float(np.median(p[ra:rb]))
            r = max(_runs(p[ra:rb] > pfloor + 0.5 * (level - pfloor), w), key=lambda q: q[1] - q[0])
            ta, tb = ra + r[0], ra + r[1]
            if tb - ta >= REFINE_NFFT:                       # width over this burst only
                sp, _ = _psd(seg[ta:tb], fs, fc)
                ee = _edges(sp, freqs, e[0] - pad_f, e[1] + pad_f, float(np.percentile(sp, 30)))
                if ee is not None:
                    e = ee
            out.append(((a + ta) / fs, (a + tb) / fs, float(e[0]), float(e[1]),
                        float(10 * np.log10(level / pfloor))))
    return out


def gate(boxes):
    """Cheap trigger before refine(): coarse boxes in the widened hop range that have >= MIN_BURSTS - 1 peers of
    similar width and on-time (+-GATE_TOL) on another channel, the strongest MAX_REFINE of them."""
    c = [b for b in boxes if GATE_BW_MHZ[0] <= (b[3] - b[2]) / 1e6 <= GATE_BW_MHZ[1]
         and GATE_ON_MS[0] <= (b[1] - b[0]) * 1e3 <= GATE_ON_MS[1]]
    keep = []
    for b in c:
        w, t = b[3] - b[2], b[1] - b[0]
        peers = [q for q in c if abs((q[3] - q[2]) - w) <= GATE_TOL * w and abs((q[1] - q[0]) - t) <= GATE_TOL * t]
        if len(peers) >= MIN_BURSTS and any(abs((q[2] + q[3]) - (b[2] + b[3])) / 2 > 0.5 * w for q in peers):
            keep.append(b)
    return sorted(keep, key=lambda b: -b[4])[:MAX_REFINE]


def refine_all(iq, fs, fc, boxes):
    """refine() every box; a burst found from two overlapping boxes (> half of the shorter one in time and in
    frequency) is kept once, the higher-SNR measurement."""
    out = []
    for r in sorted((r for b in boxes for r in refine(iq, fs, fc, b)), key=lambda r: -r[4]):
        if not any(min(r[1], q[1]) - max(r[0], q[0]) > 0.5 * min(r[1] - r[0], q[1] - q[0])
                   and min(r[3], q[3]) - max(r[2], q[2]) > 0.5 * min(r[3] - r[2], q[3] - q[2]) for q in out):
            out.append(r)
    return sorted(out)


def _period(starts):
    """Hop period from sorted start times: (period_s, fit) or (None, fit)."""
    d = np.diff(starts)
    d = d[d > 0]
    if len(d) < 3:
        return None, 0.0
    best = (None, 0.0)
    for c in np.unique(np.round(d, 6)):
        n = np.round(d / c)
        ok = (n >= 1) & (np.abs(d - n * c) <= np.maximum(LATTICE_TOL_S, 0.01 * c))
        fit = float(ok.mean())
        if fit >= LATTICE_FIT:
            T = float(np.sum(d[ok] * n[ok]) / np.sum(n[ok] ** 2))
            return T, fit
        if fit > best[1]:
            best = (None, fit)
    return best


def hop_trains(boxes, duration_s):
    """boxes: [(t0, t1, f0, f1, snr_db)]. Returns a list of trains:
    dict(bursts=[box...], bw_mhz, on_us, period_ms, lattice_fit, n_channels, channels_mhz)."""
    cand = [b for b in boxes if HOP_BW_MHZ[0] <= (b[3] - b[2]) / 1e6 <= HOP_BW_MHZ[1]
            and HOP_ON_MS[0] <= (b[1] - b[0]) * 1e3 <= HOP_ON_MS[1]
            and b[0] > EDGE_S and b[1] < duration_s - EDGE_S]
    used = set()
    out = []
    # seeds in order of how many bursts share their width and on-time (the most populated first)
    def peers(s):
        w, t = s[3] - s[2], s[1] - s[0]
        return [i for i, b in enumerate(cand) if i not in used and abs((b[3] - b[2]) - w) <= WIDTH_TOL * w
                and abs((b[1] - b[0]) - t) <= ON_TOL * t]
    order = sorted(range(len(cand)), key=lambda i: (-len(peers(cand[i])), cand[i][0]))
    for i in order:
        if i in used:
            continue
        grp = peers(cand[i])
        if len(grp) < MIN_BURSTS:
            continue
        bs = sorted((cand[j] for j in grp), key=lambda b: b[0])
        w = float(np.median([(b[3] - b[2]) for b in bs]))
        cen = sorted((b[2] + b[3]) / 2 for b in bs)
        chans = []
        for c in cen:
            if not chans or c - chans[-1][-1] > 0.5 * w:
                chans.append([c])
            else:
                chans[-1].append(c)
        if len(chans) < 2:
            continue
        T, fit = _period(np.array([b[0] for b in bs]))
        used.update(grp)
        out.append(dict(bursts=bs, bw_mhz=round(w / 1e6, 2),
                        on_us=round(float(np.median([(b[1] - b[0]) for b in bs])) * 1e6, 1),
                        period_ms=None if T is None else round(T * 1e3, 3), lattice_fit=round(fit, 2),
                        n_channels=len(chans), channels_mhz=[round(float(np.mean(c)) / 1e6, 2) for c in chans]))
    return out


def unknown_train_ok(tr):
    """An unmatched hop train strong enough to report as an unknown frequency-hopping link (PLAN I3)."""
    if tr["period_ms"] is None or len(tr["bursts"]) < UNKNOWN_MIN_HOPS or tr["n_channels"] < UNKNOWN_MIN_CHANNELS \
            or tr["lattice_fit"] < UNKNOWN_MIN_FIT:
        return False
    if tr["bw_mhz"] <= BT_MAX_BW_MHZ:               # Bluetooth BR/EDR hops on the 625 us slot lattice
        k = tr["period_ms"] * 1e-3 / BT_SLOT_S
        if 0.5 <= k <= 6.5 and abs(k - round(k)) <= BT_TOL * round(k):
            return False
    return True
