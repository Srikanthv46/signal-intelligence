"""Single-carrier PSK / DSSS data links from an energy box (research, PLAN I1;
research/drone_transmitters/22_india_defence_drones.md: HAL UDLU 1000A / CDLS-class DSSS links, IAI spread-spectrum
backup links, DRDO command links).

    analyse(ch, f0, f1, bursts) -> dict      measurements + "class": "psk_dsss" | None, "why" when None

A box's band is sliced from the capture FFT (core.dsp.Channelizer) at ~RATE_OVER_BW x its width, restricted to its
bursts (at most MAX_N samples), and tested for what a linearly modulated single-carrier signal is and FSK / MSK /
OFDM / noise / pulses are not:

1. envelope: k = E|x|^4 / E^2|x|^2 <= MAX_ENV_K (PSK + noise < 2; on-off keyed pulses / ADS-B >= 2);
2. chip / symbol rate: the delay product y = x(t) x*(t - tau), tau ~ half a chip (round(fs / (2 bw)) samples),
   carries a periodic part at the chip rate Rc whatever the carrier offset; |FFT(y)|^2 is searched over
   [RC_LO, RC_HI] x bw for lines >= LINE_DB over the local median at both +f and -f (|z+ - z-| <= ASYM_DB; a chirp or a
   carrier offset gives a one-sided tone); the lowest line within 6 dB of the strongest is Rc (harmonics at 2 Rc),
   refined by parabolic interpolation;
3. width: bw / Rc in BW_OVER_RATE (rectangular chips ~2, RRC 1 + alpha, measured edges a bit less);
4. modulation: one dominant line in |FFT(x^2)|^2 (BPSK) or else |FFT(x^4)|^2 (QPSK / square QAM), >= CARRIER_DB over
   the median and >= DOMINANCE_DB over the next line beyond Rc / 8 that is not a chip-rate sideline (+-Rc, +-2 Rc);
   a line with an equal (FSK_PAIR_DB) partner on one side only, 0.5-2 rates away, is GFSK / MSK (two tones at +-n x
   the deviation); a two-tone x^2 line pair (each >= LOCAL_LINE_DB over its neighbourhood) rejects the box as FSK /
   MSK before x^4 is tried; OFDM / noise give no line.
   The line's frequency / n is the carrier offset.

Single-carrier PSK and DSSS cannot be told apart without the spreading code (an encrypted long code shows no
period), so both are named. A link below the noise floor (DSSS processing gain) is not seen: the energy detector must
see the box. Depends on numpy and spectrum_intel.core only.
"""
from __future__ import annotations

import numpy as np

RATE_OVER_BW = 3.0             # the chip-rate line (<= RC_HI x bw) stays below fs / 2
MAX_N = 2 ** 16
MIN_N = 4096
MAX_ENV_K = 1.9
RC_LO, RC_HI = 0.3, 1.3
LINE_DB = 12.0
ASYM_DB = 6.0
LINE_WIN = 0.05                 # local median window: +-5 % of the frequency
BW_OVER_RATE = (0.7, 2.4)
CARRIER_DB = 15.0
DOMINANCE_DB = 6.0
FSK_PAIR_DB = 3.0               # a one-sided partner line within 3 dB of the strongest: FSK / MSK
FSK_OFFSETS = (0.5, 1.0, 1.5, 2.0)   # partner offsets searched, x Rc
LOCAL_LINE_DB = 20.0            # the strongest x^n bin over its local median (+-Rc / 2): a line, not a spectrum peak


def _db(x):
    return float(10 * np.log10(x + 1e-30))


def _masked(y, fs, bursts):
    """y restricted to the bursts (s), in time order, at most MAX_N samples."""
    if not bursts:
        return y[:MAX_N]
    parts, n = [], 0
    for t0, t1 in sorted(bursts):
        a, b = max(0, int(t0 * fs)), min(len(y), int(t1 * fs))
        if b - a < 16:
            continue
        seg = y[a:b][:MAX_N - n]
        parts.append(seg)
        n += len(seg)
        if n >= MAX_N:
            break
    return np.concatenate(parts) if parts else y[:0]


def _line_db(P, k, half):
    """Power at bin k (max of k-1..k+1) over the median of |k +- half| excluding +-3 bins."""
    n = len(P)
    pk = max(P[(k + d) % n] for d in (-1, 0, 1))
    idx = np.r_[np.arange(k - half, k - 3), np.arange(k + 4, k + half + 1)] % n
    return _db(pk / float(np.median(P[idx]))), int(max(((k + d) % n for d in (-1, 0, 1)), key=lambda i: P[i]))


def _interp(P, k):
    n = len(P)
    a, b, c = P[(k - 1) % n], P[k], P[(k + 1) % n]
    den = a - 2 * b + c
    return 0.5 * (a - c) / den if den else 0.0


def chip_rate(x, fs, bw):
    """(Rc Hz, z+ dB, z- dB) of the strongest symmetric delay-product line, or (None, best z, 0)."""
    d = max(1, int(round(fs / (2 * bw))))
    y = x[d:] * np.conj(x[:-d])
    y = y - y.mean()
    P = np.abs(np.fft.fft(y)) ** 2
    n = len(P)
    df = fs / n
    k0, k1 = int(RC_LO * bw / df), min(int(RC_HI * bw / df), n // 2 - 8)
    if k1 <= k0 + 8:
        return None, 0.0, 0.0
    # candidates: the 64 strongest bins of the + side, each tested as a line at +f and -f
    seg = P[k0:k1]
    w = max(8, int(LINE_WIN * k0))
    cand = []
    for k in np.argsort(seg)[::-1][:64] + k0:
        zp, kp = _line_db(P, int(k), max(w, 16))
        if zp < LINE_DB:
            continue
        zm, km = _line_db(P, n - int(k), max(w, 16))
        if zm < LINE_DB or abs(zp - zm) > ASYM_DB:
            continue
        cand.append((kp, km, zp, zm))
    if not cand:
        best = max((_line_db(P, int(k), max(w, 16))[0] for k in np.argsort(seg)[::-1][:8] + k0), default=0.0)
        return None, round(best, 1), 0.0
    zmax = max(min(c[2], c[3]) for c in cand)
    kp, km, zp, zm = min((c for c in cand if min(c[2], c[3]) >= zmax - 6.0), key=lambda c: c[0])
    f = 0.5 * ((kp + _interp(P, kp)) + (n - km - _interp(P, km))) * df
    return float(f), round(zp, 1), round(zm, 1)


def carrier_line(x, fs, rc, power):
    """(dominant, z dB, dominance dB, carrier offset Hz, two-tone FSK) of the x^power spectrum. The chip-rate
    sidelines of PSK (a symmetric pair at +-Rc, +-2 Rc around the carrier line) are not competitors; a line with one equal partner
    0.5-2 Rc away (and nothing on the other side) is a two-tone FSK / MSK spectrum: not dominant."""
    P = np.abs(np.fft.fft(x ** power)) ** 2
    n = len(P)
    df = fs / n
    k = int(np.argmax(P))
    z = _db(P[k] / float(np.median(P)))
    guard = max(4, int(rc / 8 / df))

    def near(c):
        idx = np.arange(c - guard, c + guard + 1) % n
        return float(P[idx].max())
    fsk = False
    local = _line_db(P, k, 4 * guard)[0]              # a real line, not the top of a smooth spectrum
    for m in (FSK_OFFSETS if local >= LOCAL_LINE_DB else ()):   # x^n of FSK: tones at +-n x deviation
        side = [_db(near(k + s * int(round(m * rc / df))) / P[k]) for s in (-1, 1)]
        fsk = fsk or (max(side) >= -FSK_PAIR_DB and min(side) < -FSK_PAIR_DB - ASYM_DB)
    if fsk:
        dom = 0.0                                       # FSK / MSK: two equal lines, one-sided
    else:
        Q = P.copy()
        for m in range(-2, 3):
            c = k + m * int(round(rc / df))
            Q[np.arange(c - guard, c + guard + 1) % n] = 0
        dom = _db(P[k] / max(float(Q.max()), 1e-30))
    f = (k + _interp(P, k)) * df
    if f > fs / 2:
        f -= fs
    return z >= CARRIER_DB and dom >= DOMINANCE_DB, round(z, 1), round(dom, 1), f / power, fsk


def analyse(ch, f0, f1, bursts=None):
    bw = float(f1 - f0)
    fcen = 0.5 * (f0 + f1)
    out_fs = min(ch.fs, RATE_OVER_BW * bw)
    y, fs = ch.slice(fcen, 0.6 * bw, out_fs)
    x = _masked(np.asarray(y), fs, bursts).astype(np.complex128)       # float64 from here (C++ parity)
    r = dict(bw_mhz=round(bw / 1e6, 3), n_samples=int(len(x)), duration_ms=round(len(x) / fs * 1e3, 2))
    if len(x) < MIN_N:
        return dict(r, **{"class": None, "why": "too few samples in the bursts"})
    x = x - x.mean()
    p2 = float(np.mean(np.abs(x) ** 2))
    k = float(np.mean(np.abs(x) ** 4)) / p2 ** 2
    r["envelope_k"] = round(k, 3)
    if k > MAX_ENV_K:
        return dict(r, **{"class": None, "why": f"envelope k {k:.2f} > {MAX_ENV_K} (pulsed / on-off keyed, or noise)"})
    rc, zp, zm = chip_rate(x, fs, bw)
    r.update(rate_line_db=zp, rate_line_neg_db=zm)
    if rc is None:
        return dict(r, **{"class": None, "why": f"no symmetric chip-rate line (best {zp} dB < {LINE_DB} dB)"})
    r["chip_rate_mcps"] = round(rc / 1e6, 4)
    ratio = bw / rc
    r["bw_over_rate"] = round(ratio, 2)
    if not BW_OVER_RATE[0] <= ratio <= BW_OVER_RATE[1]:
        return dict(r, **{"class": None, "why": f"width / rate {ratio:.2f} outside {BW_OVER_RATE}"})
    x = x / np.sqrt(p2)
    for power, mod in ((2, "BPSK"), (4, "QPSK / QAM")):
        dom, z, d, cfo, fsk = carrier_line(x, fs, rc, power)
        r[f"x{power}_line_db"], r[f"x{power}_dominance_db"] = z, d
        if fsk and power == 2:
            return dict(r, **{"class": None, "why": "two-tone x^2 spectrum (GFSK / MSK)"})
        if dom:
            r.update(modulation=mod, carrier_mhz=round((fcen + cfo) / 1e6, 4))
            return dict(r, **{"class": "psk_dsss"})
    return dict(r, **{"class": None, "why": "no single carrier line in x^2 / x^4 (FSK / MSK / OFDM / noise)"})
