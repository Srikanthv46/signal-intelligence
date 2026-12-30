"""Ground truth for the 300 kb/s FSK ExpressLRS modes (LR1121 'K' modes), independent of the library's detector
(bench 2026-12-23).

    python fsk_gt.py --out fsk.jsonl <sigmf-data> [...]

Per in-band ELRS channel (2400.4 + k MHz): mix to DC, FIR low-pass +-400 kHz, decimate to 7.68 MSps (25.6 samples per
bit), FM discriminator. A packet = a run of 0x55 preamble (>= 12 alternating bits) on a 300 kb/s grid; the bits that
follow are sliced at the timing that maximises the eye. Output per packet: channel, start, carrier offset (mean of the
preamble discriminator), power, bits after the preamble (sync word + 13 bytes).
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.signal import firwin

sys.path.insert(0, os.path.dirname(__file__))
import gt  # noqa: E402

FS = 61.44e6
RATE = 300e3
DEC = 8
FSD = FS / DEC
SPS = FSD / RATE
H = firwin(127, 400e3, fs=FS).astype(np.float32)


def channel_disc(X, fc, k, n):
    """Channel k at FSD via the block FFT (bins within +-1.2 MHz, then the FIR-like taper) -> complex baseband."""
    NB = len(X)
    df = FS / NB
    c = int(round((gt.CH0 + k * gt.CHSP - fc) / df))
    M = NB // DEC
    idx = (c + np.arange(-M // 2, M // 2)) % NB
    f = (np.arange(-M // 2, M // 2)) * df
    w = np.clip((500e3 - np.abs(f)) / 200e3, 0, 1)            # flat +-300 kHz, zero beyond +-500 kHz
    Y = np.fft.ifftshift(X[idx] * w)
    return (np.fft.ifft(Y) * (M / NB)).astype(np.complex64)[: n // DEC]


def packets(y, thr_db=6.0, min_us=60.0):
    p = np.abs(y) ** 2
    k = int(4 * SPS)
    ps = np.convolve(p, np.ones(k) / k, "same")
    nf = np.median(ps)
    on = ps > nf * 10 ** (thr_db / 10)
    d = np.diff(np.r_[0, on.astype(np.int8), 0])
    s, e = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    out = []
    for a, b in zip(s, e):
        if (b - a) / FSD * 1e6 >= min_us:
            out.append((a, b, 10 * np.log10(ps[a:b].mean() / nf)))
    return out


def bits_of(y, a, b):
    z = y[max(a - 8, 1) - 1: b + 8]
    disc = np.angle(z[1:] * np.conj(z[:-1])) * FSD / (2 * np.pi)
    best = None
    for ph in np.arange(0, SPS, 0.8):
        idx = (ph + np.arange(int((len(disc) - ph - 1) / SPS)) * SPS).astype(int)
        # integrate over the middle of each bit
        v = np.array([disc[i + 4: i + int(SPS) - 4].mean() for i in idx])
        sc = np.mean(np.abs(v - np.median(v)))
        if best is None or sc > best[0]:
            best = (sc, ph, v)
    return best[2], disc


def find_pre(bits, min_alt=12):
    """Index just after the alternating preamble (first run of >= min_alt alternating bits)."""
    alt = np.r_[False, bits[1:] != bits[:-1]]
    run = 0
    for i in range(1, len(bits)):
        run = run + 1 if alt[i] else 0
        if run >= min_alt - 1 and (i + 1 >= len(bits) or bits[i + 1] == bits[i]):
            return i + 1, run + 1
    return None, 0


def analyse(x, fc, chans=None):
    n = len(x)
    X = np.fft.fft(np.r_[x, np.zeros(gt.NB - n, np.complex64)])
    out = []
    for k in range(gt.NCH) if chans is None else chans:
        f = gt.CH0 + k * gt.CHSP
        if abs(f - fc) > FS / 2 - 1.0e6:
            continue
        y = channel_disc(X, fc, k, n)
        for a, b, snr in packets(y):
            v, disc = bits_of(y, a, b)
            off = np.median(v)
            bits = (v - off > 0).astype(np.uint8)
            i, run = find_pre(bits)
            rec = dict(ch=k, t0_us=round(a / FSD * 1e6, 2), dur_us=round((b - a) / FSD * 1e6, 1), snr_db=round(float(snr), 1),
                       off_khz=round(float(off) / 1e3, 1), dev_khz=round(float(np.median(np.abs(v - off))) / 1e3, 1),
                       pre_bits=run, after=None if i is None else "".join(map(str, bits[i:i + 16 + 8 * 16])))
            out.append(rec)
    return sorted(out, key=lambda r: r["t0_us"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("paths", nargs="+")
    a = ap.parse_args()
    with open(a.out, "a") as fo:
        for p in a.paths:
            x, path, fc = gt.load(p)
            cap = os.path.basename(os.path.dirname(path))
            r = analyse(x, fc)
            for q in r:
                q["capture"] = cap
                fo.write(json.dumps(q) + "\n")
            fo.flush()
            print(cap, len(r), file=sys.stderr, flush=True)
