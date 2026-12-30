"""Bench decoder: SX1280 FLRC 1.3 Mb/s FHSS link (2026-12-15 capture, see FINDINGS.md).

Usage: python decode_flrc.py <capture.sigmf-data>   (ci16_le or cf32_le; reads the .sigmf-meta beside it)

Finds 1-3 MHz bursts, FM-demodulates them at 1.3 Mb/s, looks for the two sync words, cuts the
fixed-length payload (129 B downlink, 34 B uplink) and checks the SX1280 FLRC CRC-32
(poly 0xF4ACFB13, MSB first, over the payload after the sync word) against the four seeds seen.
"""
import json
import sys

import numpy as np
from scipy import ndimage, signal

RATE = 1.3e6
SYNCS = {0x3EE2A488: ("long", 129), 0x3EE22488: ("short", 34)}
SEEDS = {0x64436FFF: "A", 0x2350B427: "B", 0xB2635D43: "C", 0x16DC6DE8: "D"}


def load(path):
    meta = json.load(open(path.replace(".sigmf-data", ".sigmf-meta")))
    g = meta["global"]
    fs, fc = g["core:sample_rate"], meta["captures"][0]["core:frequency"]
    if g["core:datatype"].startswith("ci16"):
        a = np.fromfile(path, "<i2").astype(np.float32)
    else:
        a = np.fromfile(path, "<f4")
    x = (a[0::2] + 1j * a[1::2]).astype(np.complex64)
    return x / (np.abs(x).max() + 1e-12), fs, fc


def crc32(bits, init):
    r = init
    for b in bits:
        fb = ((r >> 31) & 1) ^ int(b)
        r = (r << 1) & 0xFFFFFFFF
        if fb:
            r ^= 0xF4ACFB13
    return r


def bursts(x, fs, n=1024, hop=256):
    w = np.hanning(n).astype(np.float32)
    m = (len(x) - n) // hop
    idx = np.arange(n)[None, :] + hop * np.arange(m)[:, None]
    S = 10 * np.log10(np.abs(np.fft.fftshift(np.fft.fft(x[idx] * w, axis=1), axes=1)) ** 2 + 1e-12)
    D = S - np.median(S, axis=0)[None, :]
    mask = ndimage.binary_closing(ndimage.binary_opening(D > 10, np.ones((3, 3))), np.ones((5, 5)))
    lab, _ = ndimage.label(mask)
    fr = (np.arange(n) - n / 2) * fs / n
    out = []
    for sl in ndimage.find_objects(lab):
        t0, t1 = sl[0].start * hop, sl[0].stop * hop + n
        bw = fr[sl[1].stop - 1] - fr[sl[1].start]
        if 0.2e-3 * fs < t1 - t0 < 1.3e-3 * fs and 0.8e6 < bw < 3.5e6:
            out.append((t0, t1, 0.5 * (fr[sl[1].start] + fr[sl[1].stop - 1])))
    return out


def demod(x, fs, t0, t1, foff):
    a, b = max(0, t0 - int(50e-6 * fs)), min(len(x), t1 + int(50e-6 * fs))
    n = np.arange(a, b)
    y = signal.filtfilt(signal.firwin(191, 0.9e6, fs=fs), 1, x[a:b] * np.exp(-2j * np.pi * foff / fs * n))
    d = np.angle(y[1:] * np.conj(y[:-1])) * fs / 2 / np.pi
    p = np.abs(y) ** 2
    on = np.flatnonzero(p > 0.25 * np.percentile(p, 90))
    s0, s1 = on[0], on[-1]
    core = d[s0 + 200:s1 - 200]
    mid = 0.5 * (np.percentile(core, 75) + np.percentile(core, 25))
    cfo = 0.5 * (core[core > mid].mean() + core[core <= mid].mean())
    d -= cfo
    sps = fs / RATE
    best = None
    for ph in np.linspace(0, sps, 48, endpoint=False):
        k = (s0 + ph + sps * np.arange(int((s1 - s0 - ph) / sps))).astype(int)
        m = np.mean(np.abs(d[k]))
        if best is None or m > best[0]:
            best = (m, k)
    return (d[best[1]] > 0).astype(np.uint8), (a + s0) / fs, foff + cfo


def main(path):
    x, fs, fc = load(path)
    for t0, t1, foff in bursts(x, fs):
        bits, ts, f = demod(x, fs, t0, t1, foff)
        word = np.array([int(c) for c in "".join(f"{s:032b}" for s in SYNCS)], np.uint8).reshape(-1, 32)
        hit = None
        # the two sync words differ in one bit: take the closest one, allow 1 bit error
        for i in range(0, max(0, len(bits) - 32)):
            dist = [np.count_nonzero(bits[i:i + 32] != w) for w in word]
            j = int(np.argmin(dist))
            if dist[j] <= 1:
                hit = (i, list(SYNCS)[j])
                break
        if not hit:
            continue
        i, s = hit
        kind, nbytes = SYNCS[s]
        pl = bits[i + 32:i + 32 + 8 * nbytes]
        cr = bits[i + 32 + 8 * nbytes:i + 64 + 8 * nbytes]
        if len(cr) < 32:
            continue
        crc = int("".join(map(str, cr)), 2)
        seed = next((v for k, v in SEEDS.items() if crc32(pl, k) == crc), None)
        print(f"{(ts + i / RATE) * 1e3:8.3f} ms  {(fc + f) / 1e6:9.3f} MHz  {kind:5s} sync {s:08X}  "
              f"crc {'OK seed ' + seed if seed else 'FAIL'}  {np.packbits(pl).tobytes()[:16].hex(' ')}")


if __name__ == "__main__":
    main(sys.argv[1])
