"""Ground truth for the ExpressLRS 2.4 GHz FSK modes (LR1121 'K' modes: FSK 1000 Hz, DVDA 500 / 250 Hz), independent of
the library (bench 2026-12-23).

    python fsk_gt2.py --out fsk.jsonl [--sync F023] <sigmf-data> [...]

Air format, measured on the 2026-12-23 BK250 / BK500 captures (firmware facts from ExpressLRS LR1121.cpp / FEC.cpp,
re-implemented in fsk_fec.py): 300 kb/s 2-FSK +-100 kHz, no shaping; preamble 1010...(16 bits); 16-bit sync word =
UID5, UID4 (MSB first); 14 bytes = the 8-byte OTA4 packet Hamming(7,4)-coded and bit-interleaved; LR11xx whitening
x^9 + x^5 + 1 over the 14 bytes (state 0x100, output bit 0 first, shift right; fsk_fec.whitening). No radio CRC.

Per in-band channel: the discriminator (7.68 MSps, +-500 kHz) is correlated with the 32-bit preamble + sync template
(NRZ, mean removed per window); peaks with normalised correlation > --rho are sliced (bit-integrated discriminator) and
decoded: soft Hamming, OTA4 CRC-14 seed with the sync word's UID -> nonce.
Without --sync the sync word is learned per capture: the most common 16 bits after a 0xAAAA preamble.
"""
import argparse
import json
import os
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gt  # noqa: E402
import fsk_fec as FF  # noqa: E402
from fsk_gt import channel_disc, FS, FSD, SPS  # noqa: E402
from spectrum_intel.receivers.rc_link import elrs as E  # noqa: E402

PRE = [1, 0] * 8


def template(sync):
    bits = PRE + [(sync >> (15 - i)) & 1 for i in range(16)]
    t = np.repeat(np.array(bits, float) * 2 - 1, int(round(SPS)))
    return t - t.mean(), bits


def disc_of(y):
    d = np.angle(y[1:] * np.conj(y[:-1])) * FSD / (2 * np.pi)
    return np.r_[d, 0.0].astype(np.float32)


def corr(d, t):
    """Normalised correlation of d with template t at every lag (FFT); mean removed per window."""
    n, L = len(d), len(t)
    nf = 1 << int(np.ceil(np.log2(n + L)))
    num = np.fft.irfft(np.fft.rfft(d, nf) * np.conj(np.fft.rfft(t, nf)), nf)[: n - L + 1]
    c1 = np.cumsum(np.r_[0, d.astype(np.float64)])
    c2 = np.cumsum(np.r_[0, d.astype(np.float64) ** 2])
    s1 = c1[L:] - c1[:-L]
    s2 = c2[L:] - c2[:-L]
    var = np.maximum(s2 - s1 * s1 / L, 1e-9)
    return num / (np.sqrt(var) * np.sqrt((t ** 2).sum()))


def soft_bits(d, start, n):
    """Bit-integrated discriminator (mean removed by the known preamble+sync mean) for n bits from start (sample)."""
    out = np.zeros(n)
    for i in range(n):
        a = int(round(start + i * SPS))
        seg = d[a + 3: a + int(SPS) - 3]
        out[i] = seg.mean() if len(seg) else 0.0
    return out


def decode_at(d, i0, sync):
    """Packet whose template starts at sample i0 -> dict."""
    v = soft_bits(d, i0, 32 + 112)
    ref = v[:32]
    bits = np.array(PRE + [(sync >> (15 - i)) & 1 for i in range(16)])
    mid = 0.5 * (ref[bits == 1].mean() + ref[bits == 0].mean())
    amp = 0.5 * (ref[bits == 1].mean() - ref[bits == 0].mean())
    llr = (v[32:] - mid) / max(amp, 1e-9)
    w = FF.whitening(112)
    llr = np.where(w == 1, -llr, llr)
    hard = (llr > 0).astype(np.uint8)
    air = bytes(np.packbits(hard.reshape(14, 8), axis=1).ravel())
    dh, corr_h = FF.decode(air)
    ds, margin = FF.decode_soft(llr)
    uid5, uid4 = sync >> 8, sync & 0xFF
    rec = dict(payload_hard=dh.hex(), fec_corrected=corr_h, payload=ds.hex(), soft_margin=round(margin, 2),
               off_khz=round(float(mid) / 1e3, 1), dev_khz=round(float(amp) / 1e3, 1))
    ci = E.crc_init(ds)
    if ci:
        want_hi = ((uid4 ^ 4) << 8) >> 8
        rec["crc_hi_ok"] = bool((ci[0] >> 8) == (want_hi & 0x3F))
        rec["nonce"] = (ci[0] & 0xFF) ^ uid5
        p = E.parse(ds)
        rec["type"] = ds[0] & 3
        if p and p.get("crc_ok"):
            rec["sync_pkt"] = p["sync"]
    return rec


def learn_sync(d):
    t, _ = template(0)
    tp = np.repeat(np.array(PRE, float) * 2 - 1, int(round(SPS)))
    tp -= tp.mean()
    c = corr(d, tp)
    words = Counter()
    for i in np.flatnonzero(c > 0.8)[::8]:
        v = soft_bits(d, i + 16 * SPS, 16)
        words[int("".join("1" if x > np.median(d[i:i + int(16 * SPS)]) else "0" for x in v), 2)] += 1
    return words


def analyse(x, fc, sync, rho=0.55):
    n = len(x)
    X = np.fft.fft(np.r_[x, np.zeros(gt.NB - n, np.complex64)])
    t, _ = template(sync)
    out = []
    for k in range(gt.NCH):
        f = gt.CH0 + k * gt.CHSP
        if abs(f - fc) > FS / 2 - 1.0e6:
            continue
        y = channel_disc(X, fc, k, n)
        d = disc_of(y)
        c = corr(d, t)
        p = np.abs(y) ** 2
        nf = np.median(p)
        cand = np.flatnonzero(c > rho)
        used = -10 ** 9
        for i in cand[np.argsort(-c[cand])]:
            if abs(i - used) < 0:
                pass
            if any(abs(i - q["_i"]) < 140 * SPS for q in out if q["ch"] == k):
                continue
            rec = dict(ch=k, _i=int(i), t0_us=round(i / FSD * 1e6, 2), rho=round(float(c[i]), 3))
            e = p[i: i + int(144 * SPS)]
            rec["snr_db"] = round(10 * np.log10(max(e.mean() / nf - 1, 1e-3)), 1)
            rec.update(decode_at(d, i, sync))
            out.append(rec)
    for q in out:
        q.pop("_i")
    return sorted(out, key=lambda r: r["t0_us"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--sync", default="F023")
    ap.add_argument("--rho", type=float, default=0.55)
    ap.add_argument("paths", nargs="+")
    a = ap.parse_args()
    sync = int(a.sync, 16)
    with open(a.out, "a") as fo:
        for p in a.paths:
            x, path, fc = gt.load(p)
            cap = os.path.basename(os.path.dirname(path))
            r = analyse(x, fc, sync, a.rho)
            for q in r:
                q["capture"] = cap
                fo.write(json.dumps(q, default=float) + "\n")
            fo.flush()
            print(cap, len(r), sum(1 for q in r if q.get("crc_hi_ok")), file=sys.stderr, flush=True)
