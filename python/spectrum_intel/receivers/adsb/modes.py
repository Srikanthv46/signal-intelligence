"""Mode S / ADS-B 1090 MHz: envelope, preamble correlation, PPM bits, CRC-24."""
from __future__ import annotations

import numpy as np

from .messages import fields  # noqa: F401  (re-export: fields used to live here)


FS = 8e6
SPU = 8                                   # samples per us
F_ADSB = 1090e6


def _crc24(bits):
    g = 0xFFF409
    reg = 0
    for b in bits:
        top = (reg >> 23) & 1
        reg = ((reg << 1) & 0xFFFFFF) | int(b)
        if top:
            reg ^= g
    for _ in range(24):
        top = (reg >> 23) & 1
        reg = (reg << 1) & 0xFFFFFF
        if top:
            reg ^= g
    return reg


def _residual(bits):
    """Mode S parity: CRC of the data bits xor the transmitted parity field."""
    n = len(bits)
    data, par = bits[:n - 24], bits[n - 24:]
    p = 0
    for b in par:
        p = (p << 1) | int(b)
    return _crc24(data) ^ p


def demod(env, thr):
    pre = np.zeros(8 * SPU)
    for t in (0, 1, 3.5, 4.5):
        pre[int(t * SPU):int(t * SPU) + SPU // 2] = 1
    pre = pre - pre.mean()
    c = np.correlate(env, pre, "valid")
    cand = np.where((c > thr) & (c == np.maximum.reduce([np.roll(c, k) for k in range(-3, 4)])))[0]
    out, busy = [], -1
    noise = float(np.median(env)) or 1e-12
    for s in cand:
        if s < busy:
            continue
        d0 = s + 8 * SPU
        if d0 + 112 * SPU > len(env):
            break
        a = env[d0:d0 + 112 * SPU].reshape(112, SPU)
        bits = (a[:, :SPU // 2].sum(1) > a[:, SPU // 2:].sum(1)).astype(np.uint8)
        df = int("".join(map(str, bits[:5])), 2)
        n = 112 if df >= 16 else 56
        bits = bits[:n]
        res = _residual(bits)
        # DF17/18: CRC exact. DF11: parity = interrogator id (< 128). DF0/4/5/16/20/21:
        # parity = aircraft address -> only kept if that address is confirmed elsewhere
        if df in (17, 18):
            ok = res == 0
        elif df == 11:
            ok = res < 128
        else:
            ok = df in (0, 4, 5, 16, 20, 21)
        if not ok:
            continue
        hexmsg = "%0*X" % (n // 4, int("".join(map(str, bits)), 2))
        on = np.maximum(a[:n, :SPU // 2].mean(1), a[:n, SPU // 2:].mean(1)).mean()    # pulse amplitude
        out.append({"t_s": s / FS, "df": df, "bits": n, "hex": hexmsg, "parity_residual": f"{res:06X}",
                    "snr_db": round(float(20 * np.log10(on / noise)), 1),
                    "aa": "%06X" % int("".join(map(str, bits[8:32])), 2) if df in (11, 17, 18) else None})
        busy = d0 + n * SPU
    # address/parity frames are accepted only for addresses confirmed by DF11/17/18 (dump1090 rule)
    known = {m["aa"] for m in out if m["aa"]}
    for m in out:
        if m["df"] not in (11, 17, 18):
            m["confirmed"] = m["parity_residual"] in known
            m["aa"] = m["parity_residual"]
        else:
            m["confirmed"] = True
    return [m for m in out if m["confirmed"]]


# ------------------------------------------------------------------------------------------- low-SNR demodulator
def _unit_syndromes(n):
    """Residual of a single 1 at each bit of an n-bit frame (the residual is linear over GF(2))."""
    out = np.zeros(n, np.int64)
    for i in range(n):
        b = np.zeros(n, np.uint8)
        b[i] = 1
        out[i] = _residual(b)
    return out


def _combos(n, kmax):
    """every set of 2..kmax of n positions, as a boolean mask per row"""
    from itertools import combinations
    out = [c for k in range(2, kmax + 1) for c in combinations(range(n), k)]
    m = np.zeros((len(out), n), bool)
    for i, c in enumerate(out):
        m[i, list(c)] = True
    return m


H = SPU // 2              # samples per half bit (one 0.5 us pulse)
PRE_ON = (0, 8, 28, 36)   # preamble pulses (0, 1, 3.5, 4.5 us) ...
PRE_OFF = (12, 16, 20, 44, 48, 52)   # ... and quiet points of the matched-filtered envelope
PRE_Z = 3.0               # preamble trigger: (pulses - quiet) > PRE_Z robust deviations of that statistic
FRAME_STRONG = 8.0        # whole-frame PPM energy (mean |on - off| over the 112 bits) z-score noise does not reach
WEAK_BITS = 12            # DF17/18 repair of 2..WEAK_FLIPS bits among the least reliable (soft PPM margin), only
WEAK_FLIPS = 4            # for a strong frame or an address another frame confirms
CHUNK = 4096
_S = {112: _unit_syndromes(112), 56: _unit_syndromes(56)}
_FIX1 = {int(s): i for i, s in enumerate(_S[112]) if i >= 5}       # DF17/18: one bit outside the DF field
_WEAK = _combos(WEAK_BITS, WEAK_FLIPS)
_DFW = np.array([16, 8, 4, 2, 1])


def matched_envelope(y):
    """|y| through the 0.5 us pulse matched filter (complex 4-sample box, before detection): e[i] covers
    y[i .. i+3]. Pre-detection filtering to the pulse bandwidth gains ~2 dB over |y| at 4 MHz."""
    y = np.asarray(y, np.complex64)
    c = np.concatenate([[0], np.cumsum(y, dtype=np.complex128)])
    return (np.abs(c[H:] - c[:-H]) / H).astype(np.float32)


def demod_lowsnr(y, pre_z=PRE_Z):
    """Mode S at low SNR from the complex slice y at FS: the pulse-matched envelope; every preamble peak (four
    pulses minus six quiet points) over pre_z robust deviations read in one pass (soft PPM: on-half minus
    off-half per bit); the CRC residual from per-bit syndromes; DF17/18 frames repaired by syndrome: any one bit
    (outside the DF field), or 2..WEAK_FLIPS of the WEAK_BITS least reliable bits when the whole frame is strong
    (its PPM energy >= FRAME_STRONG deviations over noise) or another frame confirms the address. Accept rules as demod(): DF17/18 residual 0
    (after repair), DF11 < 128, address/parity DFs only for confirmed addresses; overlapping frames keep the first.
    Frames carry corrected_bits (0 = as received)."""
    e = matched_envelope(y)
    n = len(e) - (8 + 112) * SPU
    if n <= 0:
        return []
    c = sum(e[k:n + k] for k in PRE_ON) / 4 - sum(e[k:n + k] for k in PRE_OFF) / 6
    sub = c[::7].astype(np.float64)
    med = float(np.median(sub))
    sd = 1.4826 * float(np.median(np.abs(sub - med))) + 1e-12
    z = (c.astype(np.float64) - med) / sd
    m = z > pre_z
    for k in (1, 2, 3):                                       # local maximum within +-3 samples
        m[k:] &= z[k:] >= z[:-k]
        m[:-k] &= z[:-k] > z[k:]
    cand = np.flatnonzero(m)
    q = np.abs(e[:n:13] - e[H:n + H:13]).astype(np.float64)   # |on - off| of one bit on noise (signals are sparse)
    q = q[q <= np.percentile(q, 99)]
    mu, sq = float(q.mean()), float(q.std()) / np.sqrt(112) + 1e-12
    cols = (8 * SPU + SPU * np.arange(112))[None, :]
    rec = []
    for i0 in range(0, len(cand), CHUNK):
        s = cand[i0:i0 + CHUNK]
        a, b = e[s[:, None] + cols], e[s[:, None] + cols + H]
        soft = a - b
        bits = soft > 0
        df = bits[:, :5] @ _DFW
        r112 = np.bitwise_xor.reduce(np.where(bits, _S[112], 0), axis=1)
        r56 = np.bitwise_xor.reduce(np.where(bits[:, :56], _S[56], 0), axis=1)
        res = np.where(df >= 16, r112, r56)
        es = (df == 17) | (df == 18)
        ok = (es & (res == 0)) | ((df == 11) & (res < 128)) | np.isin(df, (0, 4, 5, 16, 20, 21))
        fix = np.zeros(len(s), np.int8)
        for j in np.flatnonzero(es & (res != 0)):
            p = _FIX1.get(int(res[j]))
            if p is not None:
                bits[j, p] ^= True
                ok[j], fix[j] = True, 1
                continue
            w = np.argsort(np.abs(soft[j, 5:112]), kind="stable")[:WEAK_BITS] + 5
            hit = np.flatnonzero(np.bitwise_xor.reduce(np.where(_WEAK, _S[112][w], 0), axis=1) == res[j])
            if len(hit):
                bits[j, w[_WEAK[hit[0]]]] ^= True
                ok[j], fix[j] = True, int(_WEAK[hit[0]].sum())
        for j in np.flatnonzero(ok):
            fz = (float(np.abs(soft[j]).astype(np.float64).mean()) - mu) / sq
            rec.append(dict(s=int(s[j]), df=int(df[j]), bits=bits[j].astype(np.uint8), fix=int(fix[j]),
                            res=0 if fix[j] else int(res[j]), z=fz, a=a[j], b=b[j]))
    for r in rec:
        r["aa"] = "%06X" % int("".join(map(str, r["bits"][8:32])), 2)
    own = (11, 17, 18)
    known = {r["aa"] for r in rec if r["df"] in own and (r["fix"] < 2 or r["z"] >= FRAME_STRONG)}
    keep = [r for r in rec if (r["df"] in own and (r["fix"] < 2 or r["z"] >= FRAME_STRONG or r["aa"] in known))
            or (r["df"] not in own and f"{r['res']:06X}" in known)]
    noise = (float(np.median(np.abs(y))) or 1e-12) if keep else 1.0       # only for snr_db
    out, busy = [], -1
    for r in keep:
        if r["s"] < busy:
            continue
        nb = 112 if r["df"] >= 16 else 56
        bits = r["bits"][:nb]
        amp = float(np.maximum(r["a"][:nb], r["b"][:nb]).mean())          # pulse amplitude
        out.append({"t_s": r["s"] / FS, "df": r["df"], "bits": nb,
                    "hex": "%0*X" % (nb // 4, int("".join(map(str, bits)), 2)), "parity_residual": f"{r['res']:06X}",
                    "snr_db": round(float(20 * np.log10(amp / noise)), 1),
                    "aa": r["aa"] if r["df"] in own else f"{r['res']:06X}",
                    "corrected_bits": r["fix"], "frame_z": round(r["z"], 1), "confirmed": True})
        busy = r["s"] + (8 + nb) * SPU
    return out
