"""
sik_lowsnr.py -- SiK telemetry packets (MAVLink) at low SNR: weak-packet search, two-tone matched filter, soft bits,
Chase correction checked by the radio CRC and every MAVLink CRC, Golay (ECC=1) soft decoding.

Research (synthetic; research/drone_transmitters/05_sik_mavlink_details.md, SiK source BSD-2 in src_sik/):
  - Air rates and deviations are the SiK register tables (radio_443x.c reg 0x6E/0x6F, 0x72 x 625 Hz): deviation ~ rate
    up to 128 kb/s (h ~ 2), so the two tones are orthogonal and the optimal receiver is non-coherent: the energy of
    each tone over one bit (box filter), soft value (E+ - E-) / (E+ + E-).
  - A SiK packet: 1010 preamble, sync 0x2DD4, PN9-whitened bytes. ECC=0: [NETID hi, NETID lo, len, data, CRC-16 IBM];
    ECC=1 (radio_transmit_golay): [elen, Golay(23,12) of {netid lo, netid hi, len}, {crc lo, crc hi, len}, data padded
    to 3 bytes], crc = SiK crc16 (non-augmented remainder mod 0x1021, init 0; crc16("123456789") = 0xBEEF).
  - Golay (23,12), g(x) = 0xC75 (the generator of SiK's golay23.h tables, checked on all 4096 entries); 12 data bits
    in 2 x 3 bytes as golay.c packs them.
Accuracy rules (no packet is reported with unverified bytes as verified):
  - ECC=0 hard decode: the radio CRC (one of the IBM variants) or the MAVLink frames' own CRC_EXTRA check;
  - ECC=0 Chase (flips of the least reliable bits): accepted only when the radio CRC passes AND the data is a chain of
    CRC-valid MAVLink frames ending at the 2-byte TDM trailer (>= 32 check bits; packets without MAVLink: no Chase);
  - ECC=1: Chase-II soft decoding per Golay word, then the SiK CRC-16 and the two copies of the length must agree;
  - a packet that does not verify keeps only the MAVLink frames whose own CRC passes (frames_only).
Pure numpy.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np

from spectrum_intel.core import mavlink as MAV
from . import sik as SIK

# ------------------------------------------------------------------ SiK PHY tables (radio_443x.c)
_RATE_REG = {2e3: 0x1062, 4e3: 0x20C5, 8e3: 0x4189, 16e3: 0x8312, 19e3: 0x9BA6, 24e3: 0xC49C, 32e3: 0x0831,
             48e3: 0x0C4A, 64e3: 0x1062, 96e3: 0x1893, 128e3: 0x20C5, 192e3: 0x3127, 250e3: 0x4000}
_DEV_REG = {2e3: 0x03, 4e3: 0x06, 8e3: 0x0D, 16e3: 0x1A, 19e3: 0x1E, 24e3: 0x26, 32e3: 0x33, 48e3: 0x4D, 64e3: 0x66,
            96e3: 0x9A, 128e3: 0xCD, 192e3: 0xFE, 250e3: 0xFE}
EXACT_RATE = {k: v * 1e6 / (1 << (21 if k < 30e3 else 16)) for k, v in _RATE_REG.items()}   # txdtrtscale below 30k
DEV = {k: 625.0 * v for k, v in _DEV_REG.items()}
BANDS = ((414e6, 490e6), (849e6, 935e6))           # SiK frequency limits (main.c: 433 / 470 / 868 / 915 boards)
WEAK_RATES = (16e3, 19e3, 24e3, 32e3, 48e3, 64e3, 96e3, 128e3, 192e3, 250e3)
SEARCH_RATES = (16e3, 32e3, 64e3, 128e3, 250e3)     # box widths of the burst search (a width off by sqrt 2 costs
                                                   # < 0.5 dB of z; the rate itself is ranked from the measured width)
SYNC_BITS = np.array([1, 0] * 8 + [(SIK.SYNC >> (15 - i)) & 1 for i in range(16)], np.int8)   # 16 preamble + sync
SYNC_MIN = 0.45                                    # mean soft agreement with the 32 known bits (noise: sd ~ 0.1)
HW_ONLY_SYNC_MIN = 0.58                            # a packet only the radio CRC verifies (no MAVLink, ECC=0): 16
                                                   # CRC hypotheses = 2.4e-4 per noise sync, so its sync must be
                                                   # above any noise sync (max 0.53 over 300 noise slices x 9 CFOs)
CHASE_FRAME_BITS = 12                              # ECC=0 Chase per failing MAVLink frame: 2^12 flip patterns
GOLAY_CHASE = 5                                    # ECC=1: Chase-II flips per 23-bit word


# ------------------------------------------------------------------ CRCs
def _tab(poly, refl):
    t = np.zeros(256, np.uint32)
    for i in range(256):
        c = i if refl else i << 8
        for _ in range(8):
            if refl:
                c = (c >> 1) ^ poly if c & 1 else c >> 1
            else:
                c = ((c << 1) ^ poly) & 0xFFFF if c & 0x8000 else (c << 1) & 0xFFFF
        t[i] = c
    return [int(v) for v in t]


_T_MSB, _T_REF = _tab(0x8005, False), _tab(0xA001, True)


def crc_ibm(data, init: int, refl: bool) -> int:
    c = init
    if refl:
        for b in data:
            c = (c >> 8) ^ _T_REF[(c ^ b) & 0xFF]
    else:
        for b in data:
            c = ((c << 8) & 0xFFFF) ^ _T_MSB[((c >> 8) ^ b) & 0xFF]
    return c


def crc16_sik(data) -> int:
    """SiK crc.c: non-augmented remainder of the message polynomial mod 0x1021, init 0 (crc16("123456789") = 0xBEEF)."""
    r = 0
    for b in data:
        for i in range(7, -1, -1):
            r = (r << 1) | ((b >> i) & 1)
            if r & 0x10000:
                r ^= 0x11021
    return r


HW_VARIANTS = [(f"ibm_{'refl' if refl else 'msb'}_init{init:04x}_{order}", init, refl, order)
               for init in (0x0000, 0xFFFF) for refl in (False, True) for order in ("hi_first", "lo_first")]


# ------------------------------------------------------------------ Golay (23,12), g = 0xC75
def _gmod(a: int) -> int:
    for i in range(22, 10, -1):
        if a >> i & 1:
            a ^= 0xC75 << (i - 11)
    return a


G_ENC = np.array([_gmod(v << 11) for v in range(4096)], np.int64)           # data -> 11 parity bits
G_ERR = np.zeros(2048, np.int64)                                           # syndrome -> 23-bit error pattern
for _w in (3, 2, 1):
    for _pos in combinations(range(23), _w):
        _e = sum(1 << p for p in _pos)
        G_ERR[_gmod(_e)] = _e


def _word_from(g6, k):
    """23-bit word k (0 / 1) of a 6-byte group: parity bits 0..10, data bits 11..22 (golay.c layout)."""
    a, b, c = g6[3 * k], g6[3 * k + 1], g6[3 * k + 2]
    return (a | (b & 7) << 8) | ((((c & 0x7F) << 5) | ((b & 0xF8) >> 3)) << 11)


# air-bit index (MSB first, 0..23 within the 3 bytes) of word bit j
_WBIT = np.array([7 - j for j in range(8)] + [8 + 7 - j for j in range(3)] +
                 [8 + 7 - (i + 3) for i in range(5)] + [16 + 7 - (i - 5) for i in range(5, 12)], np.int64)


def golay_encode(data3: bytes) -> bytes:
    g3 = bytes(data3)
    out = bytearray(6)
    v = g3[0] | (g3[1] & 0x0F) << 8
    s = int(G_ENC[v])
    out[0] = s & 0xFF; out[1] = (g3[0] & 0x1F) << 3 | s >> 8; out[2] = (g3[0] & 0xE0) >> 5 | (g3[1] & 0x0F) << 3
    v = g3[2] | (g3[1] & 0xF0) << 4
    s = int(G_ENC[v])
    out[3] = s & 0xFF; out[4] = (g3[2] & 0x1F) << 3 | s >> 8; out[5] = (g3[2] & 0xE0) >> 5 | (g3[1] & 0xF0) >> 1
    return bytes(out)


def golay_soft_decode(soft: np.ndarray):
    """Soft values (> 0 = bit 1) of 6 x n bytes of Golay-coded data -> (3 x n bytes, corrected bits, words changed).
    Chase-II per word: the GOLAY_CHASE least reliable bits flipped in every combination, each hard-decoded, the
    codeword with the least soft distance kept."""
    nb = len(soft) // 48
    s = np.asarray(soft[:48 * nb], float).reshape(nb * 2, 24)
    sw = s[:, _WBIT]                                                     # (words, 23) in word-bit order
    hard = (sw > 0).astype(np.int64)
    r = (hard << np.arange(23)).sum(1)
    rel = np.abs(sw)
    least = np.argsort(rel, 1)[:, :GOLAY_CHASE]
    pats = np.array([sum(1 << k for k in range(GOLAY_CHASE) if m >> k & 1) for m in range(1 << GOLAY_CHASE)])
    flips = np.zeros((len(r), len(pats)), np.int64)
    for k in range(GOLAY_CHASE):
        flips |= ((pats >> k & 1)[None, :] << least[:, k:k + 1])
    rf = r[:, None] ^ flips
    syn = G_ENC[(rf >> 11) & 0xFFF] ^ (rf & 0x7FF)
    cw = rf ^ G_ERR[syn]
    diff = cw ^ r[:, None]
    bits = (diff[:, :, None] >> np.arange(23)) & 1
    cost = (bits * rel[:, None, :]).sum(2)
    best = cw[np.arange(len(r)), np.argmin(cost, 1)]
    nfix = int(sum(bin(int(v)).count("1") for v in best ^ r))
    changed = int(np.count_nonzero(best ^ r))
    data = (best >> 11) & 0xFFF
    out = bytearray()
    for i in range(nb):
        v1, v2 = int(data[2 * i]), int(data[2 * i + 1])
        out += bytes([v1 & 0xFF, (v1 >> 8) & 0x0F | (v2 >> 4) & 0xF0, v2 & 0xFF])
    return bytes(out), nfix, changed


# ------------------------------------------------------------------ demodulation
def tone_soft(y: np.ndarray, ofs: float, rate: float, dev: float, cfo: float = 0.0):
    """Non-coherent two-tone matched filter: per sample n, the soft value of the bit starting at n,
    (E+ - E-) / (E+ + E-) with E = |sum of one bit of the tone-mixed signal|^2. Also returns E+ + E-."""
    n = np.arange(len(y), dtype=np.float64)
    L = max(1, int(round(ofs / rate)))
    y = np.asarray(y, np.complex64)
    out = []
    for f in (cfo + dev, cfo - dev):
        ph = ((-f / ofs) * n) % 1.0                                  # phase in turns, reduced before float32
        z = y * np.exp(2j * np.pi * ph.astype(np.float32))
        c = np.zeros(len(z) + 1, np.complex64)
        np.cumsum(z, out=c[1:])
        d = c[L:] - c[:-L]
        out.append(d.real * d.real + d.imag * d.imag)
    ep, em = out
    tot = ep + em + 1e-30
    return (ep - em) / tot, tot


def sync_search(soft: np.ndarray, sps: float, top: int = 3):
    """Starts of the 32 known bits (16 preamble + 0x2DD4) by soft correlation, either polarity:
    [(score, index, inverted)] with score = mean agreement (1 = perfect)."""
    K = len(SYNC_BITS)
    idx = np.round(np.arange(K) * sps).astype(int)
    n = len(soft) - idx[-1] - 1
    if n <= 0:
        return []
    p = SYNC_BITS * 2 - 1
    c = np.zeros(n)
    for k in range(K):
        c += p[k] * soft[idx[k]:idx[k] + n]
    c /= K
    out = []
    a = np.abs(c)
    for _ in range(top):
        i = int(np.argmax(a))
        if a[i] < SYNC_MIN:
            break
        out.append((float(a[i]), i, bool(c[i] < 0)))
        a[max(0, i - int(8 * sps)):i + int(8 * sps)] = 0
    return out


def soft_bits(soft: np.ndarray, start: float, sps: float, nbits: int, track: int = 64):
    """Soft bits from start (sample of bit 0), with timing tracked every `track` bits (+-1 sample, by the largest
    mean |soft|)."""
    out = np.zeros(nbits)
    t = float(start)
    k = 0
    while k < nbits:
        m = min(track, nbits - k)
        best = None
        for d in (-1, 0, 1):
            ii = np.round(t + d + np.arange(m) * sps).astype(int)
            if ii[-1] >= len(soft) or ii[0] < 0:
                continue
            v = soft[ii]
            sc = float(np.mean(np.abs(v)))
            if best is None or sc > best[0]:
                best = (sc, d, v)
        if best is None:
            ii = np.round(t + np.arange(m) * sps).astype(int)
            ok = ii < len(soft)
            out[k:k + m][ok] = soft[ii[ok]]
            break
        out[k:k + m] = best[2]
        t += best[1] + m * sps
        k += m
    return out


# ------------------------------------------------------------------ coherent detection (h ~ 2)
def _templates(h: float, bt: float = 0.5, m: int = 8):
    """T[c, i]: unit-amplitude waveform of bit k at m sub-samples, context c = 4 b(k-1) + 2 b(k) + b(k+1), +dev for
    a 1. Gaussian frequency pulse (Si443x GFSK BT 0.5); bits older than k-1 add whole turns (pi h each, ~2 pi)."""
    fine = 64
    sig = np.sqrt(np.log(2)) / (2 * np.pi * bt) * fine
    k = np.arange(-int(5 * sig) - 1, int(5 * sig) + 2)
    g = np.exp(-k ** 2 / (2 * sig ** 2))
    g /= g.sum()
    pul = np.convolve(np.ones(fine), g)                       # frequency pulse of one bit, area = fine samples
    P = np.cumsum(pul) / fine                                 # 0 -> 1
    off = len(k) // 2                                         # pulse sample of the bit start
    T = np.zeros((8, m), complex)
    for c in range(8):
        bits = [(c >> 2) & 1, (c >> 1) & 1, c & 1]
        th = np.zeros(m)
        for i in range(m):
            t = (i + 0.5) * fine / m                          # within bit k (fine samples)
            for j, b in zip((-1, 0, 1), bits):
                tau = t - j * fine + off
                q = 0.0 if tau < 0 else (1.0 if tau >= len(P) else P[int(tau)])
                if j == -1:
                    q -= 1.0                                  # the previous bit's whole turn is not counted
                th[i] += np.pi * h * (2 * b - 1) * q
        T[c] = np.exp(1j * th)
    return T


_TPL = {}


def coherent_soft(y: np.ndarray, ofs: float, rate: float, dev: float, cfo: float, start: float, nbits: int,
                  inv: bool, soft0: np.ndarray, iters: int = 3, W: int = 16):
    """Coherent decision-feedback detection: bit-context templates (previous / next bit from the last decisions),
    carrier frequency refined from the decision-removed products, phase smoothed over +-W bits, the h - 2 phase walk
    of each bit removed. soft0: first decisions (non-coherent). Returns soft bits (> 0 = 1)."""
    h = 2 * dev / rate
    key = round(h, 4)
    if key not in _TPL:
        _TPL[key] = _templates(h)
    T = _TPL[key]
    sgn = -1 if inv else 1
    if inv:
        T = T[[7 - c for c in range(8)]]                      # inverted FSK: air bit b sent as 1 - b
    sps = ofs / rate
    grid = start + np.arange(nbits)[:, None] * sps + (np.arange(8)[None, :] + 0.5) * sps / 8
    nb = int((grid[:, -1] < len(y) - 3).sum())
    b = (np.asarray(soft0[:nb]) > 0).astype(int)
    n = np.arange(len(y))
    f = cfo
    bp = np.r_[b[:1], b[:-1]]
    bn = np.r_[b[1:], b[-1:]]
    c = 4 * bp + 2 * b + bn
    best = None
    r = y * np.exp(-2j * np.pi * f / ofs * n)
    for dt in np.arange(-1.5, 1.51, 0.25) * sps / 8:       # template timing: the context-matched energy
        p = np.clip(grid[:nb] + dt, 0, len(y) - 2)
        i0 = np.floor(p).astype(int)
        fr = p - i0
        R = r[i0] * (1 - fr) + r[i0 + 1] * fr
        e = float(np.sum(np.abs(np.einsum("km,km->k", R, np.conj(T[c])))))
        if best is None or e > best[0]:
            best = (e, dt)
    pos = np.clip(grid[:nb] + best[1], 0, len(y) - 2)
    for it in range(iters):
        r = y * np.exp(-2j * np.pi * f / ofs * n)
        i0 = np.floor(pos).astype(int)
        fr = pos - i0
        R = r[i0] * (1 - fr) + r[i0 + 1] * fr
        M = R @ np.conj(T).T                                  # (bits, 8 contexts)
        bp = np.r_[b[:1], b[:-1]]
        bn = np.r_[b[1:], b[-1:]]
        c = 4 * bp + 2 * b + bn
        walk = np.pi * (h - 2) * np.r_[0, 0, np.cumsum(2 * b - 1)[:-2]] * sgn
        w = M[np.arange(nb), c] * np.exp(-1j * walk)
        if it == 0:                                           # carrier refinement from the phase slope
            L = 1 << int(np.ceil(np.log2(8 * nb)))
            S = np.abs(np.fft.fft(w, L))
            kk = int(np.argmax(S))
            a1, a2, a3 = S[(kk - 1) % L], S[kk], S[(kk + 1) % L]
            d = 0.5 * (a1 - a3) / (a1 - 2 * a2 + a3) if (a1 - 2 * a2 + a3) != 0 else 0.0
            nu = ((kk + d + L / 2) % L - L / 2) / L           # cycles per bit
            f += nu * rate
            continue
        cs = np.concatenate([[0], np.cumsum(w)])
        lo = np.clip(np.arange(nb) - W, 0, nb)
        hi = np.clip(np.arange(nb) + W + 1, 0, nb)
        ph = np.angle(cs[hi] - cs[lo]) + walk
        rot = np.exp(-1j * ph)
        m1 = np.real(M[np.arange(nb), 4 * bp + 2 + bn] * rot)
        m0 = np.real(M[np.arange(nb), 4 * bp + bn] * rot)
        soft = m1 - m0
        b = (soft > 0).astype(int)
    scale = np.mean(np.abs(soft)) + 1e-30
    out = np.zeros(len(soft0))
    out[:nb] = soft / scale
    out[nb:] = soft0[nb:] if len(soft0) > nb else 0
    return out


# ------------------------------------------------------------------ packet decoding
def mav_chain(data: bytes):
    """Frames when `data` is a chain of CRC-valid MAVLink frames from byte 0 to the 2-byte TDM trailer, else None."""
    fr = MAV.scan(data[:-2]) if len(data) > 2 else []
    if not fr or any(f.get("crc_ok") is not True for f in fr):
        return None
    tot = 0
    for f in fr:
        tot += (8 if f["version"] == 1 else 12) + f["len"]
    return fr if tot == len(data) - 2 else None


def _plain_check(d: bytes, L: int):
    """ECC=0 packet d (dewhitened bytes from NETID): matching radio-CRC variants."""
    body = d[:3 + L]
    if len(d) < 5 + L:
        return []
    rx_hi, rx_lo = (d[3 + L] << 8) | d[4 + L], (d[4 + L] << 8) | d[3 + L]
    return [name for name, init, refl, order in HW_VARIANTS
            if crc_ibm(body, init, refl) == (rx_hi if order == "hi_first" else rx_lo)]


def _packet_dict(d: bytes, L: int, wname: str, crc_names, frames, **kw):
    data = d[3:3 + L]
    n_ok = sum(1 for f in frames if f.get("crc_ok"))
    out = dict(netid=(d[0] << 8) | d[1], length=L, whitening=wname, hw_crc_variant=crc_names or None,
               hw_crc_ok=bool(crc_names), mavlink_frames=frames, mavlink_crc_ok=n_ok, ecc=False,
               tdm_trailer_hex=data[-2:].hex() if L >= 2 else None, data_hex=data.hex(), **kw)
    out.update(MAV.packet_role(frames))
    return out


def _crc_x25_lin(nbytes: int, pos_bits) -> np.ndarray:
    """Linear part of the MAVLink X.25 CRC (init 0) of a unit error at each bit position of an n-byte message."""
    out = np.zeros(len(pos_bits), np.int64)
    for j, p in enumerate(pos_bits):
        u = bytearray(nbytes)
        u[p >> 3] = 0x80 >> (p & 7)
        out[j] = MAV.x25(bytes(u), 0)
    return out


def _chase_frame(fb: bytes, soft_f: np.ndarray, hdr: int, extra: int):
    """One MAVLink frame (bytes fb from STX, its soft bits soft_f): flip patterns of the CHASE_FRAME_BITS least
    reliable bits of seq .. payload .. CRC (STX, len and msgid kept) whose X.25 + CRC_EXTRA passes, least weight
    first. Returns a list of corrected frames (bytes, bits flipped)."""
    n = len(fb)
    body_end = n - 2                                                     # CRC over fb[1:body_end] + extra
    cand = [p for p in range(8 * n) if not (p < 16 or (hdr == 6 and 40 <= p < 48) or (hdr == 10 and 56 <= p < 80))]
    cand = np.array(cand)
    cand = cand[np.argsort(np.abs(soft_f[cand]))[:CHASE_FRAME_BITS]]
    K = len(cand)
    rx = fb[-2] | fb[-1] << 8
    res0 = MAV.x25(bytes([extra]), MAV.x25(fb[1:body_end])) ^ rx
    con = np.zeros(K, np.int64)
    inb = cand < 8 * body_end
    if inb.any():                                                        # message bits: CRC of a unit error
        con[inb] = _crc_x25_lin(body_end - 1 + 1, [int(p) - 8 for p in cand[inb]])
    for j in np.flatnonzero(~inb):                                       # received-CRC bits (lo byte, then hi)
        q = int(cand[j]) - 8 * body_end
        con[j] = (0x80 >> (q & 7)) << (8 if q >= 8 else 0)
    pats = ((np.arange(1, 1 << K)[:, None] >> np.arange(K)[None, :]) & 1).astype(bool)
    res = np.full(len(pats), res0, np.int64)
    for j in range(K):
        res[pats[:, j]] ^= con[j]
    out = []
    for pi in np.flatnonzero(res == 0)[np.argsort(pats[res == 0].sum(1), kind="stable")][:4]:
        b = bytearray(fb)
        for j in np.flatnonzero(pats[pi]):
            p = int(cand[j])
            b[p >> 3] ^= 0x80 >> (p & 7)
        out.append((bytes(b), int(pats[pi].sum())))
    return out


def _chase_plain(soft: np.ndarray, wname: str):
    """ECC=0 correction inside the MAVLink frames: the hard data is walked as a frame chain (STX, len, msgid as read);
    each frame whose CRC fails gets a Chase search over its own least reliable bits (_chase_frame); a correction is
    kept only when the whole packet's radio CRC then passes (>= 32 check bits). Header / length / radio-CRC bytes are
    never flipped."""
    w = SIK.WHITEN[wname]
    hard = (soft > 0).astype(np.uint8)
    nby = len(hard) // 8
    d0 = bytes(np.packbits(hard[:8 * nby]) ^ w[:nby])
    L = d0[2]
    if L < 10 or 5 + L > nby:
        return None
    sgn = np.unpackbits(w[:nby]).astype(float) * -2 + 1
    sd = soft[:8 * nby] * sgn                                            # dewhitened soft bits
    pos, frames = 3, []
    end = 3 + L - 2
    while pos < end:
        stx = d0[pos]
        if stx not in (0xFE, 0xFD) or pos + 2 > end:
            return None
        hdr = 6 if stx == 0xFE else 10
        ln = d0[pos + 1]
        n = hdr + ln + 2
        if pos + n > end or (stx == 0xFD and d0[pos + 2] & 0x01):
            return None
        msgid = d0[pos + 5] if stx == 0xFE else d0[pos + 7] | d0[pos + 8] << 8 | d0[pos + 9] << 16
        info = MAV.MSGS.get(msgid)
        if info is None:
            return None
        fb = d0[pos:pos + n]
        ok = MAV.x25(bytes([info[1]]), MAV.x25(fb[1:n - 2])) == (fb[-2] | fb[-1] << 8)
        frames.append((pos, n, [(fb, 0)] if ok else _chase_frame(fb, sd[8 * pos:8 * (pos + n)], hdr, info[1])))
        if not frames[-1][2]:
            return None
        pos += n
    if pos != end or all(c[0][1] == 0 for _, _, c in frames):
        return None
    from itertools import product
    for combo in product(*[c for _, _, c in frames]):
        b = bytearray(d0[:5 + L])
        for (p, n, _), (fb, _) in zip(frames, combo):
            b[p:p + n] = fb
        names = _plain_check(bytes(b), L)
        if names:
            fr = mav_chain(bytes(b[3:3 + L]))
            if fr is not None:
                return _packet_dict(bytes(b), L, wname, names, fr, bits_corrected=sum(k for _, k in combo))
    return None


def _decode_golay(soft: np.ndarray, wname: str):
    """ECC=1 packet: soft bits after the sync -> dict or None (SiK CRC-16 and both length copies must agree)."""
    w = SIK.WHITEN[wname]
    nby = len(soft) // 8
    if nby < 13:
        return None
    sgn = np.unpackbits(w[:nby]).astype(float) * -2 + 1                # dewhiten the soft values
    s = soft[:8 * nby] * sgn
    hdr, f1, c1 = golay_soft_decode(s[8:8 + 96])                         # header + CRC groups (after elen)
    netid, L = hdr[0] | hdr[1] << 8, hdr[2]
    if hdr[5] != L or L == 0:
        return None
    rlen = (L + 2) // 3 * 3
    if 1 + 12 + 2 * rlen > nby:
        return None
    data, f2, c2 = golay_soft_decode(s[8 + 96:8 + 96 + 16 * rlen])
    data = data[:L]
    if crc16_sik(data) != (hdr[3] | hdr[4] << 8):
        return None
    elen = int(np.packbits((s[:8] > 0).astype(np.uint8))[0])
    frames = MAV.scan(data[:-2] if L > 2 else data)
    out = dict(netid=netid, length=L, whitening=wname, ecc=True, golay_bits_corrected=f1 + f2,
               golay_words_corrected=c1 + c2, sik_crc_ok=True, hw_crc_ok=False, hw_crc_variant=None,
               length_byte_ok=elen == 2 * (rlen + 6), mavlink_frames=frames,
               mavlink_crc_ok=sum(1 for f in frames if f.get("crc_ok")),
               tdm_trailer_hex=data[-2:].hex() if L >= 2 else None, data_hex=data.hex())
    out.update(MAV.packet_role(frames))
    return out


def decode_soft(soft: np.ndarray):
    """Soft bits after the sync (polarity applied) -> the best verified packet dict, a frames-only dict, or None.
    Order: hard decode with the radio CRC; Golay (ECC=1); Chase (ECC=0, radio CRC + MAVLink chain); frames only."""
    hard = (soft > 0).astype(np.uint8)
    r = SIK.decode_packet(hard, False)
    if r and r.get("hw_crc_ok"):
        r.update(ecc=False, bits_corrected=0)
        return r
    for wname in SIK.WHITEN:
        g = _decode_golay(soft, wname)
        if g:
            return g
    for wname in SIK.WHITEN:
        c = _chase_plain(soft, wname)
        if c:
            return c
    if r and r.get("mavlink_crc_ok"):
        r.update(ecc=False, frames_only=True)
        return r
    return _frames_anywhere(hard)


def _frames_anywhere(hard: np.ndarray):
    """MAVLink frames whose own CRC passes anywhere in the dewhitened bytes (length byte unreadable)."""
    nby = len(hard) // 8
    raw = np.packbits(hard[:8 * nby])
    best = None
    for wname, w in SIK.WHITEN.items():
        d = bytes(raw ^ w[:nby])
        fr = [f for f in MAV.scan(d[3:]) if f.get("crc_ok")]
        if fr and (best is None or len(fr) > len(best[1])):
            best = (wname, fr, d)
    if not best:
        return None
    wname, fr, d = best
    out = dict(netid=(d[0] << 8) | d[1], length=None, whitening=wname, hw_crc_ok=False, hw_crc_variant=None,
               mavlink_frames=fr, mavlink_crc_ok=len(fr), ecc=False, frames_only=True)
    out.update(MAV.packet_role(fr))
    return out


def packet_bits(d: dict) -> int:
    """Air bits after the sync of a decoded packet (for its end time)."""
    if d.get("ecc"):
        return 8 * (1 + 2 * ((d["length"] + 2) // 3 * 3 + 6))
    return 8 * (5 + (d["length"] or 0))


# ------------------------------------------------------------------ weak-packet search
class _Masked:
    """The score maps with found regions masked, without copying them: per map a list of masked rectangles and the
    row maxima (refreshed on masked rows only), so each search step is an argmax over rows, not over the maps."""

    def __init__(self, maps):
        self.maps = maps
        self.rects = [[] for _ in maps]
        self.rmax = [z.max(1) for _, _, z in maps]

    def row(self, k, i):
        r = self.maps[k][2][i]
        rs = [(c0, c1) for r0, r1, c0, c1 in self.rects[k] if r0 <= i < r1 and c0 < c1]
        if rs:
            r = r.copy()
            for c0, c1 in rs:
                r[c0:c1] = -np.inf
        return r

    def best(self, k):
        """(value, (row, col)) of the flat argmax (first in row-major order, as np.argmax) of masked map k."""
        ti = int(np.argmax(self.rmax[k]))
        return float(self.rmax[k][ti]), (ti, int(np.argmax(self.row(k, ti))))

    def mask(self, wt, ta, tb, fa, fb):
        for k, (_, wf, z) in enumerate(self.maps):
            r0, c0 = max(0, ta - wt), max(0, fa - wf)
            self.rects[k].append((r0, tb, c0, max(0, fb)))
            for i in range(r0, min(tb, len(z))):
                self.rmax[k][i] = self.row(k, i).max()


W90_RATIO = 0.68                                   # 90 % power width / (2 dev + rate) of SiK GFSK (synthetic, all rates)


def find_bursts(y: np.ndarray, ofs: float, rates=WEAK_RATES, z_min: float = 7.0, max_n: int = 12,
                widths=WEAK_RATES):
    """Long weak SiK-like bursts in a band slice y (rate ofs). Spectrogram (~4-8 kHz bins), power over the floor
    averaged over each rate's occupied band (2 dev + rate) and ~1 ms; z = (mean - 1) x sqrt(cells) finds the region.
    The rate is then ranked from the region's own 90 % power width over its whole duration (W90_RATIO), the centre
    from its power centroid. Returns [(z, f_off_hz, t0_s, t1_s, rates ranked)] strongest first."""
    nfft = 1 << int(np.ceil(np.log2(ofs / 8e3)))
    T = len(y) // nfft
    if T < 8:
        return []
    S = np.abs(np.fft.fftshift(np.fft.fft(y[:T * nfft].reshape(T, nfft) * np.hanning(nfft)[None, :], axis=1),
                               axes=1)) ** 2
    fl = np.percentile(S, 20, axis=0) / 0.2231                         # exp-distributed power: p20 = 0.223 x mean
    fl = np.maximum(fl, np.median(fl) * 0.5)
    Q = S / fl[None, :]
    df = ofs / nfft
    dt = nfft / ofs
    wt = max(2, int(round(1e-3 / dt)))
    c = np.cumsum(np.cumsum(np.pad(Q, ((1, 0), (1, 0))), 0), 1)
    maps = []
    for r in widths:
        wf = max(1, int(round(W90_RATIO * (2 * DEV[r] + r) / df)))
        if wf >= nfft // 2:
            continue
        m = (c[wt:, wf:] - c[:-wt, wf:] - c[wt:, :-wf] + c[:-wt, :-wf]) / (wt * wf)
        maps.append((r, wf, (m - 1) * np.sqrt(wt * wf)))
    out = []
    mk = _Masked(maps)                                                 # found regions masked (no map copies)
    for _ in range(max_n):
        best = None
        for k, (r, wf, z) in enumerate(maps):
            v, i = mk.best(k)
            if best is None or v > best[0]:
                best = (v, i, r, wf, z)
        if best is None or best[0] < z_min:
            break
        zv, (ti, fi), r, wf, z = best
        col = z[:, fi]
        a = ti
        while a > 0 and col[a - 1] > 3.0:
            a -= 1
        b = ti
        while b + 1 < len(col) and col[b + 1] > 3.0:
            b += 1
        # the region's spectrum over its run: centroid + 90 % width (searched within +-1.5 x the widest SiK band)
        half = int(1.5 * (2 * DEV[max(rates)] + max(rates)) / df)
        j0, j1 = max(0, fi + wf // 2 - half), min(nfft, fi + wf // 2 + half)
        nfr = b + wt - a
        p = np.convolve(Q[a:b + wt, j0:j1].mean(0), np.ones(3) / 3, "same")
        p = np.clip(p - 1 - 3 / np.sqrt(3 * nfr), 0, None)            # noise: mean of 3 x nfr exp(1) cells
        if p.sum() <= 0:
            mk.mask(wt, a, b + wt, fi, fi + wf)
            continue
        cs = np.cumsum(p) / p.sum()
        lo, hi = np.searchsorted(cs, 0.05), np.searchsorted(cs, 0.95)
        w90 = (hi - lo) * df
        cen = j0 + (lo + hi) / 2
        ranked = sorted(rates, key=lambda q: abs(np.log(W90_RATIO * (2 * DEV[q] + q) / max(w90, df))))
        fo_, t0_, t1_ = (cen - nfft / 2) * df, a * dt, (b + wt) * dt
        if not any(abs(fo_ - o[1]) < 0.5 * wf * df and t0_ < o[3] and t1_ > o[2] for o in out):
            out.append((zv, fo_, t0_, t1_, ranked[:3]))
        mk.mask(wt, a, b + wt, int(j0 + lo - wf / 2), int(j0 + hi + wf / 2))   # the whole measured band
    return out


def try_weak(y: np.ndarray, ofs: float, rate: float, sync_end: int | None = None):
    """A slice y (rate ofs ~ 8 x rate, centred on the burst estimate) -> (decoded dict, sync sample, cfo) or None.
    CFO grid +-rate/4 in rate/8 steps (the burst centroid is within ~rate/13; a one-bit tone filter loses < 1 dB
    at rate/8 off); the best sync over the grid is decoded first. sync_end: the sync word starts before this sample
    (the end of the burst found by energy); the tone filter then runs over the search span only, and over the whole
    slice only for a candidate that is decoded (its values do not depend on the span: same result, less work)."""
    dev = DEV[rate]
    er = EXACT_RATE[rate]
    sps = ofs / er
    span = len(y) if sync_end is None else min(len(y), int(sync_end + (len(SYNC_BITS) + 2) * sps) + 2)
    cands = []
    for cfo in np.arange(-0.25, 0.2501, 0.125) * rate:
        soft, _ = tone_soft(y[:span], ofs, er, dev, cfo)
        for sc, i, inv in sync_search(soft, sps):
            cands.append((sc, i, inv, cfo))
    cands.sort(key=lambda c: -c[0])
    tried, full = [], {}
    for sc, i, inv, cfo in cands[:6]:
        if any(abs(i - j) < 4 * sps for j in tried):
            continue
        tried.append(i)
        if cfo not in full:
            full[cfo] = tone_soft(y, ofs, er, dev, cfo)[0]
        soft = full[cfo]
        start = i + len(SYNC_BITS) * sps
        nbits = int((len(soft) - start) / sps) - 1
        if nbits < 48:
            continue
        sb = soft_bits(soft, start, sps, min(nbits, 8 * 260))   # longest SiK packet: 260 bytes
        if inv:
            sb = -sb
        sc_ = coherent_soft(y, ofs, er, dev, cfo, start, len(sb), inv, sb)
        d = decode_soft(sc_)
        if not d or d.get("frames_only"):
            d2 = decode_soft(sb)                       # the non-coherent bits (another, independent try)
            if d2 and (not d or not d2.get("frames_only") or d2["mavlink_crc_ok"] > d["mavlink_crc_ok"]):
                d = d2
        if d and d.get("hw_crc_ok") and not d.get("mavlink_crc_ok") and sc < HW_ONLY_SYNC_MIN:
            d = None
        if d:
            d.update(sync="0x2DD4", polarity_inverted=inv, air_rate_bps=rate, sync_score=round(sc, 3),
                     cfo_hz=float(cfo), lowsnr=True)
            return d, start, float(cfo)
    return None
