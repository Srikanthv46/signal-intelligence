"""
elrs.py -- ExpressLRS over-the-air packets (research, PLAN R2c; research/drone_transmitters/07_elrs_details.md, from
ExpressLRS OTA.h / OTA.cpp / crc.cpp, GPL-3, read as reference only). Synthetic validation only.

OTA4 (8 bytes, sub-GHz LoRa / 2.4 GHz modes without "8ch"): byte 0 = type (bits 1:0) + crcHigh (bits 7:2), bytes 1-6
payload, byte 7 = crcLow; CRC-14 (0x2E57, MSB-first, non-reflected, no final XOR) over bytes 0-6 with crcHigh zeroed.
OTA8 (13 bytes): type in byte 0 bits 1:0, CRC-16 (0x3D65) over bytes 0-10, little-endian in bytes 11-12.
CRC init = ((UID4 << 8) | UID5) ^ (OTA_VERSION << 8), XOR the nonce except for SYNC packets; binding: OTA_VERSION
(4.x) / 0 (3.x). A SYNC packet carries UID4 and UID5 itself (3.x also UID3), so it verifies itself: the CRC computed
with its own UID bytes. Model match (UID5 ^= ~modelId & 0x3F) is not searched (64 x the false-pass rate of a 14-bit
CRC); such SYNC packets stay unverified.
SYNC body: 4.x: fhssIndex, nonce, rfRateEnum, {switchEncMode:1, newTlmRatio:3, geminiMode:1, otaProtocol:2}, UID4,
UID5; 3.x: fhssIndex, nonce, {switchEncMode:1, newTlmRatio:3, rateIndex:4}, UID3, UID4, UID5.
"""
from __future__ import annotations

import numpy as np

PACKET_TYPES = {0: "RCDATA / LINKSTATS", 1: "DATA", 2: "SYNC", 3: "?"}
CRC14_POLY, CRC16_POLY = 0x2E57, 0x3D65


def _table(bits, poly):
    t = []
    for i in range(256):
        c = i << (bits - 8)
        for _ in range(8):
            c = ((c << 1) ^ poly) if c & (1 << (bits - 1)) else (c << 1)
        t.append(c & ((1 << bits) - 1))
    return t


_T14, _T16 = _table(14, CRC14_POLY), _table(16, CRC16_POLY)


def crc(data, init, bits):
    t = _T14 if bits == 14 else _T16
    c = init
    for b in data:
        c = (c << 8) ^ t[((c >> (bits - 8)) ^ b) & 0xFF]
    return c & ((1 << bits) - 1)


OTA_PROTOCOL = {0: "normal (CRSF)", 1: "MAVLink"}         # common.h TX_NORMAL_MODE / TX_MAVLINK_MODE (3.5+)


def _sync_fields(body, ver):
    """OTA_Sync_s (6 bytes) for OTA version 4 (4.x) or 3 (3.x)."""
    f = dict(fhss_index=body[0], nonce=body[1])
    if ver >= 4:
        b = body[3]
        f.update(rate_enum=body[2], switch_enc_mode=b & 1, tlm_ratio_code=(b >> 1) & 7, gemini_mode=(b >> 4) & 1,
                 ota_protocol=(b >> 5) & 3, uid4=body[4], uid5=body[5])
        f["link_mode"] = OTA_PROTOCOL.get(f["ota_protocol"], f"protocol {f['ota_protocol']}")
    else:
        b = body[2]
        f.update(switch_enc_mode=b & 1, tlm_ratio_code=(b >> 1) & 7, rate_index=b >> 4, uid3=body[3], uid4=body[4],
                 uid5=body[5])
    return f


def parse(payload: bytes):
    """OTA4 / OTA8 packet bytes -> dict (packet type; for SYNC the fields and whether its own UID bytes verify the
    CRC, which OTA version and whether in binding)."""
    p = bytes(payload)
    if len(p) not in (8, 13):
        return None
    typ = p[0] & 3
    out = dict(protocol="ExpressLRS", ota=("OTA4" if len(p) == 8 else "OTA8"), packet_type=PACKET_TYPES[typ],
               payload_hex=p.hex(), crc_ok=None)
    if typ != 2:
        return out
    if len(p) == 8:
        rx = ((p[0] >> 2) << 8) | p[7]
        data, bits = bytes([p[0] & 3]) + p[1:7], 14
    else:
        rx = p[11] | (p[12] << 8)
        data, bits = p[:11], 16
    body = p[1:7]
    for ver in (4, 3):
        f = _sync_fields(body, ver)
        inits = [(((f["uid4"] << 8) | f["uid5"]) ^ (ver << 8), False), (ver if ver >= 4 else 0, True)]
        for init, binding in inits:
            if crc(data, init, bits) == rx:
                out.update(crc_ok=True, ota_version=ver, binding=binding, sync=f)
                return out
    out["crc_ok"] = False
    out["note"] = "SYNC CRC not verified with its own UID bytes (model match on, other OTA version, or bit errors)"
    return out


def build_sync(fhss_index, nonce, rate, tlm_code, uid, ver=4, binding=False, ota8=False):
    """Encoder for tests: a SYNC packet as the TX builds it (uid = 6 UID bytes)."""
    if ver >= 4:
        body = bytes([fhss_index, nonce, rate, (tlm_code & 7) << 1, uid[4], uid[5]])
    else:
        body = bytes([fhss_index, nonce, ((tlm_code & 7) << 1) | ((rate & 15) << 4), uid[3], uid[4], uid[5]])
    init = (ver if ver >= 4 else 0) if binding else ((uid[4] << 8) | uid[5]) ^ (ver << 8)
    if not ota8:
        c = crc(bytes([2]) + body, init, 14)
        return bytes([2 | ((c >> 8) << 2)]) + body + bytes([c & 0xFF])
    pkt = bytes([2]) + body + bytes(4)
    c = crc(pkt, init, 16)
    return pkt + bytes([c & 0xFF, c >> 8])


# ---------------------------------------------------------------- FHSS hop sequence (research, PLAN R2d; file 07 §4)
# seed = UID[2..5] ^ OTA_VERSION in the low byte; LCG seed = (214013 seed + 2531011) mod 2^31, output seed >> 16;
# 256-entry sequence in blocks of freq_count: each block starts on the sync channel (freq_count // 2), the other
# entries are swapped with a random entry of the same block (rng % (count - 1) + 1). Facts from the published
# description, implemented independently.
FHSS_SEQUENCE_LEN = 256


def fhss_seed(uid2, uid3, uid4, uid5, ver=4):
    return (uid2 << 24) | (uid3 << 16) | (uid4 << 8) | (uid5 ^ ver)


def fhss_sequence(seed, count):
    """The 256-entry (or shorter, a multiple of count) channel-index sequence."""
    sync = count // 2
    n = (FHSS_SEQUENCE_LEN // count) * count
    seq = [sync if i % count == 0 else 0 if i % count == sync else i % count for i in range(n)]
    s = seed & 0xFFFFFFFF
    for i in range(n):
        if i % count:
            s = (214013 * s + 2531011) % (1 << 31)
            r = (s >> 16) % (count - 1) + 1
            j = (i // count) * count + r
            seq[i], seq[j] = seq[j], seq[i]
    return seq


def _lcg_jump(k):
    """(a, c) with LCG^k(s) = (a s + c) mod 2^31."""
    a, c, A, C = 1, 0, 214013, 2531011
    while k:
        if k & 1:
            a, c = (A * a) % (1 << 31), (A * c + C) % (1 << 31)
        A, C = (A * A) % (1 << 31), (A * C + C) % (1 << 31)
        k >>= 1
    return a, c


def uid23_candidates(uid4, uid5, count, observations, ver=4, uid3=None):
    """UID2 / UID3 pairs whose hop sequence puts every observed packet on its channel. observations: [(sequence
    index, channel index)], e.g. from a SYNC packet's fhssIndex plus the hops counted from its nonce. uid3 known
    (3.x SYNC) narrows the search to 256 seeds. Vectorised over the seeds; only the blocks holding an observation are
    simulated (the LCG jumps to each block's start)."""
    n_seq = (FHSS_SEQUENCE_LEN // count) * count
    u3 = np.arange(256) if uid3 is None else np.array([uid3])
    u2 = np.arange(128)                  # the LCG drops seed bit 31: UID2 bit 7 never changes the sequence
    U2, U3 = np.meshgrid(u2, u3, indexing="ij")
    seeds = ((U2.ravel().astype(np.int64) << 24) | (U3.ravel().astype(np.int64) << 16) | (uid4 << 8) | (uid5 ^ ver))
    ok = np.ones(len(seeds), bool)
    sync = count // 2
    blocks = {}
    for i, ch in observations:
        i %= n_seq
        blocks.setdefault(i // count, []).append((i % count, ch))
    base = np.array([sync if j == 0 else 0 if j == sync else j for j in range(count)], np.int16)
    for b, obs in blocks.items():
        a, c = _lcg_jump(b * (count - 1))
        st = (a * (seeds % (1 << 31)) + c) % (1 << 31)
        seq = np.tile(base, (len(seeds), 1))
        rows = np.arange(len(seeds))
        for j in range(1, count):
            st = (214013 * st + 2531011) % (1 << 31)
            r = (st >> 16) % (count - 1) + 1
            tmp = seq[rows, j].copy()
            seq[rows, j] = seq[rows, r]
            seq[rows, r] = tmp
        for j, ch in obs:
            ok &= seq[:, j] == ch
    return sorted((int(x >> 24) & 0xFF | hi, int(x >> 16) & 0xFF) for x in seeds[ok] for hi in (0, 0x80))


def recover_hops(sync, t_sync_us, sync_ch, interval_us, hop_every, count, packets, ver=None):
    """Hop-sequence recovery from one decoded SYNC packet and other packets of the link (research, PLAN R2d).
    sync: the parse() dict of a CRC-verified SYNC (fhss_index, nonce, uid4, uid5, uid3 on 3.x, ota_version), seen on
    channel index sync_ch; packets: [(t_us, channel index)] of the link's other packets. Each packet's nonce is counted from the SYNC by the
    packet interval; the sequence index advances when (nonce + 1) % hop_every == 0. Returns the UID2 / UID3
    candidates and, when they agree on the sequence, the next channels; None without an observation."""
    f = sync.get("sync") or sync
    ver = ver if ver is not None else sync.get("ota_version", 4)
    n0, i0 = f["nonce"], f["fhss_index"]
    seq_len = (FHSS_SEQUENCE_LEN // count) * count

    def index_at(dn):
        hops = sum(1 for n in range(n0, n0 + dn) if (n + 1) % hop_every == 0) if dn >= 0 else \
            -sum(1 for n in range(n0 + dn, n0) if (n + 1) % hop_every == 0)
        return (i0 + hops) % seq_len

    obs = [(i0, sync_ch)]
    for t, ch in packets:
        dn = round((t - t_sync_us) / interval_us)
        if dn != 0:
            obs.append((index_at(dn), ch))
    if len(obs) < 2:
        return None
    c = uid23_candidates(f["uid4"], f["uid5"], count, obs, ver, f.get("uid3"))
    out = dict(observations=len(obs), uid23_candidates=len(c), uid2_uid3=[f"{a:02X}{b:02X}" for a, b in c[:8]])
    seqs = {tuple(fhss_sequence(fhss_seed(a, b, f["uid4"], f["uid5"], ver), count)) for a, b in c}
    if len(seqs) == 1:
        s = seqs.pop()
        out["next_channels"] = [s[(i0 + k) % seq_len] for k in range(1, 9)]
    return out


# ---------------------------------------------------------------- LR1121 GFSK modes (research, PLAN G3; file 14 §3)
# 2.4 GHz FSK 1000 Hz / 500 Hz DVDA / 250 Hz DVDA (OTA4) and 900 MHz FSK 1000 Hz 8ch (OTA8): 300 kb/s, +-100 kHz,
# no pulse shaping, 16-bit 0x55 preamble, 16-bit sync word = UID5, UID4, fixed length, radio CRC off, whitening on
# (LR11xx default seed 0x1FF: the bit order is not published, so the CC2500-style PN9 bytes and their bit-reversed
# form are both tried). A SYNC packet verifies itself (its CRC with its own UID bytes) and its UID bytes must equal
# the sync word: the decode is reported only then.
GFSK_RATE, GFSK_DEV = 300e3, 100e3
GFSK_WHITENING = ("pn9_msb", "pn9_lsb", "none")


def _pn9_bytes(n):
    st, out = 0x1FF, []
    for _ in range(n):
        out.append(st & 0xFF)
        for _ in range(8):
            st = (st >> 1) | (((st ^ (st >> 5)) & 1) << 8)
    return out


_PN9 = _pn9_bytes(16)
_REV8 = [int(f"{v:08b}"[::-1], 2) for v in range(256)]


def gfsk_whiten(b: bytes, variant: str) -> bytes:
    if variant == "none":
        return bytes(b)
    w = _PN9 if variant == "pn9_msb" else [_REV8[v] for v in _PN9]
    return bytes(v ^ w[i] for i, v in enumerate(b))


def gfsk_frame_bits(uid, packet: bytes, variant="pn9_msb") -> np.ndarray:
    """Synthesis / tests: preamble 0x55 0x55, sync UID5 UID4, whitened packet (MSB first)."""
    by = bytes([0x55, 0x55, uid[5], uid[4]]) + gfsk_whiten(packet, variant)
    return np.array([(v >> (7 - i)) & 1 for v in by for i in range(8)], np.uint8)


def _bits_to_bytes(bits):
    n = len(bits) // 8
    return bytes(int("".join(map(str, bits[8 * i:8 * i + 8])), 2) for i in range(n))


def gfsk_try_decode(y, ofs, rate=GFSK_RATE):
    """One 300 kb/s FSK burst at ~8 samples/bit -> dict (verified SYNC packet: UID4 / UID5, OTA version, whitening)
    or None."""
    from . import sik as SIK
    for ph, bits in SIK.demod_bits(y, ofs, rate):
        for inv in (False, True):
            b = (1 - bits) if inv else bits
            d = np.flatnonzero(np.diff(b.astype(np.int8)) == 0)
            edges = np.r_[-1, d, len(b) - 1]
            for a0, a1 in zip(edges[:-1], edges[1:]):
                if a1 - a0 < 12:                                    # >= 12 bits of the 16-bit preamble
                    continue
                for s0 in range(int(a1) - 1, int(a1) + 3):          # the sync starts where the alternation ends
                    for L in (8, 13):
                        seg = b[s0:s0 + 16 + 8 * L]
                        if len(seg) < 16 + 8 * L:
                            continue
                        raw = _bits_to_bytes(seg)
                        for wv in GFSK_WHITENING:
                            p = parse(gfsk_whiten(raw[2:], wv))
                            if not p or p["packet_type"] != "SYNC" or not p["crc_ok"]:
                                continue
                            f = p["sync"]
                            if (raw[0], raw[1]) != (f["uid5"], f["uid4"]):
                                continue
                            return dict(protocol="ExpressLRS GFSK (LR1121)", sync_word=f"0x{raw[0]:02X}{raw[1]:02X}",
                                        uid4=f["uid4"], uid5=f["uid5"], whitening=wv, ota=p["ota"],
                                        ota_version=p["ota_version"], binding=p["binding"], sync=f,
                                        polarity_inverted=bool(inv), crc_ok=True)
    return None


# ---------------------------------------------------------------- 2.4 GHz FSK modes (LR1121 K1000 / DK500 / DK250)
# Measured on the 2026-12-23 signal-vault captures (2440MHz_EXPRESSELRS_BK250 / BK500, bench/elrs_20261223); the
# firmware facts (ExpressLRS LR1121.cpp Config / SetPacketParamsFSK, lib/FEC) were read as reference only and the code
# below is written from the measured layout:
# - 300 kb/s 2-FSK, +-100 kHz, no pulse shaping; preamble 1010... (16 bits); 16-bit sync word = UID5, UID4 (MSB
#   first); fixed length 14 bytes, no radio CRC;
# - the 14 bytes are the 8-byte OTA4 packet in Hamming(7,4): nibble 2i = low nibble of byte i, 2i+1 = high nibble;
#   codeword = data nibble in bits 0-3, parity bits 4, 5, 6 = d0^d2^d3, d0^d1^d3, d0^d1^d2; air byte 2r holds bit r of
#   codewords 0-7 (codeword j in bit j), air byte 2r+1 bit r of codewords 8-15 (r = 0..6);
# - LR11xx whitening over the 14 bytes: x^9 + x^5 + 1, state 0x100, output bit 0, then bit0 ^ bit5 shifted in at
#   bit 8, XORed onto the air bits in order (bytes MSB first).
# Proof (2026-12-23): all 16 codeword syndromes of 33 packets agree only for this layout, the whitening leaves zero
# FEC corrections on clean packets, and every packet's CRC-14 seed is ((UID4 << 8) | UID5) ^ (4 << 8) ^ nonce with
# UID4 / UID5 = the sync word (3,034 packets, nonces stepping by one per 1 ms slot). The 900 MHz FSK mode (OTA8, no
# FEC) keeps gfsk_try_decode.
FSK2G4_AIR_BYTES = 14
FSK2G4_PREAMBLE_BITS = 16
FSK2G4_INTERVAL_US = 1000.0       # 1000 Hz air rate for K1000, DK500 (each packet sent 2x) and DK250 (4x)
FSK2G4_MAX_CORR = 2               # codeword bits the soft decode changed vs the hard bits, alone (random: ~14 of 16)
FSK2G4_MAX_CORR_LINK = 6          # ... when another packet of the block confirms the link (UID + nonce walk)
FSK2G4_RATE_ENUM = {34: "FSK 2.4 GHz DVDA 250 Hz (DK250)", 35: "FSK 2.4 GHz DVDA 500 Hz (DK500)",
                    36: "FSK 2.4 GHz 1000 Hz (K1000)"}       # common.h expresslrs_RFrates_e (4.x)
FSK2G4_MODE = "FSK 2.4 GHz, 1000 Hz air rate (K1000, DK500 or DK250)"


def lr11xx_whitening(n: int) -> np.ndarray:
    """LR11xx GFSK whitening bits in air order (measured, see above)."""
    st, out = 0x100, np.zeros(n, np.uint8)
    for i in range(n):
        out[i] = st & 1
        fb = (st ^ (st >> 5)) & 1
        st = (st >> 1) | (fb << 8)
    return out


def _h74(n: int) -> int:
    d0, d1, d2, d3 = n & 1, (n >> 1) & 1, (n >> 2) & 1, (n >> 3) & 1
    return n | ((d0 ^ d2 ^ d3) << 4) | ((d0 ^ d1 ^ d3) << 5) | ((d0 ^ d1 ^ d2) << 6)


H74_CODES = np.array([_h74(n) for n in range(16)], np.uint8)
_H74_PM = ((H74_CODES[:, None] >> np.arange(7)) & 1).astype(np.float64) * 2 - 1      # 16 x 7, +-1
_WHITE112 = lr11xx_whitening(8 * FSK2G4_AIR_BYTES)


def fec_encode(pkt8: bytes) -> bytes:
    """8-byte OTA4 packet -> the 14 FEC bytes (before whitening)."""
    cw = []
    for b in pkt8:
        cw += [int(H74_CODES[b & 15]), int(H74_CODES[b >> 4])]
    out = bytearray(FSK2G4_AIR_BYTES)
    for r in range(7):
        for j in range(8):
            out[2 * r] |= ((cw[j] >> r) & 1) << j
            out[2 * r + 1] |= ((cw[j + 8] >> r) & 1) << j
    return bytes(out)


def fsk2g4_air_bits(uid, pkt8: bytes) -> np.ndarray:
    """Synthesis / tests: the on-air bits of one packet (preamble, sync word UID5 UID4, whitened FEC payload)."""
    pay = np.unpackbits(np.frombuffer(fec_encode(pkt8), np.uint8)) ^ _WHITE112
    sync = np.unpackbits(np.array([uid[5], uid[4]], np.uint8))
    return np.r_[np.tile([1, 0], FSK2G4_PREAMBLE_BITS // 2), sync, pay].astype(np.uint8)


def fec_decode_soft(llr):
    """Soft (maximum-likelihood per codeword) decode of the 112 de-whitened air-bit LLRs (positive = 1, air order)
    -> (8 bytes, bits changed vs the hard decisions, smallest codeword metric margin)."""
    L = np.asarray(llr, np.float64).reshape(FSK2G4_AIR_BYTES, 8)[:, ::-1]   # [air byte][bit j, LSB first]
    cw = np.empty((16, 7))
    cw[:8] = L[0::2].T
    cw[8:] = L[1::2].T
    sc = cw @ _H74_PM.T                                                       # 16 codewords x 16 candidates
    k = sc.argmax(1)
    hard = (cw > 0).astype(np.int8)
    flips = int(np.sum(hard != ((H74_CODES[k][:, None] >> np.arange(7)) & 1)))
    s = np.sort(sc, 1)
    return bytes(int(k[2 * i]) | (int(k[2 * i + 1]) << 4) for i in range(8)), flips, float((s[:, -1] - s[:, -2]).min())


def fsk2g4_check(pkt8: bytes, uid4: int, uid5: int):
    """(OTA version, nonce or None for SYNC) when the packet's CRC-14 seed carries this UID: the seed's 6 checkable
    high bits must be UID4 ^ version (OTA 4.x: 4, 3.x: 3); the low byte then is UID5 ^ nonce. A SYNC packet must hit
    the seed exactly (nonce 0) or the binding seed. None when it does not fit."""
    ci = crc_init(pkt8)
    if ci is None:
        return None
    init = ci[0]
    typ = pkt8[0] & 3
    for ver in (4, 3):
        seed = (((uid4 << 8) | uid5) ^ (ver << 8)) & 0x3FFF
        if typ == 2:
            if init == seed or init == (ver if ver >= 4 else 0):
                return ver, None
            continue
        if (init ^ seed) >> 8 == 0:
            return ver, (init ^ seed) & 0xFF
    return None


def fsk2g4_decode(y, ofs, rate=GFSK_RATE, uid45=None):
    """One 300 kb/s FSK burst (complex baseband at ofs ~ 8 samples per bit, the burst with some margin) -> dict or
    None. The preamble is found by correlating the frequency discriminator with the 1010 pattern (peaks >= 4 bits
    apart: alternating data bits match too); a 1-bit shift of an alternating pattern inverts it, so both polarities
    are read. Blind (uid45 None): the sync word starts where the alternation ends (the last preamble bit and the first
    sync bits may continue it: 3 offsets). Guided (uid45 = (UID4, UID5) of a decoded packet): the sync word is the
    known one, placed where its soft correlation is largest. The payload bits are integrated over each bit and
    soft-decoded. Kept when the FEC changed <= FSK2G4_MAX_CORR_LINK bits and the CRC seed carries the UID
    (fsk2g4_check)."""
    y = np.asarray(y, np.complex64)
    sps = ofs / rate
    n_need = int((FSK2G4_PREAMBLE_BITS + 16 + 112) * sps)
    if len(y) < n_need:
        return None
    d = np.angle(y[1:] * np.conj(y[:-1])).astype(np.float64)
    L = int(round(8 * sps))                                   # 8 preamble bits
    t = np.where((np.arange(L) // sps).astype(int) % 2 == 0, 1.0, -1.0)
    t -= t.mean()
    c = np.correlate(d - np.convolve(d, np.ones(L) / L, "same"), t, "valid")
    if not len(c):
        return None
    cs = np.cumsum(np.r_[0.0, d])
    known = None
    if uid45 is not None:
        known = np.unpackbits(np.array([uid45[1], uid45[0]], np.uint8)).astype(float) * 2 - 1
    best = None
    lim = len(d) - int((16 + 112) * sps)
    order = []
    for i in np.argsort(-np.abs(c)):
        if all(abs(int(i) - j) >= 4 * sps for j in order):
            order.append(int(i))
            if len(order) == 8:
                break
    for i in order:
        if i >= lim:
            continue
        nb = int((len(d) - i) / sps) - 1
        ka = np.round(i + np.arange(nb) * sps).astype(int) + 1        # bit k: samples [a_k, b_k)
        kb = np.round(i + np.arange(1, nb + 1) * sps).astype(int) - 1
        v = (cs[kb] - cs[ka]) / np.maximum(kb - ka, 1)
        mid = v[:8].mean()
        amp = np.abs(v[:8] - mid).mean()
        if amp <= 0:
            continue
        # noncoherent tone energies per bit at the preamble's measured carrier +- deviation (the optimum detector for
        # 2-FSK without phase; ~3 dB better than the integrated discriminator near the noise): LLR = E(f1) - E(f0)
        n_ = np.arange(len(y))
        e_hi = np.cumsum(np.r_[0, y * np.exp(-1j * (mid + amp) * n_)])
        e_lo = np.cumsum(np.r_[0, y * np.exp(-1j * (mid - amp) * n_)])
        q = np.abs(e_hi[kb + 1] - e_hi[ka]) ** 2 - np.abs(e_lo[kb + 1] - e_lo[ka]) ** 2
        qs = np.abs(q[:8]).mean()
        if qs <= 0:
            continue
        v = q / qs
        mid, amp_q = 0.0, 1.0
        for pol in (1.0, -1.0):
            s = pol * (v - mid) / amp_q                           # +1 = bit 1
            hb = s > 0
            k = 1
            while k < len(hb) and hb[k] != hb[k - 1]:
                k += 1
            if known is not None:
                offs = [o for o in range(max(k - 4, 2), k + 2) if o + 128 <= len(s)]
                if not offs:
                    continue
                offs = [max(offs, key=lambda o: float(np.dot(s[o:o + 16], known)))]
            else:
                offs = [o for o in (k - 2, k - 1, k) if o >= 2 and o + 128 <= len(s)]
            for s0 in offs:
                if known is not None:
                    uid4, uid5 = uid45
                else:
                    sw = np.packbits((s[s0:s0 + 16] > 0).astype(np.uint8))
                    uid5, uid4 = int(sw[0]), int(sw[1])
                llr = s[s0 + 16:s0 + 128] * np.where(_WHITE112 == 1, -1.0, 1.0)
                pkt, flips, margin = fec_decode_soft(llr)
                if flips > FSK2G4_MAX_CORR_LINK:
                    continue
                chk = fsk2g4_check(pkt, uid4, uid5)
                if chk is None:
                    continue
                cand = (flips, -margin, dict(pkt=pkt, uid4=uid4, uid5=uid5, ver=chk[0], nonce=chk[1], flips=flips,
                                             margin=margin, inverted=pol < 0,
                                             dev_hz=float(amp * ofs / (2 * np.pi))))
                if best is None or cand[:2] < best[:2]:
                    best = cand
    if best is None:
        return None
    b = best[2]
    p = parse(b["pkt"])
    out = dict(protocol="ExpressLRS", phy="FSK 2.4 GHz (LR1121)", ota="OTA4", packet_type=p["packet_type"],
               payload_hex=b["pkt"].hex(), sync_word=f"0x{b['uid5']:02X}{b['uid4']:02X}", uid4=b["uid4"],
               uid5=b["uid5"], ota_version=b["ver"], nonce=b["nonce"], fec="Hamming(7,4) soft",
               fec_corrected=b["flips"], fec_margin=round(b["margin"], 2), whitening="lr11xx",
               binding=False, dev_hz=round(b["dev_hz"]),
               crc_ok=None, crc_basis="uid_in_sync_word")
    if p["packet_type"] == "SYNC":
        q = parse(b["pkt"])
        if q.get("crc_ok"):
            out.update(crc_ok=True, crc_basis="sync_self", sync=q["sync"], binding=q["binding"])
        else:
            return None
    return out


# ---------------------------------------------------------------- non-SYNC packets: link-level CRC check (bench 2026-12-08)
# RC data, link statistics and data packets seed their CRC with ((UID4 << 8) | UID5) ^ (OTA_VERSION << 8) ^ nonce
# (nonce in the low byte, research file 07 §3). Neither the UID nor the nonce is on air, so one packet cannot verify
# itself. But the CRC is affine in its init: for a fixed length the init that makes a received packet pass is unique
# (14 bits for OTA4 -- init bits 14-15 never reach the register --, 16 bits for OTA8) and is found by inverting a
# GF(2) matrix. Packets of one link share the high byte (UID4 ^ version) and their low bytes are UID5 ^ nonce with the
# nonce counting packet slots (+1 per interval, TX and RX alike). >= 3 packets agreeing on both is the check: a chance
# pass needs ~2^-6 per extra packet on the high bits (OTA4) and ~2^-8 per packet on the nonce walk.
# Validated on the 2026-12-08 915 MHz capture (testdata/live/LIVE_ELRS_DUAL150_915MHz): two TX packets and one RX
# telemetry packet, nonces n, n+1, n+2.
LINK_MIN_PACKETS = 3
_INV = {}


def _inverse(n_bytes, bits):
    """Rows of the inverse of the GF(2) map init -> CRC(zeros(n_bytes), init) (bits x bits), or None if singular."""
    key = (n_bytes, bits)
    if key not in _INV:
        cols = [crc(bytes(n_bytes), 1 << i, bits) for i in range(bits)]
        # augmented rows: row r = (bits of output bit r over the init bits i) | (identity bit r << bits)
        rows = [sum(((cols[i] >> r) & 1) << i for i in range(bits)) | (1 << (bits + r)) for r in range(bits)]
        ok = True
        for c in range(bits):
            p = next((r for r in range(c, bits) if (rows[r] >> c) & 1), None)
            if p is None:
                ok = False
                break
            rows[c], rows[p] = rows[p], rows[c]
            for r in range(bits):
                if r != c and (rows[r] >> c) & 1:
                    rows[r] ^= rows[c]
        _INV[key] = [row >> bits for row in rows] if ok else None
    return _INV[key]


def crc_init(packet: bytes):
    """(init, bits) that makes this OTA4 (8 B, CRC-14) / OTA8 (13 B, CRC-16) packet's CRC pass, or None."""
    p = bytes(packet)
    if len(p) == 8:
        data, rx, bits = bytes([p[0] & 3]) + p[1:7], ((p[0] >> 2) << 8) | p[7], 14
    elif len(p) == 13:
        data, rx, bits = p[:11], p[11] | (p[12] << 8), 16
    else:
        return None
    inv = _inverse(len(data), bits)
    if inv is None:
        return None
    t = rx ^ crc(data, 0, bits)                        # = L(init), L linear
    init = 0
    for i, row in enumerate(inv):
        init |= (bin(row & t).count("1") & 1) << i
    return init, bits


def link_check(packets, interval_us):
    """packets: [(t_us, init, bits)] FEC-clean candidates of one air mode. Returns the largest group sharing one CRC
    seed whose nonces walk with the slot count -- dict(members (indices), high, uid5_xor_nonce0 (low byte at the
    first member), nonce_offsets) -- when its members fill >= LINK_MIN_PACKETS distinct slots, else None. Copies of
    one packet in one slot (seen on other carriers at the same time, survey 2026-12-08) count once: they are one
    transmission and cannot verify one another."""
    best, best_n = None, 0
    by_high = {}
    for i, (t, init, bits) in enumerate(packets):
        by_high.setdefault((bits, init >> 8), []).append(i)
    for (bits, high), idx in by_high.items():
        if len(idx) < LINK_MIN_PACKETS:
            continue
        t0 = min(packets[i][0] for i in idx)
        d = np.array([round((packets[i][0] - t0) / interval_us) for i in idx])
        lo = np.array([packets[i][1] & 0xFF for i in idx])
        u5 = np.arange(256)[:, None]
        n0 = ((lo[None, :] ^ u5) - d[None, :]) % 256            # each packet's implied first nonce, per UID5 guess
        for row in range(256):
            vals = np.unique(n0[row])
            cnt = [len(set(d[n0[row] == v].tolist())) for v in vals]     # distinct slots per implied first nonce
            k = int(np.argmax(cnt))
            if cnt[k] >= LINK_MIN_PACKETS and cnt[k] > best_n:
                mem = [idx[j] for j in range(len(idx)) if n0[row, j] == vals[k]]
                best, best_n = dict(members=mem, high=int(high), bits=int(bits),
                                    nonce_offsets=[int(d[j]) for j in range(len(idx)) if n0[row, j] == vals[k]]), cnt[k]
    return best


# ---------------------------------------------------------------- control vs telemetry: the slot schedule
# (research/drone_transmitters/23_control_vs_telemetry.md Part A, from tx_main timerCallback / TXdoneISR and rx_main
# HWtimerCallbackTock / HandleSendDataDl): every interval both radios advance the slot nonce N; the receiver
# (aircraft) transmits only in slots with N % TlmDenom == 0 and the handset is silent in exactly those slots.
# TlmDenom 1 = no telemetry. The SYNC packet carries N and the ratio code (newTlmRatio - TLM_RATIO_NO_TLM).
TLM_DENOMS = (1, 2, 4, 8, 16, 32, 64, 128)


def tlm_denom(code: int) -> int:
    """SYNC tlm_ratio_code -> TlmDenom (common.cpp TLMratioEnumToValue): 0 = no telemetry (1), k -> 2^(8-k)."""
    return 1 if code <= 0 else 1 << (8 - code)


# UID5 bit 0 from the LoRa IQ polarity, per air mode (bench 2026-12-08, research file 24). Firmware: both radios
# invert IQ when UID[5] & 1 (tx_main / rx_main SetRFLinkRate); the LR1121 never inverts on 900 MHz. Measured: on the
# LR1121 2.4 GHz side our iq_inverted == True <=> UID5 bit 0 = 0 (34 / 34 dual-band 150 Hz links whose nonce walk
# fixes the bit). SX1280 (bench 2026-12-21, 2420 MHz captures, 100 Hz full-res OTA8): the same sign -- all 38 receiver
# DATA packets sit in slots whose CRC-seed low bits are 00, so UID5 bits 1:0 = 00, and every packet is iq_inverted.
# The SX1280 driver applies InvertIQ identically at every LoRa rate (SetPacketParamsLoRa), so all its 2.4 GHz LoRa
# modes share it. Only UID5 bit 0 = 0 was seen on air (one binding); bit 0 = 1 follows from the firmware symmetry.
UID5_BIT0_WHEN_INVERTED = {"dual_150hz_2g4": 0, "2g4_500hz": 0, "2g4_250hz": 0, "2g4_150hz": 0, "2g4_100hz_8ch": 0,
                           "2g4_50hz": 0, "2g4_333hz_8ch": 0}


def uid5_bit0(mode, iq_inverted):
    """UID5 bit 0 of an ExpressLRS link from its IQ polarity, or None when the mode's sign is not measured."""
    b = UID5_BIT0_WHEN_INVERTED.get(mode)
    if b is None or iq_inverted is None:
        return None
    return b if iq_inverted else 1 - b


def link_stats_shaped(p: bytes) -> bool:
    """Can an OTA4 type-0 packet be downlink link statistics? uplink LQ <= 100 % and SNR (quarter dB, int8) within
    -80..60 (-20..+15 dB, the LoRa demodulation range). Bench 2026-12-08 (dual-band 150 Hz): RC data in odd
    slots (control by the schedule) fails 82 / 82 (its 5th byte holds channel bits); verified link statistics pass
    26 / 26. A plausibility test, not a protocol invariant: unusual stick positions could pass."""
    snr = p[5] - 256 if p[5] > 127 else p[5]
    return (p[4] & 0x7F) <= 100 and -80 <= snr <= 60


def single_role(p: bytes, init: int, bit0: int):
    """Role of ONE FEC-clean OTA4 / OTA8 packet (research file 24): its slot nonce parity is (seed low byte ^ UID5) & 1.
    - odd slot: control -- the receiver transmits only in slots N % TlmDenom == 0, TlmDenom a power of 2 (or 1 =
      no telemetry), never in an odd one;
    - even slot: the receiver's slot at TLM 1:2, but the handset's too at sparser ratios (ExpressLRS changes the
      ratio while running), so the packet's content decides: link statistics or a data chunk -> telemetry, RC data
      -> control. A data chunk from the handset (MSP burst) is possible: none in 57 bench chunks (all in even slots,
      carrier ppm = the receiver's). OTA8 (bench 2026-12-21): 38 / 38 data packets in the receiver's slots.
    - OTA8 type 0 in an even slot: RC data and link statistics cannot be told apart from one packet (the RC bytes
      read as plausible link statistics too: bench RC packets give LQ 71, SNR 7.5 dB), so the role is "unknown".
    Returns (role, basis) or None (SYNC / unknown type)."""
    typ = p[0] & 3
    if typ in (2, 3):
        return None
    if (init ^ bit0) & 1:
        return "control", ("odd slot (CRC seed ^ UID5 bit 0 from the IQ polarity): the receiver never transmits in "
                           "an odd slot")
    if typ == 1:
        return "telemetry", ("data chunk in an even slot: the receiver's telemetry slot (a handset data burst "
                             "would also fit; none seen on the bench)")
    if len(p) == 13:
        return "unknown", ("type 0 in an even slot: RC data from the handset (telemetry ratio sparser than 1:2) or "
                           "link statistics from the receiver; one OTA8 packet cannot tell them apart")
    if link_stats_shaped(p):
        return "telemetry", "link statistics (LQ <= 100 %, SNR in range) in an even slot: only the receiver sends them"
    return "control", "RC data in an even slot: the handset (telemetry ratio sparser than 1:2)"


def slot_roles(lo, offsets, groups, bit0=None):
    """Roles of link-verified packets without a SYNC packet. lo: low byte of each packet's CRC seed (UID5 ^ N);
    offsets: slot offsets (N - N_first); groups: oscillator group per packet (0 / 1) or None when unknown; bit0:
    UID5 bit 0 when the IQ polarity gives it (uid5_bit0), else None.
    Every UID5 whose XOR keeps the offsets, and every TlmDenom, is a hypothesis; it survives when each oscillator
    group holds one role and two groups hold different roles (one link = one handset + one receiver).
    Returns (roles, denoms): per packet "telemetry" / "control" when every surviving hypothesis agrees, else
    "unknown"; denoms = the TlmDenom values of the surviving hypotheses."""
    n = len(lo)
    sols = {}                                            # role tuple -> TlmDenoms
    use_groups = all(g is not None for g in groups)
    for u5 in range(256):
        if bit0 is not None and (u5 & 1) != bit0:
            continue
        nn = [l ^ u5 for l in lo]
        if any((nn[i] - nn[0]) % 256 != (offsets[i] - offsets[0]) % 256 for i in range(n)):
            continue
        for den in TLM_DENOMS:
            r = tuple(den != 1 and x % den == 0 for x in nn)
            if use_groups:
                by = {}
                for g, t in zip(groups, r):
                    by.setdefault(g, set()).add(t)
                if any(len(v) > 1 for v in by.values()) or (len(by) == 2 and len(set().union(*by.values())) < 2):
                    continue
            sols.setdefault(r, set()).add(den)
    if not sols:
        return ["unknown"] * n, []
    roles = []
    for i in range(n):
        v = {s[i] for s in sols}
        roles.append(("telemetry" if True in v else "control") if len(v) == 1 else "unknown")
    return roles, sorted(set().union(*sols.values()))


def sync_match(init: int, bits: int, sync: dict, ver: int, slot: int) -> bool:
    """Does a non-SYNC packet's CRC seed equal the one the SYNC packet's UID and slot nonce predict?"""
    want = (((sync["uid4"] << 8) | sync["uid5"]) ^ (ver << 8) ^ (slot & 0xFF)) & ((1 << bits) - 1)
    return init == want


def ota4_fields(p: bytes, uplink: bool):
    """Fields of a verified OTA4 packet (OTA.h layout). uplink = sent by the transmitter (handset module): type 0 is
    RC data (4 x 10-bit channels + switch byte with the arm bit), type 1 data (MSP / CRSF chunk). Downlink (receiver
    telemetry): type 0 link statistics, type 1 data. Channel microseconds: 10-bit value -> CRSF 172..1811 -> us."""
    typ = p[0] & 3
    if typ == 0 and uplink:
        v = int.from_bytes(p[1:6], "little")
        ch = [(v >> (10 * i)) & 0x3FF for i in range(4)]
        us = [round((172 + c * (1811 - 172) / 1023 - 992) * 5 / 8 + 1500) for c in ch]
        return dict(kind="RC data", channels_10bit=ch, channels_us=us, switches=p[6] & 0x7F, armed=bool(p[6] >> 7))
    if typ == 0:
        snr = p[5] - 256 if p[5] > 127 else p[5]
        return dict(kind="link statistics", package_index=p[1] & 0x7F, stubborn_ack=p[1] >> 7,
                    uplink_rssi1_dbm=-(p[2] & 0x7F), antenna=p[2] >> 7, uplink_rssi2_dbm=-(p[3] & 0x7F),
                    model_match=bool(p[3] >> 7), uplink_lq=p[4] & 0x7F, true_diversity=bool(p[4] >> 7),
                    snr_raw=snr, payload_hex=p[6:7].hex())
    if typ == 1:
        return dict(kind="data", package_index=p[1] & 0x7F, stubborn_ack=p[1] >> 7, payload_hex=p[2:7].hex())
    return dict(kind=PACKET_TYPES[typ])


def _us_crsf(v11):
    """CRSF 11-bit channel value -> microseconds (172..1811 -> 988..2012 us)."""
    return round((v11 - 992) * 5 / 8 + 1500)


def ota8_fields(p: bytes, uplink: bool):
    """Fields of an OTA8 (13-byte, full-resolution) packet (OTA.h OTA_Packet8_s). Byte 0: type (bits 1:0), then for
    RC data stubbornAck (bit 2), uplinkPower (bits 5:3, CRSF power level - 1), isHighAux (bit 6), isArmed (bit 7) and
    two blocks of 4 x 10-bit channels (the 11-bit CRSF value halved, OTA.cpp Decimate11to10_Div2): low block CH1-4
    and high block CH5-8 (isHighAux 0), or in 12-channel mode CH1-4 and CH9-12, in 16-channel mode CH9-12 and
    CH13-16 (isHighAux 1; the switch mode is not on air). Data / link statistics: stubbornAck (bit 2), packageIndex
    (bits 7:3); link statistics then hold uplink RSSI 1 / 2, LQ and SNR (bytes 1-4) and 6 data bytes."""
    typ = p[0] & 3
    if typ == 0 and uplink:
        lo, hi = int.from_bytes(p[1:6], "little"), int.from_bytes(p[6:11], "little")
        blk = lambda v: [(v >> (10 * i)) & 0x3FF for i in range(4)]
        return dict(kind="RC data", stubborn_ack=(p[0] >> 2) & 1, uplink_power_level=((p[0] >> 3) & 7) + 1,
                    is_high_aux=bool((p[0] >> 6) & 1), armed=bool(p[0] >> 7),
                    channels_10bit_low=blk(lo), channels_10bit_high=blk(hi),
                    channels_us_low=[_us_crsf(2 * c) for c in blk(lo)],
                    channels_us_high=[_us_crsf(2 * c) for c in blk(hi)],
                    channel_blocks=("CH1-4 + CH5-8" if not (p[0] >> 6) & 1 else
                                    "CH1-4 + CH9-12 (12-channel mode) or CH9-12 + CH13-16 (16-channel mode)"))
    if typ == 0:
        snr = p[4] - 256 if p[4] > 127 else p[4]
        return dict(kind="link statistics", package_index=p[0] >> 3, stubborn_ack=(p[0] >> 2) & 1,
                    uplink_rssi1_dbm=-(p[1] & 0x7F), antenna=p[1] >> 7, uplink_rssi2_dbm=-(p[2] & 0x7F),
                    model_match=bool(p[2] >> 7), uplink_lq=p[3] & 0x7F, true_diversity=bool(p[3] >> 7),
                    snr_raw=snr, payload_hex=p[5:11].hex())
    if typ == 1:
        return dict(kind="data", package_index=p[0] >> 3, stubborn_ack=(p[0] >> 2) & 1, payload_hex=p[1:11].hex())
    return dict(kind=PACKET_TYPES[typ])


def ota_fields(p: bytes, uplink: bool):
    """ota4_fields / ota8_fields by the packet length."""
    return ota8_fields(p, uplink) if len(p) == 13 else ota4_fields(p, uplink)


def build_packet8(body10: bytes, typ: int, uid, nonce: int, ver=4, byte0_high=0) -> bytes:
    """Encoder for tests: an OTA8 non-SYNC packet (type 0 / 1; byte0_high = byte 0 bits 7:2) as the radios build it."""
    init = (((uid[4] << 8) | uid[5]) ^ (ver << 8) ^ (nonce & 0xFF))
    pkt = bytes([(typ & 3) | ((byte0_high & 0x3F) << 2)]) + bytes(body10)
    c = crc(pkt, init, 16)
    return pkt + bytes([c & 0xFF, c >> 8])


def build_packet(body6: bytes, typ: int, uid, nonce: int, ver=4) -> bytes:
    """Encoder for tests: an OTA4 non-SYNC packet (type 0 / 1) as the radios build it."""
    init = (((uid[4] << 8) | uid[5]) ^ (ver << 8) ^ (nonce & 0xFF))
    c = crc(bytes([typ & 3]) + bytes(body6), init, 14)
    return bytes([(typ & 3) | ((c >> 8) << 2)]) + bytes(body6) + bytes([c & 0xFF])


# ---------------------------------------------------------------- data streams (stubborn sender) and CRSF frames
# research/drone_transmitters/23_control_vs_telemetry.md Part B §2-3.c (ExpressLRS stubborn_sender / receiver,
# RXOTAConnector / TXOTAConnector, CRSFRouter; TBS CRSF spec). A message is split into chunks: the first has package
# index 1, the next 2, 3 ...; the last chunk of a multi-chunk message has index 0 (it may carry data); a one-chunk
# message goes as index 1 then a blank index 0; index = max is a resync; a chunk repeats until acknowledged (same
# index and bytes = retransmission). The rejoined buffer holds whole CRSF frames (sync byte .. CRC).
OTA4_MAX_INDEX = {"telemetry": 127, "control": 14}        # downlink 255 >> 1; uplink ELRS_MSP_MAX_PACKAGES = 65 / 5 + 1


def ota4_chunk(p: bytes, role: str):
    """(package_index, data bytes) of a verified OTA4 packet that carries stream data, else None (RC data, SYNC).
    Downlink link statistics carry 1 data byte (p[6]), DATA packets 5 (p[2:7]) in both directions."""
    typ = p[0] & 3
    if typ == 1:
        return p[1] & 0x7F, bytes(p[2:7])
    if typ == 0 and role == "telemetry":
        return p[1] & 0x7F, bytes(p[6:7])
    return None


def reassemble(chunks, max_index: int):
    """Rejoin one direction's chunks [(slot_offset, package_index, data)] in slot order, as the stubborn receiver
    does. Returns messages: dict(slot_offsets, indices, data (bytes), complete). A message starts only at index 1
    (an index-0 chunk or a mid-message index without its start is not data we can place); a gap in the index
    sequence ends the message as incomplete; repeats of the last chunk are dropped."""
    out, cur, last = [], None, None

    def close(complete):
        if cur is not None:
            out.append(dict(slot_offsets=cur["s"], indices=cur["i"], data=bytes(cur["d"]), complete=complete))
    for off, idx, data in chunks:
        if (idx, data) == last:
            continue
        last = (idx, data)
        if idx == max_index:
            close(False)
            cur = None
        elif idx == 1:
            close(False)
            cur = dict(s=[off], i=[1], d=bytearray(data))
        elif cur is None:
            continue
        elif idx == 0:
            cur["s"].append(off)
            cur["i"].append(0)
            cur["d"] += data
            close(True)
            cur = None
        elif idx == cur["i"][-1] + 1:
            cur["s"].append(off)
            cur["i"].append(idx)
            cur["d"] += data
        else:
            close(False)
            cur = None
    close(False)
    return out


# MAVLink link mode (ExpressLRS 3.5+, tx_main.cpp / rx_main.cpp): each stream message is [head, count, raw MAVLink
# bytes]; the handset side sends head MSP_ELRS_MAVLINK_TLM 0xFD, the receiver CRSF_ADDRESS_USB 0x12. The raw bytes
# are the serial stream, so a MAVLink frame may span messages: consecutive messages are joined before scanning and
# only frames whose own CRC (X.25 + CRC_EXTRA) passes are kept.
MAVLINK_HEAD = {0xFD: "control", 0x12: "telemetry"}
MAVLINK_MSG_MAX = 62                                       # CRSF_PAYLOAD_SIZE_MAX + 2


def mavlink_payload(data: bytes):
    """(direction of the head, raw bytes, whole) of a rejoined MAVLink-mode message, or None."""
    if len(data) < 3 or data[0] not in MAVLINK_HEAD or not 1 <= data[1] <= MAVLINK_MSG_MAX - 2:
        return None
    raw = bytes(data[2:2 + data[1]])
    return MAVLINK_HEAD[data[0]], raw, len(raw) == data[1]


def mavlink_from_messages(msgs, role: str):
    """MAVLink frames of one direction's rejoined messages (reassemble output) in MAVLink mode, or None when no
    message has the MAVLink head. Runs of whole consecutive messages are joined; each CRC-valid frame keeps its own
    direction (core.mavlink) and whether it agrees with the slot role."""
    from spectrum_intel.core import mavlink as MAV
    runs, cur, heads = [], bytearray(), []
    for m in msgs:
        p = mavlink_payload(m["data"])
        if p is None:
            if cur:
                runs.append(bytes(cur))
            cur = bytearray()
            continue
        heads.append(p[0])
        cur += p[1]
        if not (p[2] and m.get("complete")):
            runs.append(bytes(cur))
            cur = bytearray()
    if cur:
        runs.append(bytes(cur))
    if not heads:
        return None
    frames = [f for r in runs for f in MAV.scan(r) if f.get("crc_ok")]
    for f in frames:
        if f.get("role") not in (None, "unknown"):
            f["agrees_with_slot_role"] = f["role"] == role
    out = dict(messages=len(heads), head_direction=heads[0], head_agrees_with_slot_role=all(h == role for h in heads),
               bytes=sum(len(r) for r in runs), mavlink_frames=frames)
    if frames:
        out["mavlink"] = MAV.summary(frames)
    return out


# CRSF addresses and frame types (TBS crsf.md, ExpressLRS crsf_protocol.h)
CRSF_ADDRESSES = {0x00: "broadcast", 0xC8: "flight controller", 0xEA: "handset", 0xEC: "receiver",
                  0xEE: "transmitter module", 0xC0: "current sensor", 0xC2: "GPS", 0xCE: "VTX", 0x80: "OSD",
                  0xEF: "ELRS Lua"}
CRSF_TYPES = {0x02: "GPS", 0x03: "GPS time", 0x06: "GPS extended", 0x07: "vario", 0x08: "battery",
              0x09: "baro altitude", 0x0A: "airspeed", 0x0B: "heartbeat", 0x0C: "RPM", 0x0D: "temperature",
              0x0E: "cells", 0x14: "link statistics", 0x16: "RC channels packed", 0x1C: "link statistics RX",
              0x1D: "link statistics TX", 0x1E: "attitude", 0x21: "flight mode", 0x23: "GPS home",
              0x28: "device ping", 0x29: "device info", 0x2B: "parameter entry", 0x2C: "parameter read",
              0x2D: "parameter write", 0x32: "direct command", 0x7A: "MSP request", 0x7B: "MSP response",
              0x7C: "MSP write"}
# direction by type (research Part B §2.4): spec-stated aircraft -> ground, and sensor data by semantics
CRSF_TLM_SPEC = (0x02, 0x0C, 0x23)
CRSF_TLM_SENSOR = (0x03, 0x06, 0x07, 0x08, 0x09, 0x0A, 0x0E, 0x1E, 0x21)
CRSF_UPLINK_DEST = (0xEC, 0xC8)                           # TXOTAConnector: reachable through the handset's air link
CRSF_DOWNLINK_DEST = (0xEA, 0xEE)                         # RXOTAConnector


def _crc8_d5(b: bytes) -> int:
    c = 0
    for x in b:
        c ^= x
        for _ in range(8):
            c = ((c << 1) ^ 0xD5) & 0xFF if c & 0x80 else (c << 1) & 0xFF
    return c


def crsf_role(typ: int, dest):
    """(role, certainty, basis) of one CRSF frame from its type / destination (research Part B §2.4)."""
    if typ >= 0x28 and dest is not None:
        if dest in CRSF_UPLINK_DEST:
            return "control", "certain", f"extended frame to 0x{dest:02X}: ELRS routes it only over the uplink"
        if dest in CRSF_DOWNLINK_DEST:
            return "telemetry", "certain", f"extended frame to 0x{dest:02X}: ELRS routes it only over the downlink"
        return "unknown", "unknown", f"extended frame to 0x{dest:02X}: either direction"
    if typ in CRSF_TLM_SPEC:
        return "telemetry", "certain", "the CRSF spec says this type goes from the craft to the ground"
    if typ in CRSF_TLM_SENSOR:
        return "telemetry", "high", "aircraft sensor data (direction from what it measures; not stated in the spec)"
    return "unknown", "unknown", "this frame type goes either way or is not sent over the air"


def _be(b, signed=False):
    return int.from_bytes(b, "big", signed=signed)


def crsf_fields(typ: int, pl: bytes, plen: int):
    """Decoded fields of the payload bytes present (pl, of plen in the whole frame): only the layouts the research
    confirmed (GPS 0x02 / GPS home 0x23 lat-lon, baro altitude 0x09). Fields whose bytes are missing are left out."""
    f = {}
    if typ == 0x02:
        if len(pl) >= 4:
            f["latitude_deg"] = _be(pl[0:4], True) / 1e7
        if len(pl) >= 8:
            f["longitude_deg"] = _be(pl[4:8], True) / 1e7
        if len(pl) >= 10:
            f["groundspeed_kmh"] = _be(pl[8:10]) / 10
        if len(pl) >= 12:
            f["heading_deg"] = _be(pl[10:12]) / 100
        if len(pl) >= 14:
            f["altitude_m"] = _be(pl[12:14]) - 1000
        if len(pl) >= 15:
            f["satellites"] = pl[14]
    elif typ == 0x09:
        if len(pl) >= 2:
            v = _be(pl[0:2])
            f["altitude_m"] = round((v & 0x7FFF) if v & 0x8000 else (v - 10000) / 10, 1)
        if plen == 3 and len(pl) >= 3:                    # spec: int8 log-packed vertical speed
            f["vertical_speed_packed"] = _be(pl[2:3], True)
        elif plen == 4 and len(pl) >= 4:                  # ExpressLRS: int16 cm/s
            f["vertical_speed_cm_s"] = _be(pl[2:4], True)
    return f


def crsf_frames(buf: bytes):
    """CRSF frames at the start of a rejoined stream buffer. A frame: sync (an address), len (2..62), type, payload,
    CRC-8 (poly 0xD5 over type .. payload). A frame cut by the end of the buffer is reported with the bytes present
    (crc_ok None); the next frame is read only after a whole frame whose CRC passes."""
    out, i = [], 0
    while i + 2 <= len(buf) and buf[i] in CRSF_ADDRESSES and 2 <= buf[i + 1] <= 62:
        ln = buf[i + 1]
        fr = buf[i:i + ln + 2]
        whole = len(fr) == ln + 2
        d = dict(sync=f"0x{buf[i]:02X}", length=ln, bytes_present=len(fr), bytes_total=ln + 2,
                 crc_ok=(_crc8_d5(fr[2:-1]) == fr[-1]) if whole else None, frame_hex=fr.hex())
        if len(fr) >= 3:
            typ = fr[2]
            ext = typ >= 0x28
            dest = fr[3] if ext and len(fr) >= 4 else None
            d.update(type=f"0x{typ:02X}", type_name=CRSF_TYPES.get(typ, "unknown"))
            if ext:
                d.update(dest=(None if dest is None else f"0x{dest:02X}"),
                         origin=(f"0x{fr[4]:02X}" if len(fr) >= 5 else None))
            if d["crc_ok"] is not False:
                ro, cert, basis = crsf_role(typ, dest)
                d.update(role=ro, role_certainty=cert, role_basis=basis)
                p0 = 5 if ext else 3
                f = crsf_fields(typ, fr[p0:(len(fr) if not whole else -1)], ln - (p0 - 1))
                if f:
                    d["fields"] = f
        out.append(d)
        if not whole or not d["crc_ok"]:
            break
        i += ln + 2
    return out
