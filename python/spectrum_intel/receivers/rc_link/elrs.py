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


def _sync_fields(body, ver):
    """OTA_Sync_s (6 bytes) for OTA version 4 (4.x) or 3 (3.x)."""
    f = dict(fhss_index=body[0], nonce=body[1])
    if ver >= 4:
        b = body[3]
        f.update(rate_enum=body[2], switch_enc_mode=b & 1, tlm_ratio_code=(b >> 1) & 7, gemini_mode=(b >> 4) & 1,
                 ota_protocol=(b >> 5) & 3, uid4=body[4], uid5=body[5])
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
# fixes the bit). Modes whose chip / sign is not measured (SX1280 or LR1121 plain 2.4 GHz rates) are absent.
UID5_BIT0_WHEN_INVERTED = {"dual_150hz_2g4": 0}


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
    """Role of ONE FEC-clean OTA4 packet (research file 24): its slot nonce parity is (seed low byte ^ UID5) & 1.
    - odd slot: control -- the receiver transmits only in slots N % TlmDenom == 0, TlmDenom a power of 2 (or 1 =
      no telemetry), never in an odd one;
    - even slot: the receiver's slot at TLM 1:2, but the handset's too at sparser ratios (ExpressLRS changes the
      ratio while running), so the packet's content decides: link statistics or a data chunk -> telemetry, RC data
      -> control. A data chunk from the handset (MSP burst) is possible: none in 57 bench chunks (all in even slots,
      carrier ppm = the receiver's).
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
