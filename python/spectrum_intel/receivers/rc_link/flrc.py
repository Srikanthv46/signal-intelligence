"""Semtech FLRC links at 1.3 Mb/s (SX1280 / SX1281-class radios, FLRC_BR_1_300_BW_1_2): GMSK h ~0.5 bursts at 2.4 GHz.

On air (SX1280 datasheet section 7.3, research/drone_transmitters/07_elrs_details.md section 1): an alternating
0xAA preamble, the modem's fixed preamble end and a 32-bit sync word, then a fixed- or variable-length payload and a
CRC-32 with the FLRC polynomial 0xF4ACFB13 (MSB first). Whitening cannot be enabled in FLRC. The CRC seed is a
register (CrcInit), so it is product-specific, and a link may use several.

A packet is therefore checked with the other packets of its link (same first 32 bits after the preamble), as for
ESB (esb.py): CRC(m, I) = CRC0(m) ^ T_E(I) for a message m of E bits, so K = CRC0(m[:E]) ^ m[E:E+32] equals T_E(I) for
every valid packet that uses seed I. At the true span E all packets with one seed share K; at a wrong E every packet
gets an independent K (2^-32 per pair). Unlike ESB, a link may use more than one seed (bench: two per direction), so
the score of a span is the number of distinct packets whose K is shared by another distinct packet. The best span
is the shortest with the top score whose seeds are unchanged at E + 1 (a constant bit after the CRC keeps K's class
structure, one bit short does not keep the seeds).

Bench 2026-12-15 (testdata/live/LIVE_FLRC_1M3_2440MHz, bench/flrc_1m3): a two-way TDD FHSS link, 4.90 ms dwells of
one 34-byte packet (sync 0x43EE2248 counted from the preamble's end) and four 129-byte packets (sync 0x43EE2A48)
every 1.057 ms; CRC span 1068 / 308 bits, two seeds per direction; 20 of 20 packets pass. Depends on numpy only.
"""
from __future__ import annotations

import numpy as np

from . import esb as ESB

RATE = 1.3e6               # bit/s (FLRC_BR_1_300_BW_1_2)
HALF_BW = 1.0e6            # slice half-width: GMSK 1.3 Mb/s (99 % bandwidth ~1.4 MHz) + carrier offset
OUT_FS = 13e6              # 10 samples per bit
MIN_PREAMBLE = 16          # alternating bits (the bench link sends 32)
PREAMBLE_START = 128       # ... starting within the first 128 bits of the burst (PA ramp before the preamble)
SYNC_BITS = 32             # packets of one node share their first 32 bits after the preamble
CRC_POLY = 0xF4ACFB13      # Semtech FLRC CRC-32 (datasheet table 14-39)
MIN_SPAN = 48              # CRC span >= sync word + 2 bytes
MIN_AFTER = MIN_SPAN + 32 + 16
MIN_VERIFIED = 2           # distinct packets sharing one (E, K): chance ~ n_E * pairs / 2^32
LINK_SYNC_BITS = 2         # nodes whose sync words differ in <= 2 bits are the two ends of one link
# rate-gated: bursts measured at 1.2-1.4 Mbaud in the 2.4 GHz band, 0.6-3 MHz wide, 80 us .. 2 ms
BAND = (2370e6, 2520e6)
RATE_RANGE = (1.2e6, 1.4e6)
US_RANGE = (80.0, 2000.0)
BW_RANGE = (0.6e6, 3.0e6)
MARGIN_US = 50.0
NOISE_WIN_US = 2000.0      # dwell re-cut (detector._flrc_dwell): noise from +-2 ms outside the box
DWELL_SNR = 4.0            # ... runs above 6 dB over the noise (the other node's packets are 6-8 dB weaker)
PROTOCOL = "Semtech FLRC 1.3 Mb/s"
CRC_NAME = "CRC-32 0xF4ACFB13 (Semtech FLRC)"


def slice_packet(y, ofs):
    """Bits after the 0xAA preamble (python esb.slice_packet at 1.3 Mb/s, the preamble's last bit dropped), or None."""
    d = ESB.slice_packet(y, ofs, rate=RATE, min_preamble=MIN_PREAMBLE, preamble_start=PREAMBLE_START,
                         min_after=MIN_AFTER)
    if d is None:
        return None
    d["bits"] = d["bits"][1:]
    d["preamble_bits"] += 1
    return d


def _crc0_prefix(bits):
    """out[k] = CRC-32 (0xF4ACFB13) register, init 0, after bits[:k]."""
    out = np.zeros(len(bits) + 1, np.int64)
    c = 0
    for k, bt in enumerate(bits):
        fb = ((c >> 31) & 1) ^ int(bt)
        c = ((c << 1) & 0xFFFFFFFF) ^ (CRC_POLY if fb else 0)
        out[k + 1] = c
    return out


def _field32(bits):
    """out[k] = the 32 bits starting at k, MSB first (k <= len - 32)."""
    n = len(bits) - 31
    out = np.zeros(max(n, 0), np.int64)
    for j in range(32):
        out += bits[j:j + n].astype(np.int64) << (31 - j)
    return out


def _unstep(c, n):
    """n inverse zero-input register steps (the poly's x^0 term makes a step invertible)."""
    for _ in range(n):
        c = (((c ^ CRC_POLY) >> 1) | 0x80000000) if c & 1 else c >> 1
    return c


def _classes(frames, idx, pre, fld, E):
    """{K: distinct packet contents} at span E."""
    seen = {}
    for i in idx:
        f = frames[i]
        if len(f) < E + 32:
            continue
        seen.setdefault(int(pre[i][E] ^ fld[i][E]), set()).add(f[:E + 32].tobytes())
    return seen


def _score(seen):
    return sum(len(s) for s in seen.values() if len(s) >= MIN_VERIFIED)


def _inits(seen, E):
    return {_unstep(K, E) for K, s in seen.items() if len(s) >= MIN_VERIFIED}


def _span(frames, idx):
    """(E, {K: contents}) of the best CRC span of one node's packets, or None."""
    pre = {i: _crc0_prefix(frames[i]) for i in idx}
    fld = {i: _field32(frames[i]) for i in idx}
    n_max = max(len(frames[i]) for i in idx)
    scores = {}
    for E in range(MIN_SPAN, n_max - 31):
        seen = _classes(frames, idx, pre, fld, E)
        scores[E] = (_score(seen), seen)
    if not scores:
        return None
    top = max(s for s, _ in scores.values())
    if top < MIN_VERIFIED:
        return None
    cands = [E for E in sorted(scores) if scores[E][0] == top]
    for E in cands:                                     # seeds unchanged one bit further: not one bit short
        nxt = scores.get(E + 1)
        if nxt and nxt[0] == top and _inits(nxt[1], E + 1) == _inits(scores[E][1], E):
            return E, scores[E][1], pre, fld
    E = cands[0]
    return E, scores[E][1], pre, fld


def _hamming32(a, b):
    return bin(int(a, 16) ^ int(b, 16)).count("1")


def verify_links(frames, starts_us, f_carriers):
    """frames: bit arrays (slice_packet()["bits"]), starts_us their burst starts, f_carriers their carriers (Hz).
    Returns one dict per frame: crc_ok, sync_hex (first 32 bits after the preamble, one per node), the node's packet
    period, for a node whose CRC was found the span / seed / frame / CRC fields, and the link summary (nodes whose sync
    words differ in <= LINK_SYNC_BITS bits: the two directions of one TDD link)."""
    out = [dict(protocol=PROTOCOL, crc_ok=False, sync_hex=ESB._hex(f[:SYNC_BITS])) for f in frames]
    groups = {}
    for i, o in enumerate(out):
        groups.setdefault(o["sync_hex"], []).append(i)
    nodes = {}
    for sh, idx in groups.items():
        node = dict(sync_hex=sh, packets=len(idx), packets_crc_ok=0,
                    packet_period_us=ESB.frame_period_us([starts_us[i] for i in idx]))
        nodes[sh] = node
        if len(idx) >= MIN_VERIFIED:
            sp = _span(frames, idx)
            if sp is not None:
                E, seen, pre, fld = sp
                good = {K for K, s in seen.items() if len(s) >= MIN_VERIFIED}
                ok_idx = [i for i in idx if len(frames[i]) >= E + 32 and int(pre[i][E] ^ fld[i][E]) in good]
                node.update(packets_crc_ok=len(ok_idx), crc=CRC_NAME, crc_span_bits=E,
                            crc_inits=sorted(f"{_unstep(K, E):08X}" for K in good))
                for i in idx:
                    f = frames[i]
                    K = int(pre[i][E] ^ fld[i][E]) if len(f) >= E + 32 else None
                    ok = K in good
                    out[i].update(crc_ok=ok, crc=CRC_NAME, crc_span_bits=E, link_packets_crc_ok=len(ok_idx))
                    if ok:
                        out[i].update(crc_init_hex=f"{_unstep(K, E):08X}", frame_hex=ESB._hex(f[:E]),
                                      crc_hex=f"{int(fld[i][E]):08X}")
        for i in idx:
            if node["packet_period_us"] is not None:
                out[i]["node_packet_period_us"] = node["packet_period_us"]
    # links: nodes within LINK_SYNC_BITS of each other (union by first member)
    order = sorted(nodes, key=lambda sh: min(starts_us[i] for i in groups[sh]))
    link_of = {}
    for sh in order:
        host = next((h for h in link_of.values() if _hamming32(h, sh) <= LINK_SYNC_BITS), None)
        link_of[sh] = host or sh
    links = {}
    for sh, host in link_of.items():
        links.setdefault(host, []).append(sh)
    for host, members in links.items():
        idx = sorted((i for sh in members for i in groups[sh]), key=lambda i: starts_us[i])
        chans = []
        for i in idx:                                    # carriers within 0.3 MHz are one channel
            f = f_carriers[i] / 1e6
            if not any(abs(f - c) < 0.3 for c in chans):
                chans.append(f)
        hops = [starts_us[idx[0]]]                       # dwell starts: the first packet on a new channel
        dwell = {idx[0]: 0}
        for a, b in zip(idx[:-1], idx[1:]):
            if abs(f_carriers[a] - f_carriers[b]) >= 0.3e6:
                hops.append(starts_us[b])
            dwell[b] = len(hops) - 1
        for sh in members:                               # packets per dwell: the node's median count per dwell
            per = {}
            for i in groups[sh]:
                per[dwell[i]] = per.get(dwell[i], 0) + 1
            nodes[sh]["packets_per_dwell"] = int(np.median(list(per.values())))
        link = dict(protocol=PROTOCOL, packets=len(idx), packets_crc_ok=sum(out[i]["crc_ok"] for i in idx),
                    channels_mhz=[round(c, 3) for c in chans], dwell_period_us=ESB.frame_period_us(hops),
                    nodes=[nodes[sh] for sh in members])
        for i in idx:
            out[i]["link"] = link
    return out
