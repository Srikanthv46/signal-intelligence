"""
pelikan.py -- Pelikan RC (A7105; Pelikan Pro / Lite / SCX24, CADET PRO V4) passive identification and decode.

Bench 2026-12-19 (bench/pelikan_2417/FINDINGS.md, testdata/live/LIVE_PELIKAN_2417MHz): four packets of an unknown
2.4 GHz hopper, 7.98 ms apart on 2407 / 2417 MHz, decoded with both checksums passing. The frame format is the one
documented by the DIY-Multiprotocol project (Pelikan_a7105.ino, used as a reference only, nothing copied):

PHY: AMICCOM A7105, 2-FSK 250 kb/s, about +-190 kHz deviation (measured), 2400 + 0.5 ch MHz, 4-byte 0xAA preamble,
32-bit ID code 0x06230623 (MSB first; fixed for Pelikan Pro and SCX24, and for Pelikan Lite while binding), then
fixed-length bytes, no CRC:
- Pro / Lite data (15 bytes): 0x15, TX ID[0], 4 channel low bytes, the four channels' top 2 bits (ch1 in bits 7-6),
  TX ID[1], sum(bytes 0-7), 0x00 (channels 1-4) / 0xAA (channels 5-8), hop index, packet counter, TX ID[2], TX ID[3],
  sum(bytes 0-13). Channels are 10-bit, 153 .. 871 for -100 .. +100 %, centre 512. Packet period 7.98 ms (Pro: the
  hop index advances every 5 packets; Lite: every packet, 18 ms).
- SCX24 data (14 bytes): 0x11, TX ID[0], ch1 (2 bytes), TX ID[1], ch2 (2), ch3 (2), hop, counter, TX ID[2], TX ID[3],
  sum(bytes 0-12); 15.07 ms.
- Bind (10 bytes, on A7105 channel 0x3C): 0x15, 0x04 / 0x65, TX ID[0..3], sub-version, 0x00 / 0xAA, 0x55, sum.
A packet is reported only when the ID code matches (<= 3 bit errors) and every checksum of its format passes. The
transmitter ID, channels, hop index and counter are in the clear. Nothing is transmitted or controlled.
"""
from __future__ import annotations

import numpy as np

from . import sik as SIK

RATE, DEV = 250e3, 190e3
ID_CODE = 0x06230623
ID_MAX_ERR = 3
A7105_F0, A7105_STEP = 2400.000977e6, 0.5e6
BIND_CH = 0x3C
CH_MIN, CH_MID, CH_MAX = 153, 512, 871
MAX_LEN = 15
PERIOD_US = {"pro": 7980, "lite": 18000, "scx24": 15069}


def _sum(b) -> int:
    return sum(b) & 0xFF


def _pct(v: int) -> float:
    return round((v - CH_MID) / (CH_MAX - CH_MID) * 100.0, 1)


def build_packet(tx_id: bytes, channels, upper=False, hop=0, count=0, kind="pro", bind=False) -> bytes:
    """Synthesis / tests: a Pelikan packet as the transmitter fills its FIFO (format in the module docstring)."""
    t = bytes(tx_id)
    if bind:
        p = [0x15, 0x65 if kind == "scx24" else 0x04, *t,
             0x55 if kind == "scx24" else (0x05 if kind == "pro" else 0x03), 0xAA if kind == "scx24" else 0x00, 0x55]
    elif kind == "scx24":
        c = [int(v) for v in channels[:3]]
        p = [0x11, t[0], c[0] >> 9 & 0xFF, c[0] >> 1 & 0xFF, t[1], c[1] >> 9 & 0xFF, c[1] >> 1 & 0xFF,
             c[2] >> 9 & 0xFF, c[2] >> 1 & 0xFF, hop, count, t[2], t[3]]
    else:
        c = [int(v) & 0x3FF for v in channels[:4]]
        top = (c[0] >> 2 & 0xC0) | (c[1] >> 4 & 0x30) | (c[2] >> 6 & 0x0C) | (c[3] >> 8 & 0x03)
        p = [0x15, t[0], *(v & 0xFF for v in c), top, t[1]]
        p += [_sum(p), 0xAA if upper else 0x00, hop, count, t[2], t[3]]
    return bytes(p + [_sum(p)])


def parse(raw: bytes):
    """Fields of the bytes after the ID code when a known format's checksums all pass, else None."""
    if len(raw) >= 15 and raw[0] == 0x15 and raw[8] == _sum(raw[:8]) and raw[14] == _sum(raw[:14]) \
            and raw[9] in (0x00, 0xAA):
        p = raw[:15]
        ch = [p[2 + i] | ((p[6] >> (6 - 2 * i)) & 3) << 8 for i in range(4)]
        first = 5 if p[9] == 0xAA else 1
        return dict(protocol="Pelikan RC (A7105)", variant="Pro / Lite", packet_name="channels",
                    tx_id=bytes((p[1], p[7], p[12], p[13])).hex(), channel_group=f"{first}-{first + 3}",
                    channels={f"ch{first + i}": v for i, v in enumerate(ch)},
                    channels_pct={f"ch{first + i}": _pct(v) for i, v in enumerate(ch)},
                    hop_index=p[10], packet_counter=p[11], packet_hex=p.hex(),
                    checksum="sum(bytes 0-7) and sum(bytes 0-13) ok")
    if len(raw) >= 14 and raw[0] == 0x11 and raw[13] == _sum(raw[:13]):
        p = raw[:14]
        ch = [(p[2] << 9 | p[3] << 1), (p[5] << 9 | p[6] << 1), (p[7] << 9 | p[8] << 1)]
        return dict(protocol="Pelikan RC (A7105)", variant="SCX24", packet_name="channels",
                    tx_id=bytes((p[1], p[4], p[11], p[12])).hex(), channels={f"ch{i + 1}": v & 0xFFFF
                                                                             for i, v in enumerate(ch)},
                    hop_index=p[9], packet_counter=p[10], packet_hex=p.hex(), checksum="sum(bytes 0-12) ok")
    if len(raw) >= 10 and raw[0] == 0x15 and raw[1] in (0x04, 0x65) and raw[8] == 0x55 and raw[9] == _sum(raw[:9]):
        p = raw[:10]
        return dict(protocol="Pelikan RC (A7105)", variant="SCX24" if p[1] == 0x65 else
                    {0x05: "Pro", 0x03: "Lite"}.get(p[6], "Pro / Lite"), packet_name="bind",
                    tx_id=p[2:6].hex(), packet_hex=p.hex(), checksum="sum(bytes 0-8) ok")
    return None


def _find_id(bits):
    """[(pos after the ID code, inverted, bit errors)] with <= ID_MAX_ERR errors after >= 6 of 7 alternating bits."""
    pat = np.array([(ID_CODE >> (31 - i)) & 1 for i in range(32)], np.int8) * 2 - 1
    s = bits.astype(np.int8) * 2 - 1
    if len(s) < 40:
        return []
    c = np.correlate(s, pat, "valid")
    hits = []
    for inv, cc in ((False, c), (True, -c)):
        for p in np.flatnonzero(cc >= 32 - 2 * ID_MAX_ERR):
            if p >= 8 and int(np.sum(np.abs(np.diff(s[p - 8:p])))) >= 2 * 6:
                hits.append((int(p) + 32, inv, int((32 - cc[p]) // 2)))
    return hits


def _bytes(bits) -> bytes:
    n = len(bits) // 8
    return bytes(int("".join(map(str, bits[8 * i:8 * i + 8])), 2) for i in range(n))      # MSB first


def try_decode(y, ofs, f_hz=None):
    """One burst at >= 8 samples/bit centred on the carrier -> dict (checksums passed) or None."""
    for _ph, bits in SIK.demod_bits_mid(y, ofs, RATE):
        for pos, inv, err in sorted(_find_id(bits), key=lambda h: h[2]):
            b = bits[pos:pos + 8 * MAX_LEN]
            if len(b) < 80:
                continue
            d = parse(_bytes(1 - b if inv else b))
            if not d:
                continue
            d.update(id_code=f"0x{ID_CODE:08X}", id_bit_errors=err, polarity_inverted=bool(inv), crc_ok=True,
                     role="control", role_certainty="high",
                     role_basis="channel / bind packet: only the transmitter sends it (the Pelikan link is one-way)")
            if f_hz is not None:
                d["a7105_channel"] = int(round((f_hz - A7105_F0) / A7105_STEP))
            return d
    return None
