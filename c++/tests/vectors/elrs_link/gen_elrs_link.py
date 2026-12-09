#!/usr/bin/env python3
"""Synthetic reference for the ExpressLRS link-level CRC check (rc_link/elrs crc_init / link_check / ota4_fields and
detector._elrs_link; bench 2026-12-08, testdata/live/LIVE_ELRS_DUAL150_915MHz): the bench packets, random packets, and
rc_link detect on a 7.68 MSps capture (fc 915.8 MHz) with three dual-band 150 Hz packets (TX, RX telemetry, TX),
slot_roles cases (research/drone_transmitters/23_control_vs_telemetry.md Part A), and a second capture with a SYNC
packet (TLM 1:4) plus two packets the SYNC verifies (capture_sync.cf32); SX1280 long-interleaving decode cases and a
2.4 GHz dual-band 150 Hz capture (capture_li.cf32).

    nice -n 19 .venv/bin/python -I c++/tests/vectors/elrs_link/gen_elrs_link.py
"""
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[3] / "python"))
from spectrum_intel.receivers.rc_link import detector as D, elrs as E, synth as S   # noqa: E402

UID = bytes([0x9A, 0x01, 0x5C, 0x7E, 0x33, 0xC4])
BENCH = [(9056.4, "4000c2c2e42400fa"), (16743.4, "540002f83f807881"), (22453.6, "3901c8050927121f")]
rng = np.random.default_rng(5)
ref = {"crc_init": [], "fields": [], "link": []}
for k in range(12):
    p = bytes(rng.integers(0, 256, 8 if k < 8 else 13).tolist())
    ref["crc_init"].append(dict(hex=p.hex(), out=list(E.crc_init(p))))
for h in [b[1] for b in BENCH]:
    for up in (True, False):
        ref["fields"].append(dict(hex=h, uplink=up, out=E.ota4_fields(bytes.fromhex(h), up)))
cases = [[(t, *E.crc_init(bytes.fromhex(h))) for t, h in BENCH], [(t, *E.crc_init(bytes.fromhex(h))) for t, h in BENCH[:2]]]
for _ in range(6):
    cases.append([(j * 6666.0 + float(rng.uniform(-300, 300)), *E.crc_init(bytes(rng.integers(0, 256, 8).tolist())))
                  for j in range(3)])
t0, h0 = BENCH[0]                     # copies of one packet in one slot (other carriers) count once
cases.append([(t0 + dt, *E.crc_init(bytes.fromhex(h0))) for dt in (0.0, 30.0, 44.0)])
cases.append([(t, *E.crc_init(bytes.fromhex(h))) for t, h in BENCH] + [(BENCH[1][0] + 40.0, *E.crc_init(
    bytes.fromhex(BENCH[1][1])))])
for pk in cases:
    ref["link"].append(dict(packets=[list(p) for p in pk], out=E.link_check(pk, 6666)))

ref["roles"] = []
lo_b = [E.crc_init(bytes.fromhex(h))[0] & 0xFF for _, h in BENCH]
for lo, off, gr in ((lo_b, [0, 1, 2], [0, 1, 0]), (lo_b, [0, 1, 2], [None] * 3), (lo_b[:2], [0, 1], [0, 0]),
                    ([0xED, 0xEE, 0xEF], [0, 1, 2], [0, 1, 0])):
    ref["roles"].append(dict(lo=lo, off=off, groups=[-1 if g is None else g for g in gr],
                             out=list(E.slot_roles(lo, off, gr))))
for den in (2, 4, 8):
    slots = [37 + k for k in range(2 * den + 1) if (37 + k) % den == 0 or k % 3 == 0]
    lo, off, gr = [(n & 0xFF) ^ 0xC4 for n in slots], [n - slots[0] for n in slots], [int(n % den == 0) for n in slots]
    ref["roles"].append(dict(lo=lo, off=off, groups=gr, out=list(E.slot_roles(lo, off, gr))))
band, sf, bw, cr_den, pre, pl, hop, ival = D.ELRS_LORA["dual_150hz"]
fs, fc = 7.68e6, 915.8e6
x = S.noise_capture(1 << 18, rng)
n0 = 41
pk = [(E.build_packet(bytes([0x00, 0xC2, 0xC2, 0xE4, 0x24, 0x00]), 0, UID, n0), 3.0, 917.3e6),
      (E.build_packet(bytes([0x00, 0x05, 0xF0, 0x50, 0x0A, 0x00]), 0, UID, n0 + 1), 9.5, 917.3e6),
      (E.build_packet(bytes([0x01, 0xC8, 0x05, 0x09, 0x27, 0x12]), 1, UID, n0 + 2), 3.0, 914.3e6)]
bursts = []
for k, (p, ppm, f) in enumerate(pk):
    iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=S.lora_implicit_symbols(p, sf, cr_den - 4), sync_word=0x12,
                          cfo_hz=ppm * 1e-6 * f, fs=fs, rng=rng)
    bursts.append(dict(t0_us=1000 + k * ival + (900 if k == 1 else 0), f_hz=f, iq=iq, bw_hz=bw))
y, _ = S.embed(x, fs, fc, bursts, 15)
y = y.astype(np.complex64)
y.tofile(OUT / "capture.cf32")
em = D.detect(y, fs, fc)
ref["capture"] = dict(fs=fs, fc=fc, decoded=[e.decoded for e in em if (e.decoded or {}).get("crc_basis") == "link"],
                      labels=[e.label for e in em if (e.decoded or {}).get("crc_basis") == "link"])
print(len(ref["capture"]["decoded"]), [d["role"] for d in ref["capture"]["decoded"]])
x = S.noise_capture(1 << 18, rng)
ns = 40
pk = [(E.build_sync(5, ns, 3, 6, UID), 3.0, 917.3e6, 0, 0),
      (E.build_packet(bytes([0x00, 0xC2, 0xC2, 0xE4, 0x24, 0x00]), 0, UID, ns + 1), 3.0, 917.3e6, 1, 0),
      (E.build_packet(bytes([0x00, 0x05, 0xF0, 0x50, 0x0A, 0x00]), 0, UID, ns + 4), 9.5, 914.3e6, 4, 300)]
bursts = []
for p, ppm, f, slot, dt in pk:
    iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=S.lora_implicit_symbols(p, sf, cr_den - 4), sync_word=0x12,
                          cfo_hz=ppm * 1e-6 * f, fs=fs, rng=rng)
    bursts.append(dict(t0_us=600 + slot * ival + dt, f_hz=f, iq=iq, bw_hz=bw))
y, _ = S.embed(x, fs, fc, bursts, 15)
y = y.astype(np.complex64)
y.tofile(OUT / "capture_sync.cf32")
em = D.detect(y, fs, fc)
ref["capture_sync"] = dict(fs=fs, fc=fc, decoded=[e.decoded for e in em if (e.decoded or {}).get("crc_basis") == "link"])
print(len(ref["capture_sync"]["decoded"]), [(d["nonce"], d["role"]) for d in ref["capture_sync"]["decoded"]])
# data streams and CRSF frames (research Part B §2-3.c; elrs.reassemble / crsf_frames)
def crsf(sync, typ, payload, ext=None):
    body = bytes([typ]) + (bytes(ext) if ext else b"") + bytes(payload)
    return bytes([sync, len(body) + 1]) + body + bytes([E._crc8_d5(body)])


gps = crsf(0xC8, 0x02, (127000000).to_bytes(4, "big") + (-774000000).to_bytes(4, "big", signed=True)
           + bytes([0, 100, 0x23, 0x28, 0x03, 0xF2, 9]))
up, dn = crsf(0xC8, 0x2C, [5, 0], ext=(0xEC, 0xEA)), crsf(0xC8, 0x2B, b"\x05\x00abc", ext=(0xEA, 0xEC))
bad = bytearray(up)
bad[-1] ^= 1
bufs = [bytes.fromhex("c805092712"), gps + bytes(3), up + dn, bytes(bad) + dn, crsf(0xC8, 0x2D, [1, 2], ext=(0, 0xEA)),
        crsf(0xC8, 0x09, [0x80, 0x64, 0xFF, 0x9C]), crsf(0xC8, 0x09, [0x27, 0x10, 0xF6]), bytes([0x55, 5, 9]),
        gps[:9], up[:4], crsf(0xEA, 0x08, [1, 2, 3, 4, 5, 6, 7, 8]), crsf(0xC8, 0x23, [0, 0, 0, 1])]
ref["crsf"] = [dict(hex=b.hex(), out=E.crsf_frames(b)) for b in bufs]
ck = [gps[i:i + 5].ljust(5, b"\0") for i in range(0, len(gps), 5)]
z = b"\0" * 5
seqs = [[(0, 0, z), (1, 1, ck[0]), (2, 1, ck[0]), (3, 2, ck[1]), (4, 3, ck[2]), (5, 0, ck[3])],
        [(0, 1, ck[0]), (1, 3, ck[2])], [(0, 2, ck[1]), (1, 0, ck[3])], [(0, 1, ck[0]), (1, 127, z), (2, 0, ck[3])],
        [(0, 1, ck[0]), (1, 0, z), (2, 1, ck[1]), (3, 2, ck[2]), (4, 2, ck[2])]]
ref["reassemble"] = [dict(chunks=[[o, i, d.hex()] for o, i, d in q],
                          out=[dict(m, data=m["data"].hex()) for m in E.reassemble(q, 127)]) for q in seqs]
# SX1280 / LR1121 long interleaving (lora_phy.decode_li, bench 2026-12-08): real 2.4 GHz packets of the dual-band
# 150 Hz link, random round trips per layout, and a 2.4 GHz capture with TX / RX / TX packets (capture_li.cf32)
from spectrum_intel.receivers.rc_link import lora_phy as P   # noqa: E402
li = [dict(vals=v, sf=7, cw=6, n=8) for v in (
    [53, 5, 25, 73, 121, 33, 105, 105, 46, 41, 13, 112, 80, 117, 11, 96],
    [69, 105, 5, 81, 45, 61, 85, 9, 74, 21, 34, 114, 33, 91, 75, 113],
    [73, 105, 125, 77, 45, 61, 69, 9, 74, 17, 34, 126, 96, 75, 75, 49],
    [53, 5, 25, 73, 121, 33, 105, 105, 46, 41, 13, 113, 80, 117, 11, 96])]           # last: one symbol error
for sf, cw, n in ((7, 6, 8), (5, 6, 8), (5, 8, 13), (8, 8, 8), (6, 8, 8), (7, 8, 13)):
    for _ in range(3):
        li.append(dict(vals=S.lora_li_symbols(bytes(rng.integers(0, 256, n).tolist()), sf, cw), sf=sf, cw=cw, n=n))
for c in li:
    d = P.decode_li(c["vals"], c["sf"], c["cw"], c["n"])
    c["out"] = None if d is None else dict(payload=d["payload"].hex(), cr=d["cr"], fec_corrected=d["fec_corrected"],
                                           fec_detected_errors=d["fec_detected_errors"])
    c["n_symbols"] = P.n_symbols_li(c["sf"], c["n"], c["cw"])
ref["li"] = li
band, sf, bw, cw, pre, pl, hop, ival = D.ELRS_LORA["dual_150hz_2g4"]
fs, fc = 7.68e6, 2440e6
x = S.noise_capture(1 << 18, rng)
uid2 = bytes([0x9A, 0x01, 0x5C, 0x7E, 0x23, 0xC4])
pk = [(E.build_packet(bytes([0x00, 0xA2, 0x38, 0x36, 0x80, 0x85]), 0, uid2, 41), 4.8, 2441.4e6),
      (E.build_packet(bytes([0x00, 0xC9, 0xC3, 0xE4, 0x2C, 0x00]), 0, uid2, 42), 4.4, 2438.4e6),
      (E.build_packet(bytes([0x00, 0xA2, 0x38, 0x36, 0x80, 0x85]), 0, uid2, 43), 4.8, 2442.4e6)]
bursts = []
for k, (p, ppm, f) in enumerate(pk):
    iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=S.lora_li_symbols(p, sf, cw), sync_word=0x12, iq_invert=True,
                          cfo_hz=ppm * 1e-6 * f, fs=fs, rng=rng)
    bursts.append(dict(t0_us=1000 + k * ival, f_hz=f, iq=iq, bw_hz=bw))
y, _ = S.embed(x, fs, fc, bursts, 15)
y = y.astype(np.complex64)
y.tofile(OUT / "capture_li.cf32")
em = D.detect(y, fs, fc)
ref["capture_li"] = dict(fs=fs, fc=fc, decoded=[e.decoded for e in em if (e.decoded or {}).get("crc_basis") == "link"],
                         labels=[e.label for e in em if (e.decoded or {}).get("crc_basis") == "link"])
print("li capture", [d["role"] for d in ref["capture_li"]["decoded"]])

# single packets (research file 24): uid5_bit0 sign, single_role on built packets, and a capture with two lone packets
ref["uid5_bit0"] = [dict(mode=m, inv=v, out=E.uid5_bit0(m, v)) for m in ("dual_150hz_2g4", "2g4_500hz")
                    for v in (True, False)]
bodies = [bytes([0x00, 0xCA, 0xD2, 0xE4, 0x23, 0x00]), bytes([0x00, 0xA2, 0x38, 0x36, 0x80, 0x85]),
          bytes([0x01, 0x50, 0x7F, 0x83, 0x0D, 0x00])]
ref["single_role"] = []
for k, b in enumerate(bodies):
    for nonce in (40, 41):
        p = E.build_packet(b, 1 if k == 2 else 0, uid2, nonce)
        init = E.crc_init(p)[0]
        for bit0 in (0, 1):
            r = E.single_role(p, init, bit0)
            ref["single_role"].append(dict(hex=p.hex(), init=init, bit0=bit0, out=None if r is None else list(r),
                                           ls=E.link_stats_shaped(p)))
x = S.noise_capture(1 << 18, rng)
pk = [(E.build_packet(bodies[0], 0, uid2, 42), 4.4, 2438.4e6), (E.build_packet(bodies[1], 0, uid2, 45), 4.8, 2442.4e6)]
bursts = []
for k, (p, ppm, f) in enumerate(pk):
    iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=S.lora_li_symbols(p, sf, cw), sync_word=0x12, iq_invert=True,
                          cfo_hz=ppm * 1e-6 * f, fs=fs, rng=rng)
    bursts.append(dict(t0_us=1000 + 3 * k * ival, f_hz=f, iq=iq, bw_hz=bw))
y, _ = S.embed(x, fs, fc, bursts, 15)
y = y.astype(np.complex64)
y.tofile(OUT / "capture_single.cf32")
em = D.detect(y, fs, fc)
ref["capture_single"] = dict(fs=fs, fc=fc,
                             decoded=[e.decoded for e in em if (e.decoded or {}).get("crc_basis") == "single"],
                             labels=[e.label for e in em if (e.decoded or {}).get("crc_basis") == "single"])
print("single capture", [d["role"] for d in ref["capture_single"]["decoded"]])
(OUT / "cases.json").write_text(json.dumps(ref, indent=1, default=float))
