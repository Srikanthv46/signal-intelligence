#!/usr/bin/env python3
"""Synthetic reference for the ExpressLRS link-level CRC check (rc_link/elrs crc_init / link_check / ota4_fields and
detector._elrs_link; bench 2026-12-08, testdata/live/LIVE_ELRS_DUAL150_915MHz): the bench packets, random packets, and
rc_link detect on a 7.68 MSps capture (fc 915.8 MHz) with three dual-band 150 Hz packets (TX, RX telemetry, TX),
slot_roles cases (research/drone_transmitters/23_control_vs_telemetry.md Part A), and a second capture with a SYNC
packet (TLM 1:4) plus two packets the SYNC verifies (capture_sync.cf32); SX1280 long-interleaving decode cases and a
2.4 GHz dual-band 150 Hz capture (capture_li.cf32); OTA8 / cut-packet cases and capture_ota8.cf32 (bench 2026-12-21).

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
ref["uid5_bit0"] = [dict(mode=m, inv=v, out=E.uid5_bit0(m, v))
                    for m in ("dual_150hz_2g4", "2g4_500hz", "2g4_100hz_8ch", "900_100hz") for v in (True, False)]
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
# Gemini (bench 2026-12-09, bench/elrs_gemini): one packet on channels 19 and 59 at once (fc at their mirror point, the
# second radio 6 dB weaker); both decoded, unverified, marked as a pair (capture_gemini.cf32; python test_elrs_gemini)
band, sf, bw, cw, pre, pl, hop, ival = D.ELRS_LORA["2g4_50hz"]
g = np.random.default_rng(3)
fs, fc = 46.08e6, 2439.4e6
x = S.noise_capture(1 << 20, g)
sym = S.lora_li_symbols(bytes.fromhex("340002f83f8078ab"), sf, cw)
bursts = []
for ch in (19, 59):
    iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=sym, sync_word=0x12, iq_invert=True, cfo_hz=0.0, fs=fs, rng=g,
                          phase=0.0)
    bursts.append(dict(t0_us=2000.0, f_hz=(2400.4e6 + ch * 1e6) * (1 + 6.6e-6), iq=iq, bw_hz=bw))
y, _ = S.embed(x, fs, fc, bursts, [18, 12])
y = y.astype(np.complex64)
y.tofile(OUT / "capture_gemini.cf32")
em = D.detect(y, fs, fc)
# SF8 50 Hz is an SX1280 rate: its IQ-polarity sign is measured since 2026-12-21, so the pair is "single" (role control)
ref["capture_gemini"] = dict(fs=fs, fc=fc,
                             decoded=[e.decoded for e in em if (e.decoded or {}).get("crc_basis") == "single"],
                             labels=[e.label for e in em if (e.decoded or {}).get("crc_basis") == "single"])
print("gemini capture", [(d["payload_hex"], d["gemini"]["pair_channel"]) for d in ref["capture_gemini"]["decoded"]])

# OTA8 (13 B, SX1280 100 Hz 8ch) and packets cut by the capture end (bench 2026-12-21, bench/elrs_sx1280): partial LI
# decode cases (python lora_phy.decode_li_partial), ota8_fields, single_role on OTA8, and a capture with a control
# packet, a telemetry data packet and a data packet cut by the end of the block (capture_ota8.cf32)
from spectrum_intel.receivers.rc_link import lora_phy as P   # noqa: E402
cut = [17, 101, 121, 77, 121, 85, 49, 37, 104, 66, 55, 39, 25, 93, 54, 39, 8, 88, 109, 66, 62, 94]
pr = np.random.default_rng(21)
ref["li_partial"] = []
for sf_, cw_, n_ in ((7, 8, 13), (7, 8, 8), (7, 6, 8), (5, 8, 13)):
    p = bytes(pr.integers(0, 256, n_).tolist())
    s_ = S.lora_li_symbols(p, sf_, cw_)
    for k in sorted({P.li_partial_need(sf_, n_) - 1, P.li_partial_need(sf_, n_), len(s_) - 3, len(s_)}):
        v = list(s_[:k])
        if k > 3:
            v[2] = (v[2] + 8) % (1 << sf_)                       # one symbol error in the data rows
        for vals in (s_[:k], v):
            d = P.decode_li_partial(vals, sf_, cw_, n_)
            ref["li_partial"].append(dict(vals=list(map(int, vals)), sf=sf_, cw=cw_, n=n_, out=None if d is None else dict(
                payload=d["payload"].hex(), errs=d["fec_detected_errors"], checked=d["parity_checked"],
                unchecked=d["data_bits_unchecked"], weak=d["codewords_partly_checked"], present=d["symbols_present"], needed=d["symbols_needed"])))
d = P.decode_li_partial(cut, 7, 8, 13)
ref["li_partial"].append(dict(vals=cut, sf=7, cw=8, n=13, out=dict(
    payload=d["payload"].hex(), errs=d["fec_detected_errors"], checked=d["parity_checked"],
    unchecked=d["data_bits_unchecked"], weak=d["codewords_partly_checked"], present=d["symbols_present"], needed=d["symbols_needed"])))
uid8 = bytes([0x11, 0x22, 0x33, 0x44, 0x27 ^ 4, 0x9C])
rcb = bytes.fromhex("895b011f7cf0c1071f7c")
ref["ota8"] = []
for typ, body, hi in ((0, rcb, 0x38), (0, bytes.fromhex("f0c1c71e7c89276e45e2"), 0x28), (1, bytes([0x51]) + bytes(9), 2),
                      (0, bytes([0x30, 0x41, 0x64, 0x1E]) + bytes(6), 0x0B)):
    for nonce in (44, 45):
        p = E.build_packet8(body, typ, uid8, nonce, byte0_high=hi)
        init = E.crc_init(p)[0]
        ref["ota8"].append(dict(hex=p.hex(), typ=typ, body=body.hex(), hi=hi, nonce=nonce, init=init,
                                up=E.ota8_fields(p, True), down=E.ota8_fields(p, False),
                                role=[None if r is None else list(r) for r in (E.single_role(p, init, b) for b in (0, 1))]))
band, sf, bw, cw, pre, pl, hop, ival = D.ELRS_LORA["2g4_100hz_8ch"]
fs, fc, n = 7.68e6, 2440e6, 1 << 18
g = np.random.default_rng(5)
x = S.noise_capture(n, g)
sym_us = 128 / bw * 1e6
pk = [(E.build_packet8(rcb, 0, uid8, 41, byte0_high=0x38), 2000, 2441.4e6),
      (E.build_packet8(bytes([0x51]) + bytes(9), 1, uid8, 44, byte0_high=2), 12000, 2438.4e6),
      (E.build_packet8(bytes([0x33]) + bytes(9), 1, uid8, 48, byte0_high=2),
       n / fs * 1e6 - (12 + 4.25 + 24) * sym_us, 2437.4e6)]
bursts = []
for p, t0, f in pk:
    iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=S.lora_li_symbols(p, sf, cw), sync_word=0x12, iq_invert=True,
                          cfo_hz=7e-6 * f, fs=fs, rng=g)
    bursts.append(dict(t0_us=t0, f_hz=f, iq=iq, bw_hz=bw))
y, _ = S.embed(x, fs, fc, bursts, 8)
y = y.astype(np.complex64)
y.tofile(OUT / "capture_ota8.cf32")
em = D.detect(y, fs, fc)
ref["capture_ota8"] = dict(fs=fs, fc=fc,
                           decoded=[e.decoded for e in em if (e.decoded or {}).get("crc_basis") == "single"],
                           labels=[e.label for e in em if (e.decoded or {}).get("crc_basis") == "single"],
                           cut=[bool(e.features.get("cut_by_capture_end")) for e in em
                                if (e.decoded or {}).get("crc_basis") == "single"])
print("ota8 capture", [(d["role"], d.get("truncated")) for d in ref["capture_ota8"]["decoded"]])
(OUT / "cases.json").write_text(json.dumps(ref, indent=1, default=float))
