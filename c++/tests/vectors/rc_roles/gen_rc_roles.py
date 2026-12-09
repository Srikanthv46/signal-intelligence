#!/usr/bin/env python3
"""Reference for tests/unit/test_rc_roles.cpp (PLAN CT5 / CT6; research/drone_transmitters/23_control_vs_telemetry.md
Parts C-D): one synthetic burst per control / telemetry case through each decoder (FrSky D16 telemetry 0x0E, D8,
HoTT 22-byte replies under both syncs, Hitec 0x0C, RadioLink 15-byte replies, AFHDS 2A types, Hubsan 0xE0, Bayang
0x85) and mLRS frames with each status frame_type. Synthetic only.

    nice -n 19 .venv/bin/python -I c++/tests/vectors/rc_roles/gen_rc_roles.py
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.signal import resample_poly

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[3] / "python"))
from spectrum_intel.receivers.rc_link import (afhds2a as A, cc2500 as CC, hitec as HI, hott as H,   # noqa: E402
                                              hubsan as HB, mlrs as ML, radiolink as RL, synth as S, xn297 as X)


def resamp(iq, fs_out):
    fr = Fraction(fs_out / S.FS).limit_denominator(1000)
    return resample_poly(np.r_[np.zeros(500), iq, np.zeros(500)], fr.numerator, fr.denominator), \
        fr.numerator / fr.denominator * S.FS


rng = np.random.default_rng(11)
cases, chunks, off = [], [], 0


def add(kind, y, ofs, rate, fn):
    global off
    y = np.asarray(y, np.complex64)
    d = fn(y.astype(np.complex128), ofs)
    assert d and d.get("role"), (kind, d)
    cases.append(dict(kind=kind, offset=off, n=len(y), ofs=ofs, rate=rate, out=d))
    chunks.append(y)
    off += len(y)


for v, n in (("D16 v1", 12), ("D16 LBT", 0x20 - 2), ("D8", 17)):
    br = S.FRSKY_PHY[v][0]
    pl = bytearray(rng.integers(0, 256, n).tolist())
    pl[0:2] = b"\x34\x12"
    if n == 12:
        pl[3:7] = bytes([0xDA, 0x13, 3, 0x98])
    add("frsky", S.frsky_burst(v, bytes(pl), fs=8 * br, rng=rng)[0], 8 * br, br,
        lambda y, o, br=br: CC.try_identify(y, o, br))
tlm = bytes.fromhex("7c94000d50" "31bd010090") + bytes([0, 0, 0, 52, 45, 200, 100]) + bytes(5)
for sync in (H.SYNC_TX, H.SYNC_TLM):
    y, o = resamp(S.hott_burst(tlm, sync=sync, rng=rng)[0], 8 * H.RATE)
    add("hott", y, o, H.RATE, H.try_decode)
y, o = resamp(S.hitec_burst(bytes([0x0C]) + bytes.fromhex("00036a") + bytes([0, 0x11, 0x00, 0x9C]) + bytes(5), 0x6A03,
                            rng=rng)[0], 8 * HI.RATE)
add("hitec", y, o, HI.RATE, HI.hitec_try_decode)
body = bytes([0x05]) + bytes.fromhex("fc110d20") + bytes([0x23, 0x50, 0x2A]) + bytes(6)
for sync in (0xABCD, 0xBADC):
    y, o = resamp(S.radiolink_burst(bytes([0x0F]) + body + bytes([sum(body) & 0xFF]), sync=sync, rng=rng)[0],
                  8 * RL.RATE)
    add("radiolink", y, o, RL.RATE, RL.try_decode)
for typ, b9 in ((0xAC, 0x01), (0xAA, 0xFD), (0xAA, 0x01), (0xBC, 0x01)):
    pl = bytes([typ, 1, 2, 3, 4, 5, 6, 7, 8, b9]) + bytes(rng.integers(0, 256, 28).tolist())
    add("afhds2a", S.afhds2a_burst(pl, fs=4e6, rng=rng)[0], 4e6, A.RATE, A.try_identify)
y, o = resamp(S.a7105_burst(0x12ABCDEF, HB.packet(0xE0, bytes(12) + bytes([42, 0])), rate=100e3, rng=rng)[0], 8e5)
add("hubsan", y, o, HB.RATE, HB.try_decode)
p = [0x85, 0, 0, 0x01, 0x9A, 0x01, 0x90, 0x32, 0, 0, 0, 0, 0, 0]
add("xn297", S.xn297_burst(bytes.fromhex("1122334455"), bytes(p + [sum(p) & 0xFF]), fs=8e6, rng=rng)[0], 8e6, X.RATE,
    X.try_decode)
np.concatenate(chunks).astype(np.complex64).tofile(OUT / "bursts.cf32")
mlrs = []
for ft in range(8):
    f = ML.build_frame(0xBEEF, bytes([(ft << 4) | 0x05]) + bytes(range(1, 87)))
    mlrs.append(dict(hex=f.hex(), out=ML.parse(f)))
(OUT / "cases.json").write_text(json.dumps(dict(cases=cases, mlrs=mlrs), indent=1, default=float))
print(len(cases), [(c["kind"], c["out"]["role"], c["out"]["role_certainty"]) for c in cases])
