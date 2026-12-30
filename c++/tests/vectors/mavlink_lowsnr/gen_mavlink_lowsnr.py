#!/usr/bin/env python3
"""Synthetic reference for MAVLink at low SNR (rc_link/sik_lowsnr, ExpressLRS MAVLink link mode, MAVLink joined over
LoRa packets); research, no capture.
  slices.cf32   four SiK packets at 512 kS/s (64 kb/s): plain at 4 dB and Golay ECC=1 at 0 dB, two seeds each, and
                sik_lowsnr.try_weak on each (cases.json "weak");
  capture.cf32  one plain SiK packet at 5 dB in a 7.68 MS/s block at 433.5 MHz, and rc_link detect on it;
  cases.json    also Golay encode values, an ExpressLRS MAVLink-mode stream and a LoRa join.

    nice -n 19 .venv/bin/python -I c++/tests/vectors/mavlink_lowsnr/gen_mavlink_lowsnr.py
"""
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
REPO = OUT.parents[3]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "python" / "tests"))
from test_mavlink_lowsnr import DATA, DATA_ECC, _slice, _chunks          # noqa: E402
from test_sik_telemetry import frames                                     # noqa: E402
from spectrum_intel.core.emission import Emission                         # noqa: E402
from spectrum_intel.receivers.rc_link import detector as D, elrs as E, sik_lowsnr as SL, synth as S  # noqa: E402

R, OFS = 64e3, 512e3
cases = {"golay": [[v, SL.golay_encode(bytes([v & 0xFF, (v >> 8) & 0xF, 0]))[:2].hex()] for v in (1, 2, 0x800, 0xFFF)]}

weak, parts = [], []
for ecc, snr, data in ((False, 4.0, DATA), (True, 0.0, DATA_ECC)):
    for seed in (0, 1):
        y = _slice(snr, seed, ecc, data).astype(np.complex64)
        r = SL.try_weak(y, OFS, R)
        weak.append({"n": len(y), "ecc": ecc, "snr": snr, "seed": seed,
                     "out": None if r is None else {"d": r[0], "start": float(r[1]), "cfo": float(r[2])}})
        parts.append(y)
np.concatenate(parts).tofile(OUT / "slices.cf32")
cases["weak"] = weak

fs, fc, n = 7.68e6, 433.5e6, 1 << 18
rng = np.random.default_rng(100)
x = ((rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)).astype(np.complex64)
iq, _ = S.sik_burst(0x0019, DATA, rate=R, dev_hz=SL.DEV[R], cfo_hz=2.1e3, fs=fs, rng=rng)
y, _ = S.embed(x, fs, fc, [dict(t0_us=3000.0, f_hz=433.92e6, iq=iq, bw_hz=260e3)], 5.0)
y = y.astype(np.complex64)
y.tofile(OUT / "capture.cf32")
em = D.detect(y, fs, fc)
cases["capture"] = {"fs": fs, "fc": fc, "emissions": [
    {"label": e.label, "start_us": e.start_us, "end_us": e.end_us, "center_mhz": e.center_mhz, "decoded": e.decoded}
    for e in em if e.label == "sik_telemetry"], "labels": sorted({e.label for e in em})}

raw = frames()
m1, m2 = raw[:40], raw[40:80]
ch = _chunks(bytes([0x12, len(m1)]) + m1) + [(100 + k, i, p) for k, i, p in _chunks(bytes([0x12, len(m2)]) + m2)]
cases["elrs"] = {"chunks": [[k, i, p.hex()] for k, i, p in ch],
                 "out": E.mavlink_from_messages(E.reassemble(ch, E.OTA4_MAX_INDEX["telemetry"]), "telemetry")}

cuts = [raw[:30], raw[30:60], raw[60:]]
ems = [Emission(family="lora", label="lora_sf9_bw125k", start_us=1000.0 + 300 * k, end_us=1250.0 + 300 * k,
                f_lo_mhz=433.1375, f_hi_mhz=433.2625, center_mhz=433.2, features=dict(modulation="lora", sf=9, bw_hz=125e3),
                decoded=dict(complete=True, crc_ok=True, payload_hex=p.hex(), sync_word="0x12", implicit_header=False))
       for k, p in enumerate(cuts)]
D._lora_mavlink_streams(ems)
cases["lora"] = {"payloads": [p.hex() for p in cuts], "out": [e.decoded for e in ems]}
(OUT / "cases.json").write_text(json.dumps(cases, indent=1, default=float))
print("weak", [None if w["out"] is None else (w["out"]["d"].get("hw_crc_ok"), w["out"]["d"].get("sik_crc_ok"),
                                              w["out"]["d"].get("frames_only")) for w in weak])
print("capture", [(e["label"], round(e["start_us"]), e["decoded"].get("hw_crc_ok")) for e in cases["capture"]["emissions"]])
