#!/usr/bin/env python3
"""Reference vectors for box mode (si::Engine::analyze_box vs python Engine.analyze_box).

Synthetic detection boxes cut the way a detector + extractor cuts them (centre on a 0.5 MHz grid, order-11
Butterworth at the rounded box width, zero phase, from the burst start): a 28 us ACK, a PPDU in a box narrower than
its channel, an 802.11 link at a 5 MHz clock, a 1 Mb/s beacon cut by the box (header only), a noise box (Wi-Fi), a
BLE advert and a FlySky AFHDS 2A packet (rc_link, noise-padded box). Writes <name>.cf32 per box and ref.json:
{"boxes": [{name, receivers, fs, fc, span_low_hz, span_high_hz, response}], "noise": {...}} (python responses without
timing_ms / engine; noise: core.boxnoise samples and a floor, for the C++ generator).

    cd c++/tests/vectors/box_mode && ../../../../.venv/bin/python gen_box_mode.py
"""
import json
from pathlib import Path

import numpy as np
from scipy.signal import butter, sosfiltfilt

from spectrum_intel.api import Engine
from spectrum_intel.receivers.wifi import dsss_tx as DTX
from spectrum_intel.receivers.wifi import ofdm_tx as TX

HERE = Path(__file__).resolve().parent


def cut(x, fs, fc, t0, t1, f_lo, f_hi):
    i0, n = int(round(t0 * fs)), int(round((t1 - t0) * fs))
    cf = round((0.5 * (f_lo + f_hi) - fc) / 1e6 * 2) / 2 * 1e6
    bw = max(0.5, round((f_hi - f_lo) / 1e6 * 2) / 2) * 1e6
    y = x[i0:i0 + n] * np.exp(-2j * np.pi * cf / fs * np.arange(i0, i0 + n))
    y = sosfiltfilt(butter(11, min(0.99, bw / fs), output="sos"), y, padlen=min(36, n - 1))
    return y.astype(np.complex64), fc + cf, fc + cf - bw / 2, fc + cf + bw / 2


def main():
    from spectrum_intel.core import boxnoise as BN
    from spectrum_intel.receivers.rc_link import synth as SY
    boxes = []
    fs, fc = 61.44e6, 2450e6
    ack = bytes([0xD4, 0x00, 0x2C, 0x00, 0x02, 0xAA, 0xBB, 0xCC, 0xDD, 0xEE])
    s = TX.ppdu(ack, fmt="NON_HT", rate_mbps=24)
    x = TX.scene([{"samples": s, "f_hz": 2437e6, "t_s": 1e-4, "snr_db": 20}], int(1e-3 * fs), fs, fc, seed=3)
    boxes.append(("ack_24mbps", ["wifi"], fs, fc) + cut(x, fs, fc, 1e-4, 1e-4 + len(s) / 20e6, 2428.7e6, 2445.3e6))
    s = TX.ppdu(bytes(range(60)), fmt="NON_HT", rate_mbps=12)
    x = TX.scene([{"samples": s, "f_hz": 2462e6, "t_s": 1e-4, "snr_db": 25}], int(1e-3 * fs), fs, fc, seed=5)
    boxes.append(("narrow_box", ["wifi"], fs, fc) + cut(x, fs, fc, 1e-4, 1e-4 + len(s) / 20e6, 2455.25e6, 2468.75e6))
    fs, fc = 20e6, 5745e6
    b = DTX.beacon(bssid="60:60:1f:12:34:56", ssid="DJI-TEST", channel=149, privacy=False)
    s = TX.timescale(TX.ppdu(b, fmt="NON_HT", rate_mbps=6), 5e6, 20e6)
    x = TX.scene([{"samples": s, "f_hz": 5746e6, "t_s": 1e-4, "snr_db": 25}], int(2e-3 * fs), fs, fc, seed=7)
    boxes.append(("clock_5mhz", ["wifi"], fs, fc) + cut(x, fs, fc, 1e-4, 1e-4 + len(s) / 20e6, 5743.92e6, 5748.08e6))
    fs, fc = 30.72e6, 2437e6
    b = DTX.beacon(bssid="1c:3b:f3:aa:bb:cc", ssid="HomeNet-2G", channel=6)
    x = DTX.scene([{"mpdu": b, "rate": 1.0, "f_hz": 2437e6, "t_s": 1e-4, "snr_db": 20}], int(2e-3 * fs), fs, fc,
                  seed=2)
    full = (192 + (len(b) + 4) * 8) * 1e-6
    boxes.append(("dsss_beacon_cut", ["wifi"], fs, fc) + cut(x, fs, fc, 1e-4, 1e-4 + 0.75 * full, 2426e6, 2448e6))
    n = int(2e-4 * 61.44e6)
    z = (np.random.default_rng(1).normal(size=(n, 2)) @ [1, 1j]).astype(np.complex64)
    boxes.append(("noise", ["wifi"], 61.44e6, 2437e6, z, 2437e6, 2427e6, 2447e6))
    fs, fc = 61.44e6, 2420e6
    for name, burst, f, snr, half, seed in (
            ("ble_adv", SY.ble_adv_burst(bytes.fromhex("c0ffee123456"), bytes.fromhex("020106"), ch=37,
                                         rng=np.random.default_rng(1)), 2402e6, 20, 1.5e6, 1),
            ("afhds2a", SY.afhds2a_burst(bytes([0x58, 1, 2, 3, 4, 5, 6, 7, 8]) + bytes(range(29)), cfo_hz=8e3,
                                         rng=np.random.default_rng(2)), 2440e6, 14, 0.75e6, 2)):
        x = SY.noise_capture(int(3e-3 * fs), rng=np.random.default_rng(seed))
        y, b = SY.embed(x, fs, fc, [{"iq": burst[0], "f_hz": f, "t0_us": 500.0, "bw_hz": 2 * half}], snr)
        boxes.append((name, ["rc_link"], fs, fc) + cut(y, fs, fc, 0.5e-3, b[0]["t1_us"] * 1e-6, f - half, f + half))
    ref = []
    for name, rx, fs, fc, iq, bfc, lo, hi in boxes:
        iq.tofile(HERE / f"{name}.cf32")
        r = Engine(enable=rx).analyze_box(iq, fs, bfc, lo, hi, source_id=name)
        r = {k: v for k, v in json.loads(json.dumps(r, default=str)).items() if k not in ("timing_ms", "engine")}
        for c in r.get("coverage") or []:
            c.pop("time_s", None)
        ref.append({"name": name, "receivers": rx, "fs": fs, "fc": bfc, "span_low_hz": lo, "span_high_hz": hi,
                    "response": r})
        print(name, len(iq), [s_["label"] for s_ in r["signals"]])
    z = BN.pseudo_normal(64)
    x = np.fromfile(HERE / "ble_adv.cf32", np.complex64)
    lo, hi = ref[-2]["span_low_hz"], ref[-2]["span_high_hz"]
    noise = {"pseudo_normal_64": [[float(v.real), float(v.imag)] for v in z],
             "ble_floor": BN.box_floor(x, ref[-2]["fs"], ref[-2]["fc"], lo, hi),
             "ble_padded_head": [[float(v.real), float(v.imag)] for v in
                                 BN.noise_padded(x, ref[-2]["fs"], ref[-2]["fc"], lo, hi, 16)[0][:16]]}
    (HERE / "ref.json").write_text(json.dumps({"boxes": ref, "noise": noise}, indent=1))


if __name__ == "__main__":
    main()
