#!/usr/bin/env python3
"""Write testdata/live/LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz (SigMF ci16) from the user's capture.

    .venv/bin/python bench/ofdm_2427_20260130/make_testdata.py <20260130_060318_2427MHz_chunk000_ch1.sigmf-meta>

The whole capture (2,000,000 samples, 32.55 ms at 61.44 MS/s, centre 2427 MHz): 8 link bursts and both preambles
(11.380 and 25.380 ms, 14.000 ms apart). Scaled to 32000 at the largest I/Q value.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
NAME = "LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz"
COMMENT = ("Source: user capture 20260130_060318_2427MHz_chunk000 channel 1 (4-channel FPGA recorder, 61.44 MS/s; "
           "its file description 'herelink capture' is wrong). Ground truth (user): one DJI Phantom flying, link "
           "DJI Lightbridge, generation not identified. Content: Lightbridge video downlink at 2425.519 MHz (1024-FFT "
           "at 11.2 MS/s, 864 used subcarriers + DC null, CP 1/8, comb-2 preamble at 11.380 and 25.380 ms, 14.000 ms "
           "apart, carrier offset -4.15 kHz), ~14 dB in-band SNR; plus 2.4 GHz Wi-Fi / Bluetooth traffic.")


def main():
    meta = Path(sys.argv[1])
    m = json.loads(meta.read_text())
    g = m["global"]
    assert g["core:datatype"] == "cf32_le" and abs(g["core:sample_rate"] - 61.44e6) < 1
    x = np.fromfile(str(meta).replace(".sigmf-meta", ".sigmf-data"), np.complex64)
    scale = 32000 / float(np.max(np.abs(np.concatenate([x.real, x.imag]))))
    raw = np.empty(2 * len(x), np.int16)
    raw[0::2], raw[1::2] = np.round(x.real * scale), np.round(x.imag * scale)
    out = REPO / "testdata/live" / NAME
    out.mkdir(parents=True, exist_ok=True)
    data = raw.tobytes()
    (out / f"{NAME}.sigmf-data").write_bytes(data)
    meta_out = {
        "global": {"core:datatype": "ci16_le", "core:num_channels": 1, "core:sample_rate": g["core:sample_rate"],
                   "core:sha512": hashlib.sha512(data).hexdigest(), "core:version": "1.0.0",
                   "core:description": "DJI Lightbridge video downlink (Phantom), 2425.5 MHz",
                   "core:recorder": "4-channel FPGA recorder (channel 1)",
                   "custom:comment": COMMENT, "custom:source_file": meta.name.replace(".sigmf-meta", ""),
                   "custom:ci16_scale": scale, "bench:receiver_ppm": 0.0,
                   "bench:receiver_ppm_source": "not measured: FPGA recorder, not the Pluto (its +7.4 ppm does not apply)"},
        "captures": [{"core:datetime": m["captures"][0].get("core:datetime"),
                      "core:frequency": m["captures"][0]["core:frequency"], "core:sample_start": 0}],
        "annotations": []}
    (out / f"{NAME}.sigmf-meta").write_text(json.dumps(meta_out, indent=4))
    print(f"wrote {out}: {len(x)} samples, scale {scale:.1f}")


if __name__ == "__main__":
    main()
