#!/usr/bin/env python3
"""Bench: the unidentified 2.4 GHz hopper of 20260421-132118 = Pelikan RC (A7105). Prints, for each of the four
836 us packets, the raw 250 kb/s bits (preamble, ID code) and the decoded packet with its two sums.

    cd python && nice -n 19 ../.venv/bin/python ../bench/pelikan_2417/bench.py [../testdata/live/LIVE_PELIKAN_2417MHz]
"""
import json
import sys
from pathlib import Path

import numpy as np

from spectrum_intel.receivers.rc_link import detector as D, pelikan as PK, sik as SIK

root = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "testdata/live/LIVE_PELIKAN_2417MHz")
data = next(root.glob("*.sigmf-data"))
meta = json.loads(next(root.glob("*.sigmf-meta")).read_text())
fs, fc = meta["global"]["core:sample_rate"], meta["captures"][0]["core:frequency"]
y = np.fromfile(data, np.int16).astype(np.float32).view(np.complex64)
X = np.fft.fft(y)
# packet starts (us) and carriers measured on the bench (energy + discriminator mean)
for f, t0 in ((2417.0e6, 5657), (2417.0e6, 13637), (2417.0e6, 21618), (2407.0e6, 29598)):
    yc, oc, _ = D._slice(X, fs, f - fc, PK.DEV + PK.RATE, 8 * PK.RATE)
    seg = yc[int((t0 - 20) * 1e-6 * oc):int((t0 + 880) * 1e-6 * oc)]
    best = max(SIK.demod_bits_mid(seg, oc, PK.RATE), key=lambda pb: len(PK._find_id(pb[1])))[1]
    print(f"{f / 1e6:.1f} MHz {t0 / 1e3:6.3f} ms bits: {''.join(map(str, best[:90]))}...")
    d = PK.try_decode(seg, oc, f)
    print("   ", json.dumps({k: d[k] for k in ("packet_hex", "tx_id", "channels", "hop_index", "packet_counter",
                                                "a7105_channel", "checksum", "id_bit_errors")}) if d else None)
