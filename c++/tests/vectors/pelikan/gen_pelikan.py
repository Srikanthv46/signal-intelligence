#!/usr/bin/env python3
"""Reference for the Pelikan RC decoder (rc_link pelikan; bench 2026-12-19, bench/pelikan_2417): parse() of the four
live packets (testdata/live/LIVE_PELIKAN_2417MHz), built bind / SCX24 packets and a broken sum; a 7.68 MSps capture
(2^18 samples, fc 2414 MHz) with the live packet sequence at 14 dB on A7105 channels 34 / 24; rc_link detect's pelikan
emissions (label, decoded, symbol_rate), the plugin fields and the model block.

    nice -n 19 .venv/bin/python -I c++/tests/vectors/pelikan/gen_pelikan.py
"""
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[3] / "python"))
from spectrum_intel.receivers.rc_link import detector as D, pelikan as PK, synth as S   # noqa: E402
from spectrum_intel.receivers.rc_link.plugin import PLUGINS                           # noqa: E402

FS, FC = 7.68e6, 2414e6
LIVE = ("150002001bfea922fb000a02af6415", "150000000000aa22e1aa0a03af648c", "150002001bfea922fb000a04af6417",
        "150000000000aa22e1aa0b00af648a")
TX = bytes.fromhex("0022af64")
bad = bytearray.fromhex(LIVE[0]); bad[3] ^= 1
pk = [*LIVE, PK.build_packet(TX, [], bind=True).hex(), PK.build_packet(TX, [], bind=True, kind="scx24").hex(),
      PK.build_packet(TX, [600, 512, 400], kind="scx24", hop=3, count=1).hex(), bad.hex()]
rng = np.random.default_rng(19)
x = S.noise_capture(1 << 18, rng)
bursts = []
for k, (h, ch) in enumerate(zip(LIVE, (34, 34, 34, 24))):
    iq, _ = S.a7105_burst(PK.ID_CODE, bytes.fromhex(h), rate=PK.RATE, cfo_hz=5e3, fs=FS, rng=rng)
    bursts.append(dict(t0_us=1500 + 7980 * k, f_hz=PK.A7105_F0 + ch * PK.A7105_STEP, iq=iq, bw_hz=0.8e6))
y, _ = S.embed(x, FS, FC, bursts, 14)
y = y.astype(np.complex64)
y.tofile(OUT / "capture.cf32")
em = [e for e in D.detect(y, FS, FC) if e.label == "pelikan"]
f = PLUGINS[0].summarise(em, None)["fields"]
ref = dict(fs=FS, fc=FC, parse=[[h, PK.parse(bytes.fromhex(h))] for h in pk], labels=[e.label for e in em],
           decoded=[e.decoded for e in em], symbol_rates=[e.features["symbol_rate"] for e in em],
           fields={k: f[k] for k in ("pelikan", "model")})
print(ref["labels"], [d["hop_index"] for d in ref["decoded"]])
(OUT / "cases.json").write_text(json.dumps(ref, indent=1, default=float))
