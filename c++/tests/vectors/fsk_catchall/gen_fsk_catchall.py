#!/usr/bin/env python3
"""Reference for the catch-all for unknown FSK links (rc_link, 2026-12-19; python tests/receivers/test_fsk_catchall.py):
three synthetic A7105 links without a decoder at 7.68 MSps (2^17 samples each, fc 2430 MHz, 15 dB): Height (0x25A53C45,
250 kb/s, 1.5 ms, 2 channels), WFLY2 bind (0x50FFFFFE, 500 kb/s, 3.6 ms, 3 channels) and Kyosho Hype bind (0xAF00FF00,
250 kb/s, 1.421 ms, one channel). Stored: rc_fhss emission labels, the plugin's readable name (rate class + "sync word
<ID code>-like") and the fields packet_interval_ms / protocol_candidates / fsk_frame.

    nice -n 19 .venv/bin/python -I c++/tests/vectors/fsk_catchall/gen_fsk_catchall.py
"""
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[3] / "python"))
from spectrum_intel.receivers.rc_link import detector as D, synth as S   # noqa: E402
from spectrum_intel.receivers.rc_link.plugin import PLUGINS             # noqa: E402

FS, FC, N = 7.68e6, 2430e6, 1 << 17
CASES = (("height", 0x25A53C45, 250e3, 1500, 11, (2428.0, 2432.0), 1),
         ("wfly2_bind", 0x50FFFFFE, 500e3, 3600, 32, (2427.0, 2430.0, 2433.0), 2),
         ("hype_bind", 0xAF00FF00, 250e3, 1421, 17, (2431.0,), 1))
ref = dict(fs=FS, fc=FC, cases=[])
for name, idc, rate, per, nb, chans, seed in CASES:
    rng = np.random.default_rng(seed)
    x = S.noise_capture(N, rng)
    bursts, t, k = [], 800.0, 0
    while t < N / FS * 1e6 - 2500:
        iq, _ = S.a7105_burst(idc, bytes(rng.integers(0, 4, nb, dtype=np.uint8)), rate=rate, cfo_hz=3e3, fs=FS, rng=rng)
        bursts.append(dict(t0_us=t, f_hz=chans[k % len(chans)] * 1e6, iq=iq, bw_hz=0.8e6 if rate < 400e3 else 1.2e6))
        t += per
        k += 1
    y, _ = S.embed(x, FS, FC, bursts, 15)
    y = y.astype(np.complex64)
    y.tofile(OUT / f"{name}.cf32")
    em = [e for e in D.detect(y, FS, FC) if e.family == "rc_fhss"]
    labs = [e.label for e in em]
    top = max(dict.fromkeys(labs), key=labs.count)                 # most common, first seen on ties
    f = PLUGINS[0].summarise(em, None)["fields"]
    ref["cases"].append(dict(name=name, sent=len(bursts), labels=labs, top=top, pretty=PLUGINS[0].pretty(top, em),
                             fields={k: f.get(k) for k in ("packet_interval_ms", "protocol_candidates", "fsk_frame")}))
    print(name, len(bursts), labs.count(top), ref["cases"][-1]["pretty"])
(OUT / "cases.json").write_text(json.dumps(ref, indent=1, default=float))
