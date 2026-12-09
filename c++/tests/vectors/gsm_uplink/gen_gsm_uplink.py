#!/usr/bin/env python3
"""Synthetic reference for GSM uplink normal bursts (receivers/gsm/uplink.py; bench 2026-12-08): GMSK references,
the uplink ARFCN plan, and tsc_match on synthetic normal bursts (known / unknown carrier offset) and on noise.

    nice -n 19 .venv/bin/python -I c++/tests/vectors/gsm_uplink/gen_gsm_uplink.py
"""
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[3] / "python"))
from spectrum_intel.receivers.gsm import uplink as UL   # noqa: E402

rng = np.random.default_rng(11)
ref = {"gmsk": [], "arfcn": [], "match": []}
for k in (0, 7):
    g = UL.gmsk(UL.TSC[k][1:])
    ref["gmsk"].append(dict(bits=UL.TSC[k][1:].tolist(), re=g.real.tolist(), im=g.imag.tolist()))
for f in (910.8e6, 905.8e6, 889.8e6, 880.2e6, 1710.2e6, 1784.8e6, 920e6, 914.95e6):
    r = UL.ul_arfcn(f)
    ref["arfcn"].append(dict(f=f, out=list(r) if r else None))
n = int(4e-3 * UL.OFS)
for tsc, snr, cfo, cmax in ((3, 8, 1.2e3, 3e3), (7, 20, -11e3, 27e3), (4, 30, 0.0, 0.0), (None, 0, 0.0, 27e3)):
    y = np.zeros(n, np.complex64)
    t_c = None
    if tsc is not None:
        bits = np.r_[np.zeros(3, np.uint8), rng.integers(0, 2, 58).astype(np.uint8), UL.TSC[tsc],
                     rng.integers(0, 2, 58).astype(np.uint8), np.zeros(3, np.uint8)]
        b = UL.gmsk(bits) * np.exp(2j * np.pi * cfo * np.arange(148 * UL.SPS) / UL.OFS)
        s0 = n // 3
        y[s0:s0 + len(b)] = b
        t_c = (s0 + 74 * UL.SPS) / UL.OFS
    y += (rng.standard_normal(n) + 1j * rng.standard_normal(n)).astype(np.complex64) * np.sqrt(10 ** (-snr / 10) / 2)
    tq = (t_c if t_c is not None else 2e-3) + 40e-6
    m = UL.tsc_match(y, UL.OFS, tq, 0.15e-3, cmax)
    ref["match"].append(dict(re=y.real.tolist(), im=y.imag.tolist(), t=tq, span=0.15e-3, cfo=cmax, out=m,
                             passes=UL.burst_passes(m)))
    print(tsc, m, UL.burst_passes(m))
(OUT / "cases.json").write_text(json.dumps(ref, default=float))
