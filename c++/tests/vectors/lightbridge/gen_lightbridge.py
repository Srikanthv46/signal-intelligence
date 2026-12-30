#!/usr/bin/env python3
"""Reference for test_rx_digital_vtx_lightbridge.cpp: python lightbridge.search on the Lightbridge testdata captures
(LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz: user ground truth; DJI_Phantom_4_20251119-182450: the same preamble in another
session, through multipath) and the template bytes.   .venv/bin/python c++/tests/vectors/lightbridge/gen_lightbridge.py"""
import base64
import json
import sys
from pathlib import Path

import numpy as np
from scipy import fft as sfft

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path.insert(0, str(REPO / "python"))
from spectrum_intel.core import common as C  # noqa: E402
from spectrum_intel.receivers.digital_vtx import detector as DT, lightbridge as LB, lightbridge_tpl as TPL  # noqa: E402

caps = {}
for rel in ("live/LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz/LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz",
            "DJI_Phantom_4_20251119-182450/D_20251119-182450"):
    x, fs, fc, _ = C.load_capture(str(REPO / "testdata" / (rel + ".sigmf-meta")))
    X = sfft.fft(x, workers=-1)
    nz = C.noise_floor_psd(x)["floor_power_per_sample"]
    links = LB.search(lambda f, h, r: DT._slice32(X, fs, f, h, r), fs, fc, len(x), nz)
    caps[rel] = dict(noise=nz, links=[dict(center_off=lk["center_off"], z=lk["z"], snr_db=lk["snr_db"],
                                           bursts=[[t, z] for t, z in lk["bursts"]],
                                           period=LB.frame_period([t for t, _ in lk["bursts"]])) for lk in links])
q = np.frombuffer(base64.b64decode("".join(TPL.IQ_INT8_B64)), np.int8)
json.dump(dict(template_sum=int(q.astype(np.int64).sum()), template_abs_sum=int(np.abs(q.astype(np.int64)).sum()),
               template_head=q[:16].tolist(), captures=caps), open(HERE / "cases.json", "w"), indent=1)
print({k: len(v["links"]) for k, v in caps.items()})
