"""Reference for tests/unit/test_rx_hoptrain.cpp: receivers.digital_vtx.hoptrain on the first 6 ms of the
synthetic hop capture of python/tests/receivers/test_hoptrain.py (Skydroid H12 / SIYI MK15E / Autel-like trains):
refine() / refine_all() on the energy detector's gated boxes there (one box merged an Autel burst with an H12 hop),
gate(), _period() and hop_trains() on the refined bursts of the whole capture.

Run: nice -n 19 .venv/bin/python c++/tests/vectors/digital_vtx/gen_hoptrain.py"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "python" / "tests" / "receivers"))
from test_hoptrain import FC, FS, synth  # noqa: E402

from spectrum_intel.api import Engine, IQBlock  # noqa: E402
from spectrum_intel.receivers.digital_vtx import hoptrain as H  # noqa: E402

x, _ = synth()
seen = {}
og, orf = H.gate, H.refine_all
H.gate = lambda b: seen.setdefault("coarse", list(b)) and seen.setdefault("gated", og(b)) or seen["gated"]
H.refine_all = lambda iq, fs, fc, b: seen.setdefault("refined", orf(iq, fs, fc, b))
Engine(enable=["digital_vtx"]).analyze(IQBlock(x, FS, FC, FS))
H.gate, H.refine_all = og, orf

W = int(6e-3 * FS)
crop = x[:W]
crop.astype(np.complex64).tofile(HERE / "hoptrain.cf32")
boxes = [b for b in seen["gated"] if b[1] < 5.8e-3]
L = lambda bs: [[float(v) for v in b] for b in bs]
ref = dict(fs=FS, fc=FC, n=W,
           coarse=L(seen["coarse"]), gated=L(seen["gated"]),
           refine=[dict(box=list(map(float, b)), out=L(H.refine(crop, FS, FC, b))) for b in boxes],
           refine_all=L(H.refine_all(crop, FS, FC, boxes)),
           refined_full=L(seen["refined"]), duration=len(x) / FS,
           trains=[dict(t, bursts=L(t["bursts"])) for t in H.hop_trains(seen["refined"], len(x) / FS)])
s = np.array([0, 1, 2, 4, 5, 7, 8, 9]) * 2.969e-3 + 0.4e-3 + np.random.default_rng(1).normal(0, 8e-6, 8)
ref["period"] = [dict(starts=s.tolist(), out=list(H._period(s))),
                 dict(starts=np.sort(np.random.default_rng(2).uniform(0, 0.03, 8)).tolist(),
                      out=list(H._period(np.sort(np.random.default_rng(2).uniform(0, 0.03, 8)))))]
(HERE / "hoptrain_ref.json").write_text(json.dumps(ref, indent=1))
print(len(boxes), "boxes in the crop;", len(ref["trains"]), "trains")
