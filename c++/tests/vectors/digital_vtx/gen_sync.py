"""Reference for tests/unit/test_rx_digital_vtx_sync.cpp: receivers.digital_vtx.sync.fingerprint and
catalog.sync_match on the synthetic links of python/tests/receivers/test_sync_fingerprint.py (DJI O4, O4 cut by
the capture edge, O2, O4+, O4 at 0 dB, O4 through a frame-timing jump), each stored as sync_<case>.cf32; the reference runs on the cf32-rounded samples.

Run: nice -n 19 .venv/bin/python c++/tests/vectors/digital_vtx/gen_sync.py"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "python" / "tests" / "receivers"))
import test_sync_fingerprint as T                                     # noqa: E402
from spectrum_intel.receivers.digital_vtx import catalog as CAT, sync as SY   # noqa: E402

out = {}
for name in ("o4", "o4_cut", "o2", "o4plus", "o4_low", "o4_jump"):
    x, fs, tu, ts, bw, runs, frame = T.CASES[name]()
    x32 = x.astype(np.complex64)
    x32.tofile(HERE / f"sync_{name}.cf32")
    fp = SY.fingerprint(x32.astype(np.complex128), fs, tu, ts, bw, runs, frame)
    out[name] = dict(fs=fs, tu=tu, ts=ts, bw=bw, runs=[[float(a), float(b), int(n)] for a, b, n in runs],
                     frame_s=frame, fingerprint=fp, system_id=CAT.sync_match(fp["sequences"], 1e-3 / tu))
    print(name, out[name]["system_id"] and out[name]["system_id"]["system"],
          [(q["mapping"], q["length"], q["root"]) for q in fp["sequences"]])
out["catalog_cases"] = {k: dict(sequences=q, scs_khz=scs, system_id=CAT.sync_match(q, scs))
                       for k, (q, scs) in T.CATALOG_CASES.items()}
(HERE / "sync_ref.json").write_text(json.dumps(out, indent=1))
