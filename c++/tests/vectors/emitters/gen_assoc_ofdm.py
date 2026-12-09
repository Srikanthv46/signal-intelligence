"""Reference for test_rx_emitters.cpp "blind CP-OFDM association": python tests/receivers/test_assoc_ofdm.py's
synthetic capture (two controllers' 15 kHz hops + one drone's video link, a misfit hop band, early / late edges):
measure_fingerprints (_cp_wrapped, _share_nominals) -> associate (wrapped cue, hop lattice with symbol slips,
outlier rejection, drone-system link), plus pairwise scores.

Run: nice -n 19 .venv/bin/python c++/tests/vectors/emitters/gen_assoc_ofdm.py"""
import importlib.util
import json
from pathlib import Path

import numpy as np

from spectrum_intel.receivers.emitters import association as A

REPO = Path(__file__).resolve().parents[4]
spec = importlib.util.spec_from_file_location("t", REPO / "python/tests/receivers/test_assoc_ofdm.py")
T = importlib.util.module_from_spec(spec)
spec.loader.exec_module(T)
OUT = Path(__file__).resolve().parent

x = T._synth()
x.astype(np.complex64).tofile(OUT / "assoc_ofdm.cf32")
em_in = T._emissions()


def ej(e):
    return dict(family=e.family, label=e.label, start_us=e.start_us, end_us=e.end_us, f_lo_mhz=e.f_lo_mhz,
                f_hi_mhz=e.f_hi_mhz, center_mhz=e.center_mhz, snr_db=e.snr_db, confidence=e.confidence,
                decoded=e.decoded, features=dict(e.features))


def py(v):
    if isinstance(v, dict):
        return {k: py(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [py(x) for x in v]
    if isinstance(v, np.generic):
        return v.item()
    return v


inp = [ej(e) for e in em_in]
A.measure_fingerprints(np.fromfile(OUT / "assoc_ofdm.cf32", np.complex64), T.FS, T.FC, em_in, notch_hz=[(1e9, 1.0)])
ems = A.associate(em_in, T.FC)
pairs = []
for i, j in [(3, 4), (3, 5), (4, 5), (3, 6), (0, 1), (5, 8)]:
    llr, ev = A.same_emitter_score(em_in[i], em_in[j])
    pairs.append(dict(i=i, j=j, llr=llr, evidence=py(ev)))
out = dict(fs=T.FS, fc=T.FC, notch=[[1e9, 1.0]], emissions_in=inp, emissions_out=[py(ej(e)) for e in em_in],
           emitters=[py(m.to_dict()) for m in ems], pairs=pairs)
(OUT / "assoc_ofdm_ref.json").write_text(json.dumps(out, indent=1))
print(len(em_in), "emissions,", len(ems), "emitters", [len(m.members) for m in ems])
