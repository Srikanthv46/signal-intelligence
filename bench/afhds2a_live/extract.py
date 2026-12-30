#!/usr/bin/env python3
"""extract.py -- AFHDS 2A bench (2026-12-16): coded bits after the A7105 ID code of every AFHDS 2A-like burst that
rc_link finds in the given captures (the library's own slicing + demod, via a wrapper on afhds2a.try_identify).

  cd python && nice -n 19 ../.venv/bin/python ../bench/afhds2a_live/extract.py OUT.pkl capture.sigmf-meta ...
"""
import pickle, sys
import numpy as np
from spectrum_intel.core import common as C
from spectrum_intel.receivers.rc_link import afhds2a as AH, detector as D, sik as SIK

NB = 760
rows = []
orig = AH.try_identify


def spy(y, ofs, rate=AH.RATE, f_hz=None):
    for ph, bits in SIK.demod_bits(y, ofs, rate):
        for pos, inv, err in AH._find_id(bits):
            b = bits[pos:pos + NB]
            rows.append(dict(cap=CUR, f_hz=f_hz, ph=ph, err=err, inv=inv, n=len(b),
                             bits=(1 - b if inv else b).astype(np.uint8)))
    return orig(y, ofs, rate, f_hz)


AH.try_identify = spy
out = sys.argv[1]
for p in sys.argv[2:]:
    CUR = p
    x, fs, fc, _ = C.load_capture(p)
    D.detect(x, fs, fc)
    print(p.split("/")[-1], len(rows), flush=True)
pickle.dump(rows, open(out, "wb"))
