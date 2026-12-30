#!/usr/bin/env python3
"""bits.py -- bench 2026-12-16: whole raw bit stream (1 Mb/s GFSK) of the 'XN297-like' bursts found in OLEE captures.

  cd python && ../.venv/bin/python ../bench/xn297_2462/bits.py REPORT_DIR CAPTURE_DIR
"""
import glob, json, os, sys
import numpy as np
from scipy.signal import resample_poly
from spectrum_intel.core import common as C
from spectrum_intel.receivers.rc_link import sik as SIK

rep_dir, cap_dir = sys.argv[1:3]
PRE = format(0x710F55, "024b")
for f in sorted(glob.glob(os.path.join(rep_dir, "**/*_report.json"), recursive=True)):
    r = json.load(open(f))
    for s in r["signals"]:
        if "XN297" not in s.get("label", ""):
            continue
        b = s["decoded"]["fields"]["bursts"][0]
        name = os.path.basename(f).replace("_report.json", "")
        x, fs, fc, _ = C.load_capture(glob.glob(os.path.join(cap_dir, "**", name + ".sigmf-meta"), recursive=True)[0])
        i0, i1 = int((b["t_start_s"] - 60e-6) * fs), int((b["t_end_s"] + 60e-6) * fs)
        seg = x[max(i0, 0):i1] * np.exp(-2j * np.pi * (b["f_center_hz"] - fc) * np.arange(max(i0, 0), i1) / fs)
        y = resample_poly(seg, 1, 6)  # 10.24 MSps
        ofs = fs / 6
        best = None
        for ph, bits in SIK.demod_bits(y, ofs, 1e6):
            s_ = "".join(map(str, bits))
            for inv in (0, 1):
                t = s_ if not inv else "".join("1" if c == "0" else "0" for c in s_)
                k = t.find(PRE)
                if k >= 0 and (best is None or len(t) - k > len(best[0]) - best[1]):
                    best = (t, k)
        if best:
            t, k = best
            print(name[5:24], round(b["f_center_hz"] / 1e6, 2), "pre@", k)
            print("  before:", t[max(0, k - 215):k])
            print("  after :", t[k:k + 420])
