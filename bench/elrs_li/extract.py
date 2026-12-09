"""Collect walked LoRa packets (raw payload symbol values) from 2.4 GHz captures for the SX1280 long-interleaving
reverse engineering (bench, 2026-12-08). Usage: extract.py OUT.jsonl META [META ...]"""
import json, sys, time
import numpy as np
import scipy.fft as sfft
from spectrum_intel.io import sigmf
from spectrum_intel.receivers.rc_link import detector as D

out = open(sys.argv[1], "a")
walks = []
orig = D.lora_emission
D.lora_emission = lambda w, fc, fs: (walks.append(w), orig(w, fc, fs))[1]
for path in sys.argv[2:]:
    t = time.time()
    cap = sigmf.load(path)
    x = np.asarray(cap.iq, np.complex64)
    walks.clear()
    D.detect_lora(sfft.fft(x, workers=2), cap.fs, cap.fc, bws=[(812.5e3, [5, 6, 7, 8])])
    for w in walks:
        out.write(json.dumps(dict(file=path, f=float(w["f_carrier"]), t_us=w["start_samp"] / w["ofs"] * 1e6, sf=w["sf"],
                                  pol=int(w["pol"]), n_pre=w["n_pre"], n_pay=w["n_pay"], snr=float(w["snr_db"]),
                                  pre_ratio=float(w["pre_ratio"]), pay_ratio=float(w["pay_ratio"]),
                                  sync=w["sync_vals"], vals=w["all_vals"], partial=bool(w.get("partial")))) + "\n")
    out.flush()
    print(f"{len(walks):3d} walks {time.time() - t:5.1f}s {path.split('/')[-1]}", flush=True)
