"""Run rc_link detect() on 2.4 GHz captures and summarise ExpressLRS decoding / roles (bench 2026-12-08).
Usage: survey.py OUT.jsonl META [META ...]"""
import json, sys
import numpy as np
from spectrum_intel.io import sigmf
from spectrum_intel.receivers.rc_link import detector as D

out = open(sys.argv[1], "a")
for path in sys.argv[2:]:
    cap = sigmf.load(path)
    for e in D.detect(np.asarray(cap.iq, np.complex64), cap.fs, cap.fc):
        if e.features.get("modulation") != "lora":
            continue
        d = e.decoded or {}
        out.write(json.dumps(dict(file=path, label=e.label, f=e.center_mhz, t=e.start_us, sf=e.features.get("sf"),
                                  n_pay=e.features.get("payload_syms"), cands=len(e.features.get("elrs_ota_candidates") or []),
                                  crc_basis=d.get("crc_basis"), crc_ok=d.get("crc_ok"), ptype=d.get("packet_type"),
                                  role=d.get("role"), cert=d.get("role_certainty"), mode=d.get("air_mode"),
                                  fields=d.get("fields"), ppm=e.features.get("cfo_ppm"))) + "\n")
    out.flush()
    print(path.split("/")[-1], flush=True)
