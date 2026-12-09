"""Bench 2026-12-08: per FEC-clean ExpressLRS candidate, the facts a single packet carries (CRC seed, IQ polarity,
payload, ppm) next to its link-verified role, to test single-packet role rules. Usage: single.py OUT.jsonl FILES..."""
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
        for c in e.features.get("elrs_ota_candidates") or []:
            out.write(json.dumps(dict(file=path, t=e.start_us, f=e.center_mhz, sf=e.features.get("sf"),
                                      inv=bool(e.features.get("iq_inverted")), ppm=e.features.get("cfo_ppm"),
                                      snr=e.features.get("snr_db"), modes=c["modes"], init=c["init"], bits=c["bits"],
                                      payload=c["payload_hex"], basis=d.get("crc_basis"), role=d.get("role"),
                                      label=e.label)) + "\n")
        if d.get("packet_type") == "SYNC" and d.get("crc_ok"):
            out.write(json.dumps(dict(file=path, t=e.start_us, sync=d.get("sync"), inv=bool(e.features.get("iq_inverted")),
                                      label=e.label)) + "\n")
    out.flush()
