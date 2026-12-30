"""Library rc_link detector on captures -> JSON lines, one per ExpressLRS / LoRa / FLRC emission (bench 2026-12-23).

    python lib_run.py --out file.jsonl <sigmf-data> [...]

Per capture also a {"capture":..., "s": run time} line. The link roles come from the plugin summary (as the report
carries them) -- each emission's decoded dict holds role / role_certainty after summarise().
"""
import argparse
import json
import os
import sys
import time

import numpy as np

from spectrum_intel.io import sigmf
from spectrum_intel.receivers.rc_link import detector as D
from spectrum_intel.receivers.rc_link.plugin import PLUGINS


def keep(e):
    l = e.label
    return "elrs" in l or "lora" in l or "flrc" in l


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("paths", nargs="+")
    a = ap.parse_args()
    with open(a.out, "a") as fo:
        for path in a.paths:
            c = sigmf.load(path)
            x = np.asarray(c.iq, np.complex64)
            t = time.time()
            em = D.detect(x, c.fs, c.fc)
            el = [e for e in em if keep(e)]
            summ = PLUGINS[0].summarise(el, None) if el else {}
            dt = time.time() - t
            cap = os.path.basename(os.path.dirname(path))
            fo.write(json.dumps(dict(capture=cap, path=path, s=round(dt, 2), n_all=len(em)), default=str) + "\n")
            for e in el:
                d = e.decoded or {}
                f = e.features
                fo.write(json.dumps(dict(
                    capture=cap, t0_us=round(e.start_us, 1), t1_us=round(e.end_us, 1), f_mhz=round(e.center_mhz, 4),
                    label=e.label, snr_db=e.snr_db, conf=e.confidence, iq_inv=f.get("iq_inverted"),
                    pre=f.get("preamble_syms"), pay=f.get("payload_syms"), modes=f.get("elrs_modes"),
                    ota=d.get("ota"), ptype=d.get("packet_type"), crc_ok=d.get("crc_ok"), crc_basis=d.get("crc_basis"),
                    role=d.get("role"), role_cert=d.get("role_certainty"), role_basis=d.get("role_basis"),
                    payload=d.get("payload_hex"), cfo_ppm=f.get("cfo_ppm")), default=str) + "\n")
            fo.flush()
            print(cap, f"{dt:.1f}s", len(el), file=sys.stderr, flush=True)
            del x, c


if __name__ == "__main__":
    main()
