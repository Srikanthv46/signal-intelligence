"""Decode oracle for gt.py packets (bench 2026-12-23): the measured SX1280 long-interleaving layout (lora_phy.decode_li)
and the ExpressLRS OTA CRC seed (elrs.crc_init / parse). Only these two pure functions of the library are used; the
packet finding, alignment and symbol values come from gt.py.

    python oracle.py gt.jsonl [--offset 0]   -> per packet: best (OTA, CR) FEC-clean decode, CRC seed, SYNC fields
"""
import json
import sys
from collections import Counter

from spectrum_intel.receivers.rc_link import elrs as E
from spectrum_intel.receivers.rc_link import lora_phy as P

LAYOUTS = [("OTA4", 8, 6), ("OTA4", 8, 8), ("OTA8", 13, 8), ("OTA8", 13, 6)]


def decode(vals, sf, offset=0):
    """All layouts that decode FEC-clean (or the least-error one) -> list of dicts."""
    N = 1 << sf
    v = [(x + offset) % N for x in vals]
    out = []
    for ota, ln, cw in LAYOUTS:
        n = P.n_symbols_li(sf, ln, cw)
        if len(v) < n:
            continue
        d = P.decode_li(v[:n], sf, cw, ln)
        if not d:
            continue
        p = d["payload"]
        rec = dict(ota=ota, cw=cw, n_sym=n, payload=p.hex(), fec_err=d["fec_detected_errors"],
                   fec_corr=d["fec_corrected"], type=p[0] & 3)
        ci = E.crc_init(p)
        if ci:
            rec["init"] = ci[0]
        if rec["type"] == 2:
            q = E.parse(p)
            if q and q.get("crc_ok"):
                rec["sync"] = q["sync"]
                rec["ota_version"] = q["ota_version"]
        out.append(rec)
    return out


if __name__ == "__main__":
    off = int(sys.argv[sys.argv.index("--offset") + 1]) if "--offset" in sys.argv else 0
    stats = Counter()
    for l in open(sys.argv[1]):
        q = json.loads(l)
        ds = decode(q["vals"], q["sf"], off)
        clean = [d for d in ds if d["fec_err"] == 0]
        stats["n"] += 1
        stats["clean"] += bool(clean)
        best = clean[0] if clean else (min(ds, key=lambda d: d["fec_err"]) if ds else None)
        print(q["capture"][-17:], q["ch"], q["sf"], q["iq_inv"], q["sfd_us"], q["n_pre"], q["n_pay"], q["ppm"], q["pre_r"],
              None if best is None else (best["ota"], best["cw"], best["fec_err"], best["payload"],
                                          hex(best.get("init", 0)), best.get("sync")))
    print(dict(stats))
