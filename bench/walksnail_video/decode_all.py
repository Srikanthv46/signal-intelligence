"""Decode every snapshot of a Walksnail capture folder to per-bank records (bench, resumable).

usage: decode_all.py <capture_dir> <out_dir> [first last]
Writes <out_dir>/<snapshot>.json: per frame, per bank {seq, len, ok, hex}. Skips snapshots already done.
"""
import os, sys, glob, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run import *                     # front end, LDPC, records, OR
from interleaver import build_map, load_P

GATHER = build_map(load_P(OR + "decoder_tables.json.gz"))

def decode_snapshot(path):
    x, fs, fc = load(path)
    y = baseband(x, fs, 5805.0e6 + 32950 - fc)
    out = []
    for g0, c in frames(y):
        try:
            g, _ = refine(y, g0)
            R = rows(y, g, c)
            if R is None:
                continue
            Hall, lab = frame_channels2(R)
            S = np.array([decode_pair(R, Hall, p, (-1, 1) if lab[2*p][0] == 0 else (1, -1))[0] for p in range(25)])
            words, ok, its = banks(frame_llr(S), GATHER)
        except Exception as e:
            out.append({"row0": int(g0), "error": repr(e), "banks": []})
            continue
        recs = records(words)
        fr = {"row0": int(g), "cfo": float(c), "banks": []}
        for b in range(4):
            h = recs[b, 0, :8]
            same = bool(np.all(recs[b, :, :8] == h))
            ln = int.from_bytes(h[1:3].tobytes(), "big")
            offs = int.from_bytes(h[3:7].tobytes(), "big") // 32
            good = bool(ok[b].all() and same and h[7] == 0x5A)
            data = recs[b, :, 8:].tobytes()[offs:offs + ln] if good else b""
            fr["banks"].append({"ok": int(ok[b].sum()), "good": good, "seq": int(h[0]), "len": ln,
                                "hex": data.hex()})
        out.append(fr)
    return out

if __name__ == "__main__":
    cap, od = sys.argv[1], sys.argv[2]
    os.makedirs(od, exist_ok=True)
    files = sorted(glob.glob(cap + "/*/*.sigmf-data"))
    lo, hi = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, len(files))
    for i in range(lo, hi):
        name = os.path.basename(os.path.dirname(files[i]))
        dst = os.path.join(od, name + ".json")
        if os.path.exists(dst):
            continue
        t = time.time()
        res = decode_snapshot(files[i])
        json.dump({"index": i, "file": files[i], "frames": res}, open(dst + ".tmp", "w"))
        os.replace(dst + ".tmp", dst)
        nb = sum(b["good"] for f in res for b in f["banks"])
        print("%2d %s frames %d good banks %d/%d bytes %d  %.0f s" % (
            i, name, len(res), nb, 4*len(res), sum(len(b["hex"])//2 for f in res for b in f["banks"]), time.time()-t), flush=True)
