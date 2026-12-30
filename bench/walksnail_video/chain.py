"""Chain all complete received pictures (time order) with renumbered POCs and decode (bench)."""
import json, glob, sys, os
import numpy as np, cv2
from render import pictures, chained, decode
OUT = "../../../tmp/walksnail_render/"

def all_pics(files):
    pics = []
    for f in files:
        js = json.load(open(f))
        pics += [(os.path.basename(f)[19:35], p) for p in pictures([js])]
    return pics

if __name__ == "__main__":
    files = sorted(glob.glob("../../../tmp/walksnail_out/WALKSNAIL_*.json"))
    tagged = all_pics(files)
    print("snapshots", len(files), "complete pictures", len(tagged))
    cands = json.load(open(OUT + "sweep.json"))
    cands = [c for _, _, c in cands[:int(sys.argv[1]) if len(sys.argv) > 1 else 6]]
    for ci, c in enumerate(cands):
        pref = OUT + "chain%d" % ci
        for f in glob.glob(pref + "_*.png"): os.remove(f)
        n, err = decode(chained(c, [p for _, p in tagged]), pref)
        ims = [cv2.imread(pref + "_%02d.png" % i) for i in range(n)]
        if not ims: print(ci, "no frames"); continue
        # stability: mean abs change between consecutive outputs; flatness of the last
        d = [float(np.mean(abs(ims[i].astype(int) - ims[i-1]))) for i in range(1, len(ims))]
        last = ims[-1].astype(float)
        print(ci, c, "frames", n, "mean change %.1f" % np.mean(d) if d else "", "last std %.1f" % last.std())
