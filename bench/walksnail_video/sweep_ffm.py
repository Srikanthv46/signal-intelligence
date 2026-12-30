"""Search CTB-parsing SPS/PPS fields by FFmpeg error count over all complete received pictures (bench)."""
import json, glob, subprocess, sys, os, tempfile, itertools
from chain import all_pics
from render import stream

HERE = os.path.dirname(os.path.abspath(__file__))
files = sorted(glob.glob(HERE + "/../../../tmp/walksnail_out/WALKSNAIL_*.json"))
pics = [p for _, p in all_pics(files)]
TMP = tempfile.mktemp(suffix=".hevc")

def errors(c):
    open(TMP, "wb").write(stream(c, pics))
    p = subprocess.run([HERE + "/ffm.sh", "-loglevel", "error", "-i", TMP, "-f", "null", "-"],
                       capture_output=True, text=True)
    lines = [l for l in p.stderr.splitlines() if "Could not find ref" not in l and l.strip()]
    return sum("undecodable" in l or "invalid" in l.lower() or "outside" in l or "rror" in l for l in lines), lines

# header-consistent starting points (from spsearch2): (sao, cabac_init, chroma_qp, dbk_override, lf_across)
starts = [dict(sao=0, cabac_init=1, chroma_qp=1), dict(sao=0, cabac_init=0, chroma_qp=1),
          dict(sao=0, cabac_init=0, dbk_override=1), dict(sao=1, cabac_init=1, lf_across=1),
          dict(sao=1, cabac_init=1, wpp=1), dict(sao=0, cabac_init=0, chroma_qp=1, wpp=1)]
space = dict(amp=(0, 1), thd_inter=(0, 1, 2, 3), thd_intra=(0, 1, 2, 3), sdh=(0, 1), tskip=(0, 1),
             cuqp=(0, 1), cuqp_depth=(0, 1, 2, 3))
print("pictures", len(pics), "slices", sum(len(p) for p in pics))
best_all = []
for s in starts:
    c = dict(s, nref=1, amp=0, thd_inter=1, thd_intra=1, sdh=1, tskip=0, cuqp=1, cuqp_depth=0)
    e, _ = errors(c)
    for rnd in range(3):
        changed = False
        for k, vals in space.items():
            for v in vals:
                if v == c[k]: continue
                t = dict(c, **{k: v}); et, _ = errors(t)
                if et < e: c, e, changed = t, et, True
        if not changed or e == 0: break
    print(e, c, flush=True)
    best_all.append((e, c))
best_all.sort(key=lambda r: r[0])
json.dump(best_all, open(HERE + "/../../../tmp/walksnail_render/ffm_best.json", "w"))
e, c = best_all[0]
print("BEST", e, c)
print("\n".join(errors(c)[1][:10]))
