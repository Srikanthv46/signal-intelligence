"""Random search of CTB-parsing parameters, scored by how far into the slice the parser reads (bench)."""
import glob, random, json, sys, time
from chain import all_pics
import ctbprobe as P
files = sorted(glob.glob('../../../tmp/walksnail_out/WALKSNAIL_*.json'))
pics = [p for _, p in all_pics(files)]
cases = [(pics[0], 0), (pics[3], 1)]
starts = [dict(sao=0, cabac_init=1, chroma_qp=1), dict(sao=0, cabac_init=0, chroma_qp=1),
          dict(sao=0, cabac_init=0, dbk_override=1), dict(sao=1, cabac_init=1, lf_across=1),
          dict(sao=1, cabac_init=1, wpp=1), dict(sao=0, cabac_init=0, chroma_qp=1, wpp=1)]
FR = (0.1, 0.3, 0.6, 0.9)
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
best = []
t0 = time.time()
for it in range(int(sys.argv[2]) if len(sys.argv) > 2 else 200):
    c = dict(random.choice(starts), amp=random.randint(0, 1), thd_inter=random.randint(0, 3),
             thd_intra=random.randint(0, 3), sdh=random.randint(0, 1), tskip=random.randint(0, 1),
             cuqp=random.randint(0, 1), cuqp_depth=random.randint(0, 3), init_qp=random.randint(-14, 14),
             strong=random.randint(0, 1), tmvp=0)
    r = P.probe(c, cases, FR)
    s = sum(x >= 0 for x in r)
    best.append((s, r, c))
    if s >= 5: print(s, r, c, flush=True)
best.sort(key=lambda b: -b[0])
print("time", round(time.time() - t0), "top", best[:5])
