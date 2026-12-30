"""Random search incl. block sizes, scored by parse depth + end-of-slice alignment (bench)."""
import glob, random, sys, time, json
from chain import all_pics
import ctbprobe as P
files = sorted(glob.glob('../../../tmp/walksnail_out/WALKSNAIL_*.json'))
pics = [p for _, p in all_pics(files)]
cases = [(pics[0], 0), (pics[3], 1), (pics[5], 0)]
starts = [dict(sao=0, cabac_init=1, chroma_qp=1), dict(sao=0, cabac_init=0, chroma_qp=1),
          dict(sao=0, cabac_init=0, dbk_override=1), dict(sao=1, cabac_init=1, lf_across=1),
          dict(sao=1, cabac_init=1, wpp=1), dict(sao=0, cabac_init=0, chroma_qp=1, wpp=1)]
FR = (0.3, 0.6, 0.9, 0.985)
random.seed(int(sys.argv[1])); N = int(sys.argv[2])
res = []
for it in range(N):
    mintb = random.choice((2, 2, 3)); maxtb = random.choice([t for t in (3, 4, 5) if t > mintb])
    mincb = random.choice((3, 3, 4, 5))
    c = dict(random.choice(starts), amp=random.randint(0, 1), thd_inter=random.randint(0, 3),
             thd_intra=random.randint(0, 3), sdh=random.randint(0, 1), tskip=random.randint(0, 1),
             cuqp=random.randint(0, 1), cuqp_depth=random.randint(0, 3), init_qp=random.randint(-14, 14),
             mincb=mincb, mintb=mintb, maxtb=maxtb)
    r = P.probe(c, cases, FR)
    s = sum(x >= 0 for x in r) + 2 * sum(r[i] >= 17 for i in range(3, len(r), 4))
    res.append((s, r, c))
    if s >= 7: print(s, r, c, flush=True)
res.sort(key=lambda b: -b[0])
json.dump(res[:30], open('../../../tmp/walksnail_render/rs2_%s.json' % sys.argv[1], 'w'))
print("top", *res[:5], sep="\n")
