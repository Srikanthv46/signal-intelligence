"""Grid search with bisection on FFmpeg failures; dims from argv JSON (bench).
usage: gridsearch3.py <tag> '<json: {"sizes":[[mcb,mtb,xtb],...], "extra":{key:[values]}, "qp":[lo,hi]}>'"""
import glob, sys, json, itertools, time
from chain import all_pics
import batchprobe as B
files = sorted(glob.glob('../../../tmp/walksnail_out/WALKSNAIL_*.json'))
pics = [p for _, p in all_pics(files)]
SL = [pics[i][0] for i in (0, 3, 8, 14, 22)]
tag, spec = sys.argv[1], json.loads(sys.argv[2])
ek = list(spec.get("extra", {})); ev = [spec["extra"][k] for k in ek]
qlo, qhi = spec.get("qp", [-26, 25])
cfgs = []
for (mcb, mtb, xtb), ti, ta, amp, sdh, tsk, cq, ex, q in itertools.product(
        spec["sizes"], range(4), range(4), (0, 1), (0, 1), (0, 1), (-1, 0, 1, 2, 3), itertools.product(*ev),
        range(qlo, qhi + 1)):
    if ti > 6 - mtb or ta > 6 - mtb or mtb >= mcb: continue
    if q < -26 - 6 * (dict(zip(ek, ex)).get('bitdepth', 8) - 8): continue
    cfgs.append(dict(sao=1, cabac_init=1, lf_across=1, mincb=mcb, mintb=mtb, maxtb=xtb, thd_inter=ti,
                     thd_intra=ta, amp=amp, sdh=sdh, tskip=tsk, cuqp=int(cq >= 0), cuqp_depth=max(cq, 0),
                     init_qp=q, **dict(zip(ek, ex))))
print("configs", len(cfgs), flush=True)
bad = 0
def evaluate(chunk):
    global bad
    r = B.run(chunk, SL[0])
    if r is not None: return list(zip(chunk, r))
    if len(chunk) == 1: bad += 1; return []
    h = len(chunk) // 2
    return evaluate(chunk[:h]) + evaluate(chunk[h:])
hits = []; t0 = time.time()
for i in range(0, len(cfgs), 400):
    for c, (m, e) in evaluate(cfgs[i:i + 400]):
        if e < 18: continue
        r2 = [B.run([c], S) for S in SL[1:]]
        r2 = [x[0] if x else [-1, -1] for x in r2]
        n = sum(x[1] >= 17 for x in r2)
        hits.append((n, c, [m, e], r2))
        if n >= 3: print("HIT", n, [m, e], r2, c, flush=True)
    if i % 20000 == 0: print(i, round(time.time() - t0), "bad", bad, flush=True)
hits.sort(key=lambda h: -h[0])
json.dump(hits, open('../../../tmp/walksnail_render/grid_%s.json' % tag, 'w'))
print("done", len(hits), "bad", bad, "best", hits[:3])
