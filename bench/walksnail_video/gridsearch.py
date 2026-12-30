"""Grid search of CTB-parsing parameters (slice-header family 2 fixed) with the batched probe (bench).
usage: gridsearch.py <stage>   stage 1: min CB 8, TB 4..32; stage 2: other block sizes."""
import glob, sys, json, itertools, time
from chain import all_pics
import batchprobe as B
files = sorted(glob.glob('../../../tmp/walksnail_out/WALKSNAIL_*.json'))
pics = [p for _, p in all_pics(files)]
S0, S1, S2, S3, S4 = pics[0][0], pics[3][0], pics[8][0], pics[14][0], pics[22][0]
stage = int(sys.argv[1])
sizes = [(3, 2, 5)] if stage == 1 else [(m, a, b) for m in (3, 4, 5) for a, b in ((2, 5), (2, 4), (2, 3), (3, 5), (3, 4))
                                         if (m, a, b) != (3, 2, 5)]
cfgs = []
for (mcb, mtb, xtb), ti, ta, amp, sdh, tsk, cq, q in itertools.product(
        sizes, range(4), range(4), (0, 1), (0, 1), (0, 1), (-1, 0, 1, 2, 3), range(-26, 26)):
    if ti > 6 - mtb or ta > 6 - mtb: continue
    cfgs.append(dict(sao=1, cabac_init=1, lf_across=1, mincb=mcb, mintb=mtb, maxtb=xtb, thd_inter=ti,
                     thd_intra=ta, amp=amp, sdh=sdh, tskip=tsk, cuqp=int(cq >= 0), cuqp_depth=max(cq, 0), init_qp=q))
print("configs", len(cfgs), flush=True)
hits = []; t0 = time.time()
for i in range(int(sys.argv[2]) if len(sys.argv) > 2 else 0, len(cfgs), 400):
    chunk = cfgs[i:i + 400]
    r = B.run(chunk, S0)
    if r is None: print("frame count mismatch at", i, flush=True); continue
    for c, (m, e) in zip(chunk, r):
        if e >= 18:
            r2 = [B.run([c], S) for S in (S1, S2, S3, S4)]
            r2 = [x[0] if x else [-1, -1] for x in r2]
            n = sum(x[1] >= 17 for x in r2)
            hits.append((c, [m, e], r2))
            if n >= 3: print("HIT", n, [m, e], r2, c, flush=True)
    if i % 8000 == 0: print(i, round(time.time() - t0), flush=True)
json.dump(hits, open('../../../tmp/walksnail_render/grid%d.json' % stage, 'w'))
print("done", len(hits))
