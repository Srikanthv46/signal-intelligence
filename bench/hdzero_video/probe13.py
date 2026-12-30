import sys, numpy as np, collections
from cells import demod_block, frame_cells
Z, starts, p0, h = demod_block(sys.argv[1], 5.68e6)
ours, conf, where = frame_cells(Z, starts[0], p0)
k = np.fromfile(sys.argv[2], np.uint8)
print('kepyur bytes', len(k), 'values', np.unique(k)[:20])
k = k[:334180]; o = ours[:334180]; ph = (where[:334180, 0] + p0) % 4; kk = where[:334180, 1]
# for each (phase, carrier) the mapping our label -> their value should be a fixed permutation (XOR pattern)
agree = 0; tot = 0; perms = {}
for key in set(zip(ph.tolist(), kk.tolist())):
    m = (ph == key[0]) & (kk == key[1])
    pairs = collections.Counter(zip(o[m].tolist(), k[m].tolist()))
    best = {}
    for (a, b), c in pairs.most_common():
        if a not in best: best[a] = b
    perms[key] = best
    agree += sum(c for (a, b), c in pairs.items() if best.get(a) == b); tot += m.sum()
print('cells explained by a fixed per-(phase,carrier) mapping: %.3f' % (agree / tot))
# is the mapping an XOR of a global label map? test: their = g(our) ^ x
