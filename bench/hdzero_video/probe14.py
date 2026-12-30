import sys, numpy as np
import frontend as fe
from cells import demod_block, LV, DATALINK
Z, starts, p0, h = demod_block(sys.argv[1], 5.68e6)
k = np.fromfile(sys.argv[2], np.uint8)[:334180]
pm = fe.pilot_mask(len(Z), p0)
i = np.argmin(np.abs(Z.real[..., None] - LV), -1); q = np.argmin(np.abs(Z.imag[..., None] - LV), -1); lab = (4 * i + q).astype(np.uint8)
def score(first, excl, desc):
    f0 = starts[0] - 3
    order = np.argsort(-fe.KS) if desc else np.argsort(fe.KS)
    ex = np.isin(fe.KS, excl)
    o, keys = [], []
    n = f0 + first
    while sum(len(a) for a in o) < 334180 and n < len(Z):
        j = order[~pm[n, order] & ~ex[order]]
        o.append(lab[n, j]); keys.append(((n + p0) % 4) * 1024 + fe.KS[j] + 512); n += 1
    o = np.concatenate(o)[:334180]; keys = np.concatenate(keys)[:334180]
    # per key: the joint histogram our->their; explained fraction
    idx = keys.astype(np.int64) * 256 + o.astype(np.int64) * 16 + k
    cnt = np.bincount(idx, minlength=4096 * 256).reshape(4096, 16, 16)
    return cnt.max(2).sum() / 334180
for excl_name, excl in (('empty', fe.EMPTY), ('empty+dl', np.concatenate([fe.EMPTY, DATALINK]))):
    for desc in (True, False):
        for first in range(13, 22):
            s = score(first, excl, desc)
            if s > 0.3: print(excl_name, 'desc' if desc else 'asc', first, round(s, 3))

def per_carrier(first, excl, desc):
    f0 = starts[0] - 3
    order = np.argsort(-fe.KS) if desc else np.argsort(fe.KS)
    ex = np.isin(fe.KS, excl)
    o, keys, kc, sy = [], [], [], []
    n = f0 + first
    while sum(len(a) for a in o) < 334180 and n < len(Z):
        j = order[~pm[n, order] & ~ex[order]]
        o.append(lab[n, j]); keys.append(((n + p0) % 4) * 1024 + fe.KS[j] + 512); kc.append(fe.KS[j]); sy.append(np.full(len(j), n)); n += 1
    o = np.concatenate(o)[:334180]; keys = np.concatenate(keys)[:334180]; kc = np.concatenate(kc)[:334180]; sy = np.concatenate(sy)[:334180]
    idx = keys.astype(np.int64) * 256 + o.astype(np.int64) * 16 + k
    cnt = np.bincount(idx, minlength=4096 * 256).reshape(4096, 16, 16)
    best = cnt.argmax(2)
    ok = best[keys, o] == k
    for lo in range(-444, 445, 64):
        m = (kc >= lo) & (kc < lo + 64); print(f'  carriers {lo:4d}..{lo+63:4d}: {ok[m].mean():.2f}')
    for s0 in range(sy.min(), sy.max(), 50):
        m = (sy >= s0) & (sy < s0 + 50); print(f'  symbols {s0}..{s0+49}: {ok[m].mean():.2f}')
per_carrier(18, np.concatenate([fe.EMPTY, DATALINK]), True)
