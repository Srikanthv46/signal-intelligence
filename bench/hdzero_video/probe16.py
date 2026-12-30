import sys, numpy as np
import frontend as fe
from cells import demod_block, LV, DATALINK
Z, starts, p0, h = demod_block(sys.argv[1], 5.68e6)
k = np.fromfile(sys.argv[2], np.uint8)[:334180]
pm = fe.pilot_mask(len(Z), p0)
i = np.argmin(np.abs(Z.real[..., None] - LV), -1); q = np.argmin(np.abs(Z.imag[..., None] - LV), -1); lab = (4 * i + q).astype(np.uint8)
base = np.concatenate([fe.EMPTY, DATALINK]); ex = np.isin(fe.KS, base); order = np.argsort(-fe.KS)
f0 = starts[0] - 3; o, keys, sy = [], [], []
for n in range(f0 + 18, f0 + 426):
    j = order[~pm[n, order] & ~ex[order]]
    o.append(lab[n, j]); keys.append(((n + p0) % 4) * 1024 + fe.KS[j] + 512); sy.append(np.full(len(j), n))
o = np.concatenate(o); keys = np.concatenate(keys); sy = np.concatenate(sy)
# mapping learned on the well-aligned middle (symbols 380..480)
m = (sy >= 380) & (sy < 480)
idx = keys[m].astype(np.int64) * 256 + o[m].astype(np.int64) * 16 + k[np.where(m)[0]]
best = np.bincount(idx, minlength=4096 * 256).reshape(4096, 16, 16).argmax(2)
L = len(k)
for s0 in range(f0 + 18, f0 + 426, 25):
    w = np.where((sy >= s0) & (sy < s0 + 4))[0]
    w = w[w < L]
    sc = []
    for d in range(-60, 61):
        ww = w + d; ok = (ww >= 0) & (ww < L)
        sc.append(np.mean(best[keys[w[ok]], o[w[ok]]] == k[ww[ok]]))
    d = np.argmax(sc) - 60; print(f'symbol {s0}: shift {d:+d} cells (match {max(sc):.2f})')
