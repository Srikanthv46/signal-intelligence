import sys, itertools, numpy as np
import frontend as fe
from cells import demod_block, LV, DATALINK
Z, starts, p0, h = demod_block(sys.argv[1], 5.68e6)
k = np.fromfile(sys.argv[2], np.uint8)[:334180].astype(np.int64)
pm = fe.pilot_mask(len(Z), p0)
I = np.argmin(np.abs(Z.real[..., None] - LV), -1); Q = np.argmin(np.abs(Z.imag[..., None] - LV), -1)
bits = np.stack([(I >= 2), (Q >= 2), (I == 0) | (I == 3), (Q == 0) | (Q == 3)], -1).astype(np.int64)  # Isign Qsign Iouter Qouter
def stream(first, excl, desc, shift=0):
    f0 = starts[0] - 3; ex = np.isin(fe.KS, excl); order = np.argsort(-fe.KS) if desc else np.argsort(fe.KS)
    b, keys, tot, n = [], [], 0, f0 + first
    while tot < 334180 and n < len(Z):
        j = order[~pm[n, order] & ~ex[order]]
        b.append(bits[n, j]); keys.append(((n + p0) % 4) * 1024 + fe.KS[j] + 512); tot += len(j); n += 1
    return np.concatenate(b)[:334180], np.concatenate(keys)[:334180]
def score(b, keys, perm):
    w = sum(b[:, perm[t]] << (3 - t) for t in range(4))
    x = w ^ k
    cnt = np.bincount(keys * 16 + x, minlength=4096 * 16).reshape(4096, 16)
    return cnt.max(1).sum() / len(k), cnt.argmax(1)
res = []
for excl_name, excl in []: # (('empty+dl', np.concatenate([fe.EMPTY, DATALINK])), ('empty', fe.EMPTY)):
    for desc in (True, False):
        for first in range(15, 21):
            b, keys = stream(first, excl, desc)
            for perm in itertools.permutations(range(4)):
                s, _ = score(b, keys, perm)
                res.append((s, excl_name, desc, first, perm))
#for r in sorted(res, reverse=True)[:6]: print(round(r[0], 4), r[1:])
b, keys = stream(18, np.concatenate([fe.EMPTY, DATALINK]), True)
perm = (3, 2, 1, 0)
s, xbest = score(b, keys, perm)
w = sum(b[:, perm[t]] << (3 - t) for t in range(4)); ok = (w ^ xbest[keys]) == k
# per symbol position along the stream
pos = np.arange(len(k)) // 823
for s0 in range(0, pos.max() + 1, 20): print(f'stream symbol {s0:3d}: {ok[(pos >= s0) & (pos < s0 + 20)].mean():.2f}')
# per bit agreement
x = w ^ xbest[keys] ^ k
for t in range(4): print('bit', t, 'disagree %.3f' % ((x >> (3 - t)) & 1).mean())
print('--- shift scan (cells), mapping from the good region')
L = len(k)
for s0 in (10, 50, 90, 100, 300, 320, 360, 400):
    wi = np.where((pos >= s0) & (pos < s0 + 6))[0]
    best = (0, 0)
    for d in range(-3000, 3001):
        ww = wi + d; m = (ww >= 0) & (ww < L)
        a = np.mean((w[wi[m]] ^ xbest[keys[wi[m]]]) == k[ww[m]])
        if a > best[0]: best = (a, d)
    print(f'stream symbol {s0}: best shift {best[1]:+d} cells, agreement {best[0]:.2f}')
print('--- per stream symbol: which shift (-823/0/+823) agrees')
f0 = starts[0] - 3
for s in list(range(95, 115)) + list(range(288, 306)):
    wi = np.where(pos == s)[0]; r = []
    for d in (823, 0, -823):
        ww = wi + d; m = (ww >= 0) & (ww < L); r.append(np.mean((w[wi[m]] ^ xbest[keys[wi[m]]]) == k[ww[m]]))
    print(f'stream {s} (frame symbol {s + 18}, block symbol {f0 + 18 + s}): +823 {r[0]:.2f}  0 {r[1]:.2f}  -823 {r[2]:.2f}')
