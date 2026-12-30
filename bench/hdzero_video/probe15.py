import sys, numpy as np
import frontend as fe
from cells import demod_block, LV, DATALINK
exec(open('probe14.py').read().split("for excl_name")[0].split("Z, starts, p0, h = demod_block")[0])
Z, starts, p0, h = demod_block(sys.argv[1], 5.68e6)
k = np.fromfile(sys.argv[2], np.uint8)[:334180]
pm = fe.pilot_mask(len(Z), p0)
i = np.argmin(np.abs(Z.real[..., None] - LV), -1); q = np.argmin(np.abs(Z.imag[..., None] - LV), -1); lab = (4 * i + q).astype(np.uint8)
src = open('probe14.py').read(); exec(src[src.index('def score'):src.index('for excl_name')])
base = np.concatenate([fe.EMPTY, DATALINK])
res = []
# one extra excluded carrier
for c in [-211, -12, 4, -444, 444, -443, 443] + list(range(-20, 21)):
    if c in base or c in fe.CONT: continue
    res.append((score(18, np.append(base, c), True), f'+excl {c}'))
# one carrier of the base put back
for c in base:
    res.append((score(18, base[base != c], True), f'include {c}'))
for s, n in sorted(res, reverse=True)[:6]: print(round(s, 3), n)
