import sys, glob, numpy as np
import frontend as fe
from cells import demod_block
D = sys.argv[1]
for f in sorted(glob.glob(D + '/*/*.sigmf-data'))[:14]:
    Z, starts, p0, h = demod_block(f, 5.68e6)
    pm = fe.pilot_mask(len(Z), p0); ok = ~pm & ~np.isin(fe.KS, fe.EMPTY)[None, :]
    qp = np.array([np.abs(np.mean((Z[n, ok[n]] / np.abs(Z[n, ok[n]])) ** 4)) for n in range(len(Z))])
    for s in starts:
        f0 = s - 3
        if f0 < 0 or f0 + 426 > len(Z): continue
        sp = [n - f0 for n in range(f0 + 17, f0 + 426) if qp[n] > 0.65]
        print(f.split('/')[-1][16:26], 'frame at', f0, 'QPSK-like picture-region symbols:', sp, ' preamble qp', np.round(qp[f0:f0 + 18], 1).tolist()[:18])
