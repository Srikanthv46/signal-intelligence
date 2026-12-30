import sys, numpy as np
import frontend as fe
from cells import demod_block
Z, starts, p0, h = demod_block(sys.argv[1], 5.68e6)
pm = fe.pilot_mask(len(Z), p0); ok = ~pm & ~np.isin(fe.KS, fe.EMPTY)[None, :]
for n in (339, 340, 341, 530, 531, 532, 214):
    z = Z[n, ok[n]]
    r = np.abs(z); qp = np.abs(np.mean((z / r) ** 4))
    print(n, 'rms %.2f  |z| spread %.2f  QPSK-ness %.2f  corr with prev %.2f' % (np.sqrt(np.mean(r**2)), r.std() / r.mean(), qp,
          np.abs(np.vdot(Z[n - 1, ok[n]], z)) / np.linalg.norm(z) / np.linalg.norm(Z[n - 1, ok[n]])))
print('similarity 340 vs 531: %.2f' % (np.abs(np.vdot(Z[340, ok[340]], Z[531, ok[340]])) / np.linalg.norm(Z[340, ok[340]]) / np.linalg.norm(Z[531, ok[340]])))
