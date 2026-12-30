"""Measure the fixed pilot sign pattern (per (phase, carrier)) from one snapshot: our own reference."""
import sys, numpy as np
import frontend as fe
from cells import demod_block
Z, starts, p0, h = demod_block(sys.argv[1], 5.68e6)
pm = fe.pilot_mask(len(Z), p0)
pre = np.zeros(len(Z), bool)
for s in starts: pre[max(0, s - 4):s + 18] = True
sig = np.zeros(len(fe.KS))
for j in np.where(pm.any(0))[0]:
    r = ~pre & pm[:, j]
    sig[j] = np.sign(np.real(Z[r, j].mean()))
np.save('pilot_signs.npy', sig)
print('pilot carriers', int((sig != 0).sum()), '+', int((sig > 0).sum()), '-', int((sig < 0).sum()))
