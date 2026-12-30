import numpy as np
from frontend import KS, HALF, CONTINUAL
U = np.load('/private/tmp/claude-501/s/863311069888/scratchpad/U.npy')
n = np.arange(len(U))
pre = np.zeros(len(U), bool)
for s in (210, 636): pre[s-4:s+18] = True
for ph in range(4):
    sel = (n % 4 == ph) & ~pre
    Y = U[sel]
    r = np.abs(np.sum(Y**2, 0)) / np.sum(np.abs(Y)**2, 0)
    pil = KS[r > 0.5]
    sc = np.setdiff1d(pil, CONTINUAL)
    print(f'phase {ph}: {len(pil)} BPSK-like carriers; not continual: {len(sc)}; mod 32: {np.unique(sc % 32, return_counts=True)}')
# continual pilots: real or not? ratio
