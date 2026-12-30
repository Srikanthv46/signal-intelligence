import numpy as np
from frontend import KS, HALF, CONTINUAL
U = np.load('/private/tmp/claude-501/s/863311069888/scratchpad/U.npy')
n = np.arange(len(U)); pre = np.zeros(len(U), bool)
for s in (210, 636): pre[s-4:s+18] = True
def stat(Y, p): return np.abs(np.sum(Y**p, 0)) / np.sum(np.abs(Y)**p, 0)
A = U[~pre]
c = CONTINUAL + HALF
print('continual  p1', np.round(stat(A[:, c], 1), 2))
print('continual  p2', np.round(stat(A[:, c], 2), 2))
for ph, m in ((0, 4), (1, 28), (2, 20), (3, 12)):
    sel = (n % 4 == ph) & ~pre
    ks = KS[(KS % 32) == m]; ks = np.setdiff1d(ks, CONTINUAL)
    Y = U[sel][:, ks + HALF]
    print(ph, 'p1', np.round(stat(Y, 1), 2)); print(ph, 'p2', np.round(stat(Y, 2), 2))
    # time variation of pilot phase per carrier: first half vs second half
    h1 = Y[:len(Y)//2].mean(0); h2 = Y[len(Y)//2:].mean(0)
    print(ph, 'half-to-half phase deg', np.round(np.degrees(np.angle(h2*np.conj(h1)))).astype(int))
    break
