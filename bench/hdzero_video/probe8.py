import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import frontend as fe
path, off = sys.argv[1], float(sys.argv[2])
y = fe.load(path, off); t0, per, fc = fe.timing(y); X = fe.symbols(y, t0, per, fc); io = fe.integer_offset(X)
U = fe.used(X, io)
nc = np.abs(np.sum(U[1:] * np.conj(U[:-1]), 1)) / np.sqrt(np.sum(np.abs(U[1:])**2, 1) * np.sum(np.abs(U[:-1])**2, 1))
pre = np.zeros(len(U), bool)
for s in np.where(nc > 0.3)[0]: pre[max(0, s - 4):s + 6] = True
h, sign, pj, pm, p0, V = fe.pilot_channel(U, ~pre)

Z = V / h[None, :]
p = np.array([V[pm[:, j], j].mean() for j in pj]) / h[pj]
print('pilot values / h: |imag| median %.3f, real median |.| %.3f, signs + %d - %d' % (np.median(np.abs(p.imag)), np.median(np.abs(p.real)), (sign > 0).sum(), (sign < 0).sum()))
data = ~pm & ~pre[:, None]; data[:, np.isin(fe.KS, fe.EMPTY)] = False
z = Z[data]
fig, ax = plt.subplots(1, 2, figsize=(14, 7))
ax[0].hist2d(z.real, z.imag, bins=300, range=[[-2, 2], [-2, 2]], cmap='magma', norm=matplotlib.colors.LogNorm()); ax[0].set_aspect('equal'); ax[0].set_title('all data cells, pilot channel (pilot = 1)')
ax[1].hist(z.real, bins=600, range=(-2, 2)); ax[1].set_title('real part')
plt.savefig('/private/tmp/claude-501/s/863311069888/scratchpad/const_all.png', dpi=60)
np.save('/private/tmp/claude-501/s/863311069888/scratchpad/Zp.npy', Z); np.save('/private/tmp/claude-501/s/863311069888/scratchpad/data.npy', data)
