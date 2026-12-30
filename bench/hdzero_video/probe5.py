import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import frontend as fe
Z = np.load('/private/tmp/claude-501/s/863311069888/scratchpad/Z.npy')
fig, ax = plt.subplots(2, 3, figsize=(15, 10))
for a, k in zip(ax.ravel(), (250, 300, 380, -390, 100, -150)):
    j = k + fe.HALF; z = Z[:, j]
    a.hist2d(z.real, z.imag, bins=120, range=[[-1.6, 1.6], [-1.6, 1.6]], cmap='magma'); a.set_title(f'carrier {k}'); a.set_aspect('equal')
plt.tight_layout(); plt.savefig('/private/tmp/claude-501/s/863311069888/scratchpad/const.png', dpi=60)
