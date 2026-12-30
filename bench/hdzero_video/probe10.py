import numpy as np
from scipy.special import erfc
import frontend as fe
Z = np.load('/private/tmp/claude-501/s/863311069888/scratchpad/Zp.npy'); data = np.load('/private/tmp/claude-501/s/863311069888/scratchpad/data.npy')
x = np.concatenate([Z[data].real, Z[data].imag])
lv = np.array([-0.67, -0.33, 0.33, 0.67])
for _ in range(10):                                      # k-means on the 4 levels
    a = np.argmin(np.abs(x[:, None] - lv), 1); lv = np.array([x[a == i].mean() for i in range(4)])
sig = np.sqrt(np.mean((x - lv[a]) ** 2))
print('levels', np.round(lv, 4), ' sigma per dimension %.4f' % sig)
Q = lambda t: 0.5 * erfc(t / np.sqrt(2))
fine_d = (lv[3] - lv[2]) / 2; sign_d = (lv[2] - lv[1]) / 2
print('fine-bit half spacing %.3f -> error %.2e per dimension;  sign-bit half spacing %.3f -> error %.2e' % (fine_d, Q(fine_d / sig), sign_d, Q(sign_d / sig)))
# per carrier sigma -> spread
sc = []
for j in range(Z.shape[1]):
    if data[:, j].sum() < 100: sc.append(np.nan); continue
    z = Z[data[:, j], j]; xx = np.concatenate([z.real, z.imag]); aa = np.argmin(np.abs(xx[:, None] - lv), 1)
    sc.append(np.sqrt(np.mean((xx - lv[aa]) ** 2)))
sc = np.array(sc); ok = ~np.isnan(sc)
fe_err = Q(fine_d / sc[ok]); print('per carrier sigma: 10/50/90 %%: %s ; mean fine-bit error over carriers %.2e; carriers above 1%%: %d of %d' % (np.round(np.percentile(sc[ok], [10, 50, 90]), 3), fe_err.mean(), (fe_err > 0.01).sum(), ok.sum()))
ks = fe.KS[ok][np.argsort(-sc[ok])[:12]]; print('worst carriers', np.sort(ks))
