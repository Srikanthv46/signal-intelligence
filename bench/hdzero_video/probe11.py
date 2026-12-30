import numpy as np
Z = np.load('/private/tmp/claude-501/s/863311069888/scratchpad/Zp.npy'); data = np.load('/private/tmp/claude-501/s/863311069888/scratchpad/data.npy')
lv = np.array([-0.717, -0.330, 0.333, 0.725])
def sig(z):
    x = np.concatenate([z.real, z.imag]); a = np.argmin(np.abs(x[:, None] - lv), 1); return np.sqrt(np.mean((x - lv[a]) ** 2))
s = np.array([sig(Z[n, data[n]]) if data[n].any() else np.nan for n in range(len(Z))])
ok = ~np.isnan(s)
print('per-symbol sigma percentiles 10/50/90/99:', np.round(np.nanpercentile(s, [10, 50, 90, 99]), 3))
bad = np.where(s > 0.2)[0]; print('symbols with sigma > 0.2:', len(bad), bad[:60])
