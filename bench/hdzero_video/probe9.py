import sys, numpy as np
import frontend as fe
path, off = sys.argv[1], float(sys.argv[2])
y = fe.load(path, off); t0, per, fc = fe.timing(y); X = fe.symbols(y, t0, per, fc); io = fe.integer_offset(X)
U = fe.used(X, io); U = U * np.exp(-1j * fe.common_phase(U))[:, None]
nc = np.abs(np.sum(U[1:] * np.conj(U[:-1]), 1)) / np.sqrt(np.sum(np.abs(U[1:])**2, 1) * np.sum(np.abs(U[:-1])**2, 1))
pre = np.zeros(len(U), bool)
for s in np.where(nc > 0.3)[0]: pre[max(0, s - 4):s + 6] = True
p0 = fe.scattered_phase(U, ~pre); pm = fe.pilot_mask(len(U), p0); pm[pre] = False
pj = np.where(pm.any(0))[0]; ks = fe.KS[pj]
ref = np.array([U[pm[:, j], j].mean() for j in pj])
print('pilot carriers', len(pj), 'spacing', np.unique(np.diff(ks), return_counts=True))
# remove the linear phase of the window advance (8 samples were already compensated) -- check residual slope
for m in (1, 2, 4, 8):
    r = ref ** m / np.abs(ref) ** (m - 1)
    d = r[1:] * np.conj(r[:-1])
    print(f'power {m}: neighbour coherence {np.abs(d.sum()) / np.abs(d).sum():.3f}   mean step {np.degrees(np.angle(d.sum())) / m:.1f} deg')
# scattered vs continual: are scattered values at the same carrier the same each cycle? (yes: p1 ~1). Amplitude ratio pilots vs data
data = ~pm & ~pre[:, None]
print('pilot |ref| median', np.median(np.abs(ref)), ' data rms median', np.median(np.sqrt(np.mean(np.abs(U[~pre]) ** 2, 0))))
