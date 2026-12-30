import sys, numpy as np
import frontend as fe
path, off = sys.argv[1], float(sys.argv[2])
y = fe.load(path, off); t0, per, fc = fe.timing(y); X = fe.symbols(y, t0, per, fc); io = fe.integer_offset(X)
U = fe.used(X, io)
nc = np.abs(np.sum(U[1:] * np.conj(U[:-1]), 1)) / np.sqrt(np.sum(np.abs(U[1:])**2, 1) * np.sum(np.abs(U[:-1])**2, 1))
pre = np.zeros(len(U), bool)
for s in np.where(nc > 0.3)[0]: pre[max(0, s - 4):s + 6] = True
Z, h, pm, data, p0, a = fe.equalise_pilots(U, ~pre)
idx, err = fe.decide(Z); e2 = np.abs(err)**2
print(f'scale {a:.3f}  EVM {10*np.log10(e2[data].mean()):.1f} dB')
evm_c = np.array([e2[data[:, j], j].mean() if data[:, j].any() else np.nan for j in range(len(fe.KS))])
for lo, hi in ((-444, -300), (-300, -172), (-172, -60), (-60, 60), (60, 200), (200, 330), (330, 445)):
    s = (fe.KS >= lo) & (fe.KS < hi); print(f'  {lo:4d}..{hi:4d}: EVM {10*np.log10(np.nanmean(evm_c[s])):6.1f} dB')
np.save('/private/tmp/claude-501/s/863311069888/scratchpad/Z.npy', Z)
