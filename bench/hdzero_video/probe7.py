import sys, time, numpy as np
import frontend as fe
path, off = sys.argv[1], float(sys.argv[2])
t = time.time()
y = fe.load(path, off); t0, per, fc = fe.timing(y); X = fe.symbols(y, t0, per, fc); io = fe.integer_offset(X)
U = fe.used(X, io)
nc = np.abs(np.sum(U[1:] * np.conj(U[:-1]), 1)) / np.sqrt(np.sum(np.abs(U[1:])**2, 1) * np.sum(np.abs(U[:-1])**2, 1))
pre = np.zeros(len(U), bool)
for s in np.where(nc > 0.3)[0]: pre[max(0, s - 4):s + 6] = True
Z0, href, pm, data, p0, _ = fe.equalise_pilots(U, ~pre)
V = Z0 * href[None, :]          # undo the pilot channel: V = common-phase-corrected cells
w, met, c0, tmax = fe.lattice_channel(V, data, href)
print(f'global scale {c0:.3f} (lattice fit {tmax:.2f}); carriers fitted {np.sum(met > 0.3)} / {np.sum(data.any(0))}')
w = fe.unwrap90(w, met)
hs = fe.smooth_channel(w)
for name, Z in (('per-carrier', V * w[None, :]), ('smoothed', V / hs[None, :])):
    idx, err = fe.decide(Z); e2 = np.abs(err)**2
    evm_c = np.array([e2[data[:, j], j].mean() if data[:, j].any() else np.nan for j in range(len(fe.KS))])
    print(f'{name}: EVM {10*np.log10(e2[data].mean()):.1f} dB  ' + ' '.join(f'{lo}..{hi}:{10*np.log10(np.nanmean(evm_c[(fe.KS>=lo)&(fe.KS<hi)])):.1f}' for lo, hi in ((-444,-300),(-300,-172),(-172,-60),(-60,60),(60,200),(200,330),(330,445))))
print('time', round(time.time() - t, 1), 's')
np.save('/private/tmp/claude-501/s/863311069888/scratchpad/Z.npy', V / hs[None, :])
