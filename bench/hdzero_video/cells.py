"""Our front end -> per-frame picture cells (decided 16-QAM point + confidence), in sending order."""
import sys, numpy as np
import frontend as fe
LV = np.array([-0.717, -0.330, 0.333, 0.725])
DATALINK = np.array([-9, -10, -11])

def demod_block(path, off):
    y = fe.load(path, off); t0, per, fc = fe.timing(y); X = fe.symbols(y, t0, per, fc); io = fe.integer_offset(X)
    U = fe.used(X, io)
    U0 = U * np.exp(-1j * fe.common_phase(U))[:, None]
    nc = np.abs(np.sum(U0[1:] * np.conj(U0[:-1]), 1)) / np.sqrt(np.sum(np.abs(U0[1:])**2, 1) * np.sum(np.abs(U0[:-1])**2, 1))
    sim = nc > 0.3                                   # symbol n similar to n+1
    # preamble runs: >= 10 consecutive similar pairs
    starts = []
    n = 0
    while n < len(sim):
        if sim[n]:
            m = n
            while m < len(sim) and sim[m]: m += 1
            if m - n >= 10: starts.append(n)
            n = m
        else:
            n += 1
    pre = np.zeros(len(U), bool)
    for s in starts: pre[max(0, s - 4):s + 18] = True
    # residual sample-clock error: the phase tilt across carriers drifts linearly in time; measure it per symbol
    # from the continual pilots (fixed values) and take it out before the channel is estimated
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[n] * w, rcond=None)[0][1] for n in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    # residual sample-clock error: the phase tilt across carriers drifts linearly in time; measure it per symbol
    # from the continual pilots (fixed values) and take it out before the channel is estimated
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[n] * w, rcond=None)[0][1] for n in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    # residual sample-clock error: the phase tilt across carriers drifts linearly in time; measure it per symbol
    # from the continual pilots (fixed values) and take it out before the channel is estimated
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[n] * w, rcond=None)[0][1] for n in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    # residual sample-clock error: the phase tilt across carriers drifts linearly in time; measure it per symbol
    # from the continual pilots (fixed values) and take it out before the channel is estimated
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[n] * w, rcond=None)[0][1] for n in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    # residual sample-clock error: the phase tilt across carriers drifts linearly in time; measure it per symbol
    # from the continual pilots (fixed values) and take it out before the channel is estimated
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[n] * w, rcond=None)[0][1] for n in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    # residual sample-clock error: the phase tilt across carriers drifts linearly in time; measure it per symbol
    # from the continual pilots (fixed values) and take it out before the channel is estimated
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[n] * w, rcond=None)[0][1] for n in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    # residual sample-clock error: the phase tilt across carriers drifts linearly in time; measure it per symbol
    # from the continual pilots (fixed values) and take it out before the channel is estimated
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[n] * w, rcond=None)[0][1] for n in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    # residual sample-clock error: the phase tilt across carriers drifts linearly in time; measure it per symbol
    # from the continual pilots (fixed values) and take it out before the channel is estimated
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[n] * w, rcond=None)[0][1] for n in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    # residual sample-clock error: the phase tilt across carriers drifts linearly in time; measure it per symbol
    # from the continual pilots (fixed values) and take it out before the channel is estimated
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[n] * w, rcond=None)[0][1] for n in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    # residual sample-clock error: the phase tilt across carriers drifts linearly in time; measure it per symbol
    # from the continual pilots (fixed values) and take it out before the channel is estimated
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[n] * w, rcond=None)[0][1] for n in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    h, sign, pj, pm_, p0, V = fe.pilot_channel(U, ~pre)
    Z = V / h[None, :]
    # channel from the pilots with their measured fixed signs (pilot_signs.npy): no square-root ambiguity, local
    # interpolation (follows the sharp notch), then per-carrier refinement from the decided cells (static channel)
    import os
    sref = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pilot_signs.npy'))
    pj2 = np.where(pm_.any(0) & (sref != 0))[0]
    hp = np.array([V[pm_[:, j], j].mean() * sref[j] for j in pj2])
    jj = np.arange(len(fe.KS))
    h = np.interp(jj, pj2, hp.real) + 1j * np.interp(jj, pj2, hp.imag)
    data = ~pm_ & ~pre[:, None]
    for _ in range(2):
        Z = V / h[None, :]
        I = np.argmin(np.abs(Z.real[..., None] - LV), -1); Q = np.argmin(np.abs(Z.imag[..., None] - LV), -1)
        S = LV[I] + 1j * LV[Q]
        for j in np.where(data.any(0))[0]:
            r = data[:, j]
            if r.sum() > 100:
                h[j] = np.sum(V[r, j] * np.conj(S[r, j])) / np.sum(np.abs(S[r, j]) ** 2)
    Z = V / h[None, :]
    return Z, starts, p0, h

def frame_cells(Z, run_start, p0, pre_len=17, back=3, frame=426):
    f0 = run_start - back
    rows = np.arange(f0 + pre_len, f0 + frame)
    if f0 < 0 or rows[-1] >= len(Z): return None
    pm = fe.pilot_mask(len(Z), p0)
    cells, conf, where = [], [], []
    order = np.argsort(-fe.KS)                       # highest carrier first
    excl = np.isin(fe.KS, np.concatenate([fe.EMPTY, DATALINK]))
    for n in rows:
        j = order[~pm[n, order] & ~excl[order]]
        z = Z[n, j]
        i = np.argmin(np.abs(z.real[:, None] - LV), 1); q = np.argmin(np.abs(z.imag[:, None] - LV), 1)
        cells.append(4 * i + q)
        # confidence: distance to the nearest decision boundary per dimension (boundaries 0 and +-0.53)
        b = np.array([-0.525, 0.0, 0.525])
        conf.append(np.minimum(np.abs(z.real[:, None] - b).min(1), np.abs(z.imag[:, None] - b).min(1)))
        where.append(np.stack([np.full(len(j), n), fe.KS[j]], 1))
    return np.concatenate(cells).astype(np.uint8), np.concatenate(conf), np.concatenate(where)

if __name__ == '__main__':
    Z, starts, p0, h = demod_block(sys.argv[1], float(sys.argv[2]))
    print('preamble runs at', starts, 'phase0', p0)
    for s in starts:
        r = frame_cells(Z, s, p0)
        if r is not None: print('frame at', s - 3, 'cells', len(r[0]), ' (Kepyur legacy frame: 334180)')
