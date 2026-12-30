"""HDZero front end with a time-varying channel per carrier (study 2026-12-09, bench README "Time-varying channel").

demod_iq(y27) -> Z, starts, p0, h, H   (y27: the link at 27 MSps, centred; H: symbols x 889 channel used)
demod_block(path, off) -> Z, starts, p0, h        (a 61.44 MSps ci16 file, link at offset off Hz)
demod_block(path, off, return_H=True) -> Z, starts, p0, h, H

Steps after cells.demod_block's front end (timing, residual tilt, pilot_channel, static channel):
 1. data rows = not the preamble runs and not training copies (correlation with any preamble row >= 0.3);
 2. static channel h0 exactly as cells.demod_block (its per-carrier quadrant is kept as the convention);
    pilot grid: per pilot carrier, triangular time average (+-W symbols) of V * pilot sign, made continuous
    across carriers, linear interpolation per symbol, quadrant per carrier from h0 -> Hp (follows the moving
    notch, cannot slip 90 degrees);
 3. decisions on V / Hp, then per carrier DD channel over +-L symbols (pilots with their known sign + decided
    data cells; the cell's own value left out), 2 iterations;
 4. guard: where the DD channel departs > 45 degrees from Hp (16-QAM 90-degree slip) or has < 4 references,
    Hp is used.
Measured (scratch fe_study/ev2.py, held-out pilots, 60-symbol windows): 160523_901 fade-region predicted cell error
33 % -> 18 %, all carriers 11.9 % -> 6.3 %; 160521_010 fade 5.3 % -> 2.9 %, all 3.35 % -> 1.9 %.
"""
import os
import numpy as np
import frontend as fe

LV = np.array([-0.717, -0.330, 0.333, 0.725])
_HERE = os.path.dirname(os.path.abspath(__file__))
_SREF = np.load(os.path.join(_HERE, 'pilot_signs.npy'))


def _decide(Z):
    I = np.argmin(np.abs(Z.real[..., None] - LV), -1); Q = np.argmin(np.abs(Z.imag[..., None] - LV), -1)
    return LV[I] + 1j * LV[Q]


def _win_sum(A, L):
    c = np.concatenate([np.zeros((1,) + A.shape[1:], A.dtype), np.cumsum(A, 0)])
    n = np.arange(A.shape[0])
    return c[np.clip(n + L + 1, 0, A.shape[0])] - c[np.clip(n - L, 0, A.shape[0])]


def _pilot_grid(V, pm, sref, W, h_static, loo=False):
    """Pilot-only channel per (symbol, carrier). Per pilot carrier: triangular time average (+-W symbols) of
    V * pilot sign. The sign table puts 180-degree steps into the pilot channel (between pilots -356/-348 and
    428/436, all snapshots of 2026-12-09), so the pilot channels are first made continuous across carriers
    (sequential sign unwrap of their block means), interpolated linearly per symbol, and each carrier then takes
    the quadrant (1, j, -1, -j) that matches the static channel h_static (the convention of cells.demod_block)."""
    nsym, nc = V.shape
    pj = np.where(pm.any(0) & (sref != 0))[0]
    n = np.arange(nsym)
    Hp = np.zeros((nsym, len(pj)), complex)
    for a, j in enumerate(pj):
        r = np.where(pm[:, j])[0]
        g = V[r, j] * sref[j]
        wgt = np.maximum(0, 1 - np.abs(n[:, None] - r[None, :]) / (W + 1))
        if loo:                                           # evaluation only: a pilot cell not in its own estimate
            wgt[r, np.arange(len(r))] = 0
        s = wgt.sum(1); nz = s > 0
        Hp[nz, a] = (wgt[nz] @ g) / s[nz]
        if (~nz).any():                                   # gaps (preamble runs): nearest pilots, linear
            Hp[~nz, a] = np.interp(n[~nz], r, g.real) + 1j * np.interp(n[~nz], r, g.imag)
    m = Hp.mean(0)
    for a in range(1, len(pj)):                           # continuity across pilot carriers
        if np.real(m[a] * np.conj(m[a - 1])) < 0:
            m[a:] *= -1; Hp[:, a:] *= -1
    jj = np.arange(nc)
    Hc = np.array([np.interp(jj, pj, Hp[k].real) + 1j * np.interp(jj, pj, Hp[k].imag) for k in range(nsym)])
    q = np.exp(0.5j * np.pi * np.arange(4))
    qi = np.argmax(np.real(q[:, None] * (Hc.mean(0) * np.conj(h_static))[None, :]), 0)
    # the static channel is garbage where its pilot interpolation crosses a sign step (carrier -352, 432/433):
    # a carrier's quadrant = the majority of its +-4 neighbours (piecewise constant between the steps)
    qs = qi.copy()
    for k in range(nc):
        w = qi[max(0, k - 4):k + 5]; c = np.bincount(w, minlength=4)
        if c.max() > c[qi[k]] + 1: qs[k] = c.argmax()
    qj = q[qs]
    return Hc * qj[None, :], qj


def _static(V, pm, pre, sref):
    """cells.demod_block's static channel (pilot interpolation + per-carrier DD refinement, 2 passes)."""
    pj2 = np.where(pm.any(0) & (sref != 0))[0]
    hp = np.array([V[pm[:, j], j].mean() * sref[j] for j in pj2])
    jj = np.arange(V.shape[1])
    h = np.interp(jj, pj2, hp.real) + 1j * np.interp(jj, pj2, hp.imag)
    data = ~pm & ~pre[:, None]
    for _ in range(2):
        S = _decide(V / h[None, :])
        for j in np.where(data.any(0))[0]:
            r = data[:, j]
            if r.sum() > 100:
                h[j] = np.sum(V[r, j] * np.conj(S[r, j])) / np.sum(np.abs(S[r, j]) ** 2)
    return h


def _data_rows(Z, pre, thr=0.3):
    keep = ~pre.copy()
    if pre.any():
        Pn = Z[pre] / np.linalg.norm(Z[pre], axis=1, keepdims=True)
        Zn = Z / np.linalg.norm(Z, axis=1, keepdims=True)
        keep &= np.abs(Zn @ Pn.conj().T).max(1) < thr
    keep[:4] = False; keep[-4:] = False
    return keep


def _front(path, off):
    return _front_y(fe.load(path, off))


def _front_y(y):
    """cells.demod_block's front end, unchanged: V (= U / per-symbol cpe), pilot mask, p0, preamble rows."""
    t0, per, fc = fe.timing(y); X = fe.symbols(y, t0, per, fc); io = fe.integer_offset(X)
    U = fe.used(X, io)
    U0 = U * np.exp(-1j * fe.common_phase(U))[:, None]
    nc = np.abs(np.sum(U0[1:] * np.conj(U0[:-1]), 1)) / np.sqrt(np.sum(np.abs(U0[1:])**2, 1) * np.sum(np.abs(U0[:-1])**2, 1))
    sim = nc > 0.3
    starts, n = [], 0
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
    c = fe.CONT + fe.HALF
    n_all = np.arange(len(U))
    for _ in range(2):
        P = U[:, c] * np.exp(-1j * fe.common_phase(U))[:, None]
        ref = P[~pre].mean(0)
        ph = np.angle(P * np.conj(ref)[None, :])
        w = np.abs(ref)
        A = np.vstack([np.ones(len(c)), fe.CONT]).T
        b = np.array([np.linalg.lstsq(A * w[:, None], ph[k] * w, rcond=None)[0][1] for k in range(len(U))])
        q = ~pre
        c1, c0 = np.polyfit(n_all[q], b[q], 1)
        U = U * np.exp(-1j * np.outer(c0 + c1 * n_all, fe.KS))
    h, sign, pj, pm, p0, V = fe.pilot_channel(U, ~pre)
    sref = _SREF
    return V, pm, p0, pre, starts, sref


def _image_fit(Z, qj, fit, order=3):
    """TX mirror image: Z_k = s_k + b_k conj(s_-k). b_k = d_k * beta(k), d_k = qj_k qj_-k (the pilot table's sign
    convention, which steps by 180 degrees at -352 and 432), beta a smooth polynomial in k (order 3) fitted on
    the decided cells `fit` (bool mask). Returns b (per carrier)."""
    K = fe.KS
    jm = -K + fe.HALF
    d = qj * qj[jm]
    e = Z - _decide(Z)
    R = d[None, :] * np.conj(Z[:, jm])
    B = np.stack([(K / fe.HALF) ** m for m in range(order + 1)], 1)       # carriers x (order+1)
    A = (R[:, :, None] * B[None, :, :])[fit]
    coef, *_ = np.linalg.lstsq(A, e[fit], rcond=None)
    return d * (B @ coef)


def _track(V, pm, pre, sref, W=4, L=24, iters=2, guard_deg=45.0, image=True, loo=False, image_rows=None):
    h0 = _static(V, pm, pre, sref)
    rows = _data_rows(V / h0[None, :], pre)
    Hp, qj = _pilot_grid(V, pm, sref, W, h0, loo=loo)
    pil = pm & (sref != 0)[None, :]
    wt = np.zeros(V.shape); wt[rows] = 1
    wt[:, np.isin(fe.KS, fe.EMPTY)] = 0
    wt[pm & ~pil] = 0
    jm = -fe.KS + fe.HALF
    b = np.zeros(V.shape[1], complex)
    V1 = V
    Z = V / Hp
    for it in range(iters + (1 if image else 0)):
        S = _decide(Z).astype(complex)
        S[pil] = np.broadcast_to(sref[None, :].astype(float), S.shape)[pil]
        num = V1 * np.conj(S) * wt; den = np.abs(S) ** 2 * wt
        Nn = _win_sum(num, L) - num; Dn = _win_sum(den, L) - den
        H = Nn / np.maximum(Dn, 1e-9)
        bad = (Dn < 4) | (np.abs(np.angle(H * np.conj(Hp))) > np.radians(guard_deg))
        H[bad] = Hp[bad]
        Z = V1 / H
        if image and it == iters - 1:
            # mirror image from the tracked cells, then one more DD pass on the image-free cells
            Zr = V / H
            fit = (wt > 0) & ~pm & (np.abs(Zr) < 2)
            if image_rows is not None:
                fit &= image_rows[:, None]
            b = _image_fit(Zr, qj, fit)
            V1 = V - H * b[None, :] * np.conj(Zr[:, jm])
            Z = V1 / H
    return Z, H, rows, b, qj


def demod_iq(y, W=4, L=24, iters=2, guard_deg=45.0, image=True):
    V, pm, p0, pre, starts, sref = _front_y(y)
    Z, H, rows, b, qj = _track(V, pm, pre, sref, W, L, iters, guard_deg, image)
    return Z, starts, p0, H[rows].mean(0), H


def demod_block(path, off, W=4, L=24, iters=2, guard_deg=45.0, image=True, return_H=False):
    V, pm, p0, pre, starts, sref = _front(path, off)
    Z, H, rows, b, qj = _track(V, pm, pre, sref, W, L, iters, guard_deg, image)
    hm = H[rows].mean(0)
    return (Z, starts, p0, hm, H) if return_H else (Z, starts, p0, hm)
