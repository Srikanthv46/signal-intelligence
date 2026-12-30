"""
HDZero bench front end (own, clean-room; Kepyur is used only as an output oracle).

block (61.44 MSps ci16) -> 27 MSps baseband -> symbol timing + clock drift (CP) -> FFT per symbol ->
integer carrier offset + common phase (continual pilots) -> per-carrier channel (static over the block) ->
equalised cells + confidence.

Run: python frontend.py <sigmf-data> <offset_hz>   (diagnostics)
"""
from __future__ import annotations

import sys

import numpy as np
from scipy.signal import resample_poly

N, CP = 1024, 32
T = N + CP
HALF = 444
FS_IN, FS = 61.44e6, 27e6
CONTINUAL = np.array([-444, -400, -360, -312, -280, -240, -224, -211, -200, -168, -136, -96, -56, 0, 56, 104, 128,
                      160, 184, 216, 264, 280, 312, 364, 404, 444])
KS = np.arange(-HALF, HALF + 1)             # used carriers
WIN_BACK = 8                                 # FFT window starts this many samples inside the CP


def load(path: str, offset_hz: float, count: int | None = None) -> np.ndarray:
    x = np.fromfile(path, '<i2', count=-1 if count is None else 2 * count).astype(np.float32).view(np.complex64)
    x = x * np.exp(-2j * np.pi * offset_hz / FS_IN * np.arange(len(x))).astype(np.complex64)
    return resample_poly(x, 225, 512).astype(np.complex64)          # 61.44 * 225/512 = 27 MSps


def cp_metric(y: np.ndarray) -> np.ndarray:
    c = y[N:] * np.conj(y[:-N])
    cs = np.concatenate(([0], np.cumsum(c)))
    return cs[CP:] - cs[:-CP]                                        # m[t]: a CP starting at t


def timing(y: np.ndarray, chunk: int = 32):
    """Symbol starts t(n) = t0 + n * period (sub-sample), and the fractional CFO in Hz, from the CP metric."""
    m = cp_metric(y)
    nsym = len(m) // T - 1
    # coarse: fold the whole block
    f = m[:nsym * T].reshape(nsym, T).sum(0)
    p0 = int(np.argmax(np.abs(f)))
    # fine: per chunk the folded peak p (CP start of symbols c0.. within the T grid), parabolic interpolation;
    # p drifts linearly with the symbol number n: t(n) = n*T + p(n) = a + n*(T + b)
    nn, pp, wts, cfo = [], [], [], []
    for c0 in range(0, nsym - chunk, chunk):
        seg = m[c0 * T:(c0 + chunk) * T].reshape(chunk, T).sum(0)
        a = np.abs(seg)
        p = int(np.argmax(a))
        rel = ((p - p0 + T // 2) % T) - T // 2
        if abs(rel) > 40:
            continue
        l, r = a[(p - 1) % T], a[(p + 1) % T]
        d = 0.5 * (l - r) / (l - 2 * a[p] + r)
        nn.append(c0 + (chunk - 1) / 2)
        pp.append(p0 + rel + d)
        wts.append(a[p])
        cfo.append(seg[p])
    nn, pp, w = np.array(nn), np.array(pp), np.array(wts)
    A = np.vstack([np.ones_like(nn), nn]).T
    (t0, drift), *_ = np.linalg.lstsq(A * w[:, None], pp * w, rcond=None)
    frac_cfo = np.angle(np.sum(cfo)) / (2 * np.pi) * FS / N
    return t0, T + drift, frac_cfo


def symbols(y: np.ndarray, t0: float, period: float, frac_cfo: float) -> np.ndarray:
    """FFT of every whole symbol, fractional timing taken out per symbol; rows = symbols, columns = KS."""
    y = y * np.exp(-2j * np.pi * frac_cfo / FS * np.arange(len(y))).astype(np.complex64)
    out = []
    n = 0
    while True:
        t = t0 + n * period
        if t < 0:
            n += 1
            continue
        s = int(np.floor(t)) + CP - WIN_BACK
        if s + N > len(y):
            break
        frac = t - np.floor(t)
        X = np.fft.fftshift(np.fft.fft(y[s:s + N]))
        k = np.arange(N) - N // 2
        X = X * np.exp(2j * np.pi * k * (WIN_BACK + frac) / N)       # window advance and fractional start
        out.append(X)
        n += 1
    X = np.array(out)
    return X


def integer_offset(X: np.ndarray, search: int = 12) -> int:
    """Whole-carrier offset: the shift at which the continual pilots are coherent symbol to symbol."""
    best, bi = -1, 0
    for i in range(-search, search + 1):
        cols = CONTINUAL + i + N // 2
        P = X[:, cols]
        c = np.abs(np.sum(P[1:] * np.conj(P[:-1]), 0)) / np.sum(np.abs(P[1:]) * np.abs(P[:-1]), 0)
        if c.mean() > best:
            best, bi = c.mean(), i
    return bi


def used(X: np.ndarray, ioff: int) -> np.ndarray:
    return X[:, KS + ioff + N // 2]


def common_phase(U: np.ndarray, it: int = 2) -> np.ndarray:
    """Per-symbol common phase from the continual pilots (against their block mean)."""
    P = U[:, CONTINUAL + HALF]
    ph = np.zeros(len(U))
    for _ in range(it):
        ref = np.mean(P * np.exp(-1j * ph)[:, None], 0)
        ph = np.angle(np.sum(P * np.conj(ref)[None, :], 1))
    return ph


if __name__ == '__main__':
    path, off = sys.argv[1], float(sys.argv[2])
    y = load(path, off)
    t0, period, fcfo = timing(y)
    print(f"t0 {t0:.2f}  period {period:.4f} ({(period / T - 1) * 1e6:+.2f} ppm)  frac CFO {fcfo:+.0f} Hz")
    X = symbols(y, t0, period, fcfo)
    io = integer_offset(X)
    print(f"symbols {len(X)}  integer offset {io:+d} carriers ({io * FS / N / 1e3:+.1f} kHz)")
    U = used(X, io)
    ph = common_phase(U)
    U = U * np.exp(-1j * ph)[:, None]
    # carrier power profile and pilot-ness per (symbol mod 4) phase
    pw = np.mean(np.abs(U) ** 2, 0)
    print("empty carriers (< 10% of median power):", KS[pw < 0.1 * np.median(pw)])
    # consecutive-symbol correlation -> preamble
    nc = np.abs(np.sum(U[1:] * np.conj(U[:-1]), 1)) / np.sqrt(np.sum(np.abs(U[1:]) ** 2, 1) * np.sum(np.abs(U[:-1]) ** 2, 1))
    pre = np.where(nc > 0.3)[0]
    print("preamble-like symbol pairs:", pre)
    np.save('/private/tmp/claude-501/s/863311069888/scratchpad/U.npy', U)


# ---- measured on our own captures (2026-12-09) -----------------------------------------------------------------
CONT = np.array([k for k in CONTINUAL if k != -211])          # -211 is a data carrier (pilot coherence 0.03)
SCAT_MOD = {0: 4, 1: 28, 2: 20, 3: 12}                          # symbol phase -> scattered pilot carriers (mod 32)
EMPTY = np.array([-8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3])     # empty centre (0 is a continual pilot)
QAM = (np.array([-3, -1, 1, 3])[:, None] + 1j * np.array([-3, -1, 1, 3])[None, :]).ravel() / np.sqrt(10)


def pilot_mask(nsym: int, phase0: int = 0) -> np.ndarray:
    """True where (symbol, carrier) is a pilot. phase0: the cycle phase of symbol 0."""
    m = np.zeros((nsym, len(KS)), bool)
    m[:, CONT + HALF] = True
    for n in range(nsym):
        m[n, (KS % 32) == SCAT_MOD[(n + phase0) % 4]] = True
    return m


def scattered_phase(U: np.ndarray, rows: np.ndarray | None = None) -> int:
    """Which cycle phase symbol 0 has: the one whose scattered positions are most coherent over the block.
    rows: the symbols to use (counted on the full symbol index)."""
    best, bp = -1, 0
    n = np.arange(len(U))
    rows = np.ones(len(U), bool) if rows is None else rows
    for p0 in range(4):
        tot = 0
        for ph in range(4):
            sel = ((n + p0) % 4 == ph) & rows
            ks = (KS % 32) == SCAT_MOD[ph]
            Y = U[sel][:, ks]
            tot += np.mean(np.abs(Y.sum(0)) / np.abs(Y).sum(0))
        if tot > best:
            best, bp = tot, p0
    return bp


def equalise(U: np.ndarray, data_rows: np.ndarray):
    """Static per-carrier channel: pilots give it directly (fixed values: their block mean, sign by continuity);
    data carriers by the blind 16-QAM 4th-power phase over all data symbols, its 90-degree ambiguity resolved by
    the pilot channel interpolated across carriers. Per-symbol common phase and gain from all pilots.
    Returns Z (equalised, unit-power 16-QAM grid), noise variance per carrier, pilot mask, phase0."""
    p0 = scattered_phase(U, data_rows)
    pm = pilot_mask(len(U), p0)
    pm[~data_rows] = False
    # pilot reference per carrier (value x channel), from data-section symbols only
    ref = np.zeros(len(KS), complex)
    cnt = np.zeros(len(KS))
    for j in range(len(KS)):
        r = pm[:, j]
        if r.any():
            ref[j] = U[r, j].mean()
            cnt[j] = r.sum()
    # common phase + gain per symbol from all pilots
    cpe = np.ones(len(U), complex)
    for n in np.where(data_rows)[0]:
        j = pm[n]
        cpe[n] = np.sum(U[n, j] * np.conj(ref[j])) / np.sum(np.abs(ref[j]) ** 2)
    V = U / np.where(np.abs(cpe) > 0, cpe, 1)[:, None]
    # pilot channel up to its value's sign: unwrap across carriers by continuity (|value| assumed equal)
    pj = np.where(cnt > 0)[0]
    g = ref[pj].copy()
    for i in range(1, len(g)):
        if np.real(g[i] * np.conj(g[i - 1])) < 0:
            g[i] = -g[i]
    gi = np.interp(np.arange(len(KS)), pj, np.real(g)) + 1j * np.interp(np.arange(len(KS)), pj, np.imag(g))
    # data carriers: blind 4th power over the data symbols
    D = V[data_rows]
    dm = ~pm[data_rows]
    h = np.zeros(len(KS), complex)
    for j in range(len(KS)):
        y = D[dm[:, j], j]
        if len(y) < 50:
            continue
        p2 = np.mean(np.abs(y) ** 2)
        ph = np.angle(-np.mean(y ** 4)) / 4                         # E[s^4] of 16-QAM is real negative
        cand = np.exp(1j * (ph + np.pi / 2 * np.arange(4)))
        c = cand[np.argmax(np.real(cand * np.conj(gi[j])))]       # nearest to the pilot channel's phase
        h[j] = c * np.sqrt(p2)                                      # unit-power constellation
    Z = V / np.where(np.abs(h) > 0, h, 1)[None, :]
    return Z, h, gi, pm, p0, cpe


def decide(Z: np.ndarray):
    """Nearest 16-QAM point (index 0..15 = 4*i(I level) + q(Q level), levels -3,-1,1,3) and its error."""
    lv = np.array([-3, -1, 1, 3]) / np.sqrt(10)
    i = np.argmin(np.abs(Z.real[..., None] - lv), -1)
    q = np.argmin(np.abs(Z.imag[..., None] - lv), -1)
    pt = lv[i] + 1j * lv[q]
    return 4 * i + q, Z - pt


def equalise_pilots(U: np.ndarray, data_rows: np.ndarray, avg_sym: int | None = None):
    """Channel from the pilots only (fixed values, signs by continuity), a common phase + gain per symbol, then
    one global scale fitted so the data cells sit on the 16-QAM grid. avg_sym: None = static channel over the
    whole block; else pilots averaged over +-avg_sym symbols (moving channel)."""
    p0 = scattered_phase(U, data_rows)
    pm = pilot_mask(len(U), p0)
    pm[~data_rows] = False
    pj = np.where(pm.any(0))[0]
    ref = np.array([U[pm[:, j], j].mean() for j in pj])
    # common phase/gain per symbol against the block reference
    refc = np.zeros(len(KS), complex)
    refc[pj] = ref
    cpe = np.ones(len(U), complex)
    for n in np.where(data_rows)[0]:
        j = pm[n]
        cpe[n] = np.sum(U[n, j] * np.conj(refc[j])) / np.sum(np.abs(refc[j]) ** 2)
    V = U / cpe[:, None]
    g = ref.copy()
    flips = np.ones(len(g))
    for i in range(1, len(g)):
        if np.real(g[i] * np.conj(g[i - 1])) < 0:
            g[i] = -g[i]
            flips[i] = -1
    jj = np.arange(len(KS))
    h = np.interp(jj, pj, g.real) + 1j * np.interp(jj, pj, g.imag)
    Z = V / h[None, :]
    data = ~pm & data_rows[:, None]
    data[:, np.isin(KS, EMPTY)] = False
    best = None
    for a in np.linspace(0.2, 2.0, 181):
        _, e = decide(Z[data][::7] * a)
        v = np.mean(np.abs(e) ** 2) / a ** 2
        if best is None or v < best[0]:
            best = (v, a)
    Z = Z * best[1]
    return Z, h, pm, data, p0, best[1]


S = 1 / np.sqrt(10)                                             # 16-QAM levels +-S, +-3S


def lattice_metric(z: np.ndarray) -> np.ndarray:
    """How well points z (last axis) sit on the 16-QAM lattice (odd multiples of S); 1 = perfectly. Does not
    depend on which points are used, and is invariant to 90-degree rotation."""
    u = z / (2 * S) + (0.5 + 0.5j)
    return 0.5 * (np.cos(2 * np.pi * u.real) + np.cos(2 * np.pi * u.imag)).mean(-1)


def lattice_channel(V: np.ndarray, data: np.ndarray, href: np.ndarray, nsamp: int = 240):
    """Per data carrier: w = 1/h (rotation mod 90 deg + scale) that puts its cells on the 16-QAM grid.
    href: a rough channel (pilots) giving the scale to search around. Returns w (0 where not fitted), metric."""
    th = np.radians(np.arange(0, 90, 1.0))
    cols = np.where(data.any(0))[0]
    # global scale: the 40 strongest carriers, wide search; the smallest scale that fits the lattice
    strong = cols[np.argsort(-np.abs(href[cols]))[:40]]
    cs = np.exp(np.linspace(np.log(0.05), np.log(20), 300))
    tot = np.zeros(len(cs))
    for j in strong:
        y = V[data[:, j], j][:nsamp] / href[j]
        zz = y[None, None, :] * np.exp(-1j * th)[None, :, None] * cs[:, None, None]
        tot += lattice_metric(zz).max(1)
    tot /= len(strong)
    good = np.where(tot > 0.6 * tot.max())[0]
    # local maxima among good, smallest scale first
    peaks = [i for i in good if 0 < i < len(cs) - 1 and tot[i] >= tot[i - 1] and tot[i] >= tot[i + 1]]
    c0 = cs[peaks[0]] if peaks else cs[np.argmax(tot)]
    w = np.zeros(V.shape[1], complex)
    met = np.zeros(V.shape[1])
    rs = c0 * np.exp(np.linspace(-0.4, 0.4, 41))
    for j in cols:
        y = V[data[:, j], j][:nsamp] / href[j]
        zz = y[None, None, :] * np.exp(-1j * th)[None, :, None] * rs[:, None, None]
        M = lattice_metric(zz)
        a, b = np.unravel_index(np.argmax(M), M.shape)
        w[j] = rs[a] * np.exp(-1j * th[b]) / href[j]
        met[j] = M[a, b]
    return w, met, c0, tot.max()


def unwrap90(w: np.ndarray, met: np.ndarray, min_met: float = 0.3) -> np.ndarray:
    """Make the 90-degree choice of each carrier continuous across carriers (from the best-fitted carrier out)."""
    w = w.copy()
    ok = (np.abs(w) > 0) & (met > min_met)
    idx = np.where(ok)[0]
    start = idx[np.argmax(met[idx])]
    rot = np.exp(0.5j * np.pi * np.arange(4))
    for direction in (1, -1):
        prev = start
        seq = idx[idx > start] if direction > 0 else idx[idx < start][::-1]
        for j in seq:
            c = w[j] * rot
            w[j] = c[np.argmax(np.real(c * np.conj(w[prev])))]
            prev = j
    w[~ok] = 0
    return w


def smooth_channel(w: np.ndarray, max_delay: int = CP + 8) -> np.ndarray:
    """h = 1/w, denoised: echoes must fit within the CP (+ window advance) -> keep only those delay taps."""
    ok = np.abs(w) > 0
    h = np.zeros_like(w)
    h[ok] = 1 / w[ok]
    jj = np.arange(len(w))
    hi = np.interp(jj, jj[ok], h[ok].real) + 1j * np.interp(jj, jj[ok], h[ok].imag)
    # least squares on a delay basis 0..max_delay (and small negative delays)
    d = np.arange(-8, max_delay + 1)
    B = np.exp(-2j * np.pi * np.outer(KS, d) / N)
    coef, *_ = np.linalg.lstsq(B[ok], h[ok], rcond=None)
    return B @ coef


def _delay_fit(ks_fit, vals, ks_eval, dmin, dmax, wts=None):
    d = np.arange(dmin, dmax + 1)
    B = np.exp(-2j * np.pi * np.outer(ks_fit, d) / N)
    if wts is not None:
        coef, *_ = np.linalg.lstsq(B * wts[:, None], vals * wts, rcond=None)
    else:
        coef, *_ = np.linalg.lstsq(B, vals, rcond=None)
    return np.exp(-2j * np.pi * np.outer(ks_eval, d) / N) @ coef


def pilot_channel(U: np.ndarray, data_rows: np.ndarray, max_delay: int = CP + WIN_BACK, pre_delay: int = 8):
    """Channel from the pilots alone, without knowing their values: they are fixed and real +-1 per carrier, so
    ref^2 = h^2 p^2 = h^2. h^2 is fitted in the delay domain (echoes within the CP: delays of h^2 up to twice
    that), square-rooted carrier by carrier along the dense fit (no ambiguous steps), then h itself fitted with
    the pilot signs that brings out. Returns h on KS, the pilot signs, pilot mask, phase0, per-symbol cpe."""
    U = U * np.exp(-1j * common_phase(U))[:, None]                 # coarse common phase (continual pilots)
    p0 = scattered_phase(U, data_rows)
    pm = pilot_mask(len(U), p0)
    pm[~data_rows] = False
    pj = np.where(pm.any(0))[0]
    cpe = np.ones(len(U), complex)
    for _ in range(2):                                              # common phase + gain from all pilots
        ref = np.array([(U[pm[:, j], j] / cpe[pm[:, j]]).mean() for j in pj])
        refc = np.zeros(len(KS), complex)
        refc[pj] = ref
        for n in np.where(data_rows)[0]:
            j = pm[n]
            cpe[n] = np.sum(U[n, j] * np.conj(refc[j])) / np.sum(np.abs(refc[j]) ** 2)
    ks = KS[pj]
    H2 = _delay_fit(ks, ref ** 2, KS, -2 * pre_delay, 2 * max_delay)
    h = np.sqrt(H2.astype(complex))
    for i in range(1, len(h)):                                     # continuous branch, carrier to carrier
        if np.real(h[i] * np.conj(h[i - 1])) < 0:
            h[i] = -h[i]
    sign = np.sign(np.real(ref / h[pj]))
    h = _delay_fit(ks, ref * sign, KS, -pre_delay, max_delay)
    return h, sign, pj, pm, p0, U / cpe[:, None]
