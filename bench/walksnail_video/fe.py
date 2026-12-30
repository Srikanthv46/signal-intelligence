"""Walksnail/AR9201 single-RX front end (bench, own code). Constants marked [mh] are taken as hypotheses from
mh1412 docs and verified on our capture before use."""
import sys, glob, json, numpy as np
from fractions import Fraction
from scipy.signal import resample_poly
N, CP, L = 2048, 256, 2304
FS2 = 22.4e6
K = np.r_[np.arange(-864, 0), np.arange(1, 865)]

def lfsr(seed, lags, n=2047):
    a = list(map(int, seed))
    for i in range(11, n): a.append(sum(a[i-j] for j in lags) % 2)
    return np.array(a, np.uint8)
P = lfsr('01011011110', (2, 3, 10, 11))      # [mh] pilot sign source
A = lfsr('11101101110', (9, 11))              # [mh] data whitening; = our measured LTF PRBS family

def load(path):
    meta = json.load(open(path.replace('.sigmf-data', '.sigmf-meta')))
    x = np.fromfile(path.replace('.sigmf-meta', '.sigmf-data'), np.int16).astype(np.float32)
    x = (x[0::2] + 1j * x[1::2]).astype(np.complex64)
    return x, meta['global']['core:sample_rate'], meta['captures'][0]['core:frequency']

def baseband(x, fs, off):
    n = np.arange(len(x))
    y = x * np.exp(-2j*np.pi*off/fs*n).astype(np.complex64)
    r = Fraction(FS2/fs).limit_denominator(2000)
    return resample_poly(y, r.numerator, r.denominator).astype(np.complex128)

def frames(y):
    """Frame = 2x2048 training (no CP) + 50 rows. Returns row-0 CP starts (from 1024-periodic training)."""
    p = np.abs(y)**2
    c = y[:-1024]*np.conj(y[1024:])
    num = np.convolve(c, np.ones(3072), 'valid'); den = np.convolve(p[:len(c)], np.ones(3072), 'valid') + 1e-9
    a = np.abs(num)/den
    out = []
    i = 0
    while i < len(a):
        if a[i] > 0.8:
            j = i + int(np.argmax(a[i:i+3000]))
            # j = start of 4096-sample training (1024-periodic over 4096 -> window 3072 peak at start)
            out.append((j + 4096, -np.angle(num[j])/(2*np.pi*1024)*FS2))
            i = j + 150000
        else: i += 1
    return out

def refine(y, g0, span=400):
    """CP fold over the 50 rows: row-0 CP start (coarse 4-sample grid, then 1-sample). The training-based start
    is off by 80-140 samples and differs between even and odd frames (2026-12-10); a +-40 search failed odd frames."""
    def metric(d):
        s = 0; e = 0
        for r in range(0, 50):
            a = g0 + d + r*L
            if a < 0 or a+L > len(y): break
            c = np.vdot(y[a:a+CP], y[a+N:a+N+CP]); s += c
            e += np.sqrt(np.sum(abs(y[a:a+CP])**2)*np.sum(abs(y[a+N:a+N+CP])**2))
        return abs(s)/max(e, 1e-12), s
    best = max(range(-span, span+1, 4), key=lambda d: metric(d)[0])
    best = max(range(best-4, best+5), key=lambda d: metric(d)[0])
    return g0 + best, -np.angle(metric(best)[1])/(2*np.pi*N)*FS2

def rows(y, g0, cfo, adv=8):
    n = np.arange(len(y))
    out = []
    for r in range(50):
        a = g0 + r*L + CP - adv
        if a + N > len(y): return None
        seg = y[a:a+N]*np.exp(-2j*np.pi*cfo/FS2*n[a:a+N])
        X = np.fft.fft(seg)*np.exp(2j*np.pi*np.fft.fftfreq(N)*N*adv/N)
        out.append(X[K % N])
    return np.array(out)

def tones(row):                                # [mh] pilot layout
    pair = row // 2
    pos = np.flatnonzero(K % 9 == (8 + 3*pair) % 9)
    ph = (1903 + (1364*pair)//3) if row % 2 == 0 else (1903 + (1364*(pair-1))//3 - int(pair % 3 == 1))
    if row >= 32: ph += 231
    return pos, 2*P[(ph + np.arange(len(pos))) % 2047].astype(int) - 1

def chan(Rr, r, smooth=3):
    """Per-antenna channel on all 1728 carriers from row r's pilots (antenna = K parity of the pilot)."""
    pos, sg = tones(r)
    z = Rr[pos]*sg
    # common delay ramp from same-parity neighbours (18 carriers apart), removed before interpolation
    tau_ph = 0
    for par in (0, 1):
        m = K[pos] % 2 == par; zz = z[m]; kk = K[pos][m]
        tau_ph += np.sum(zz[1:]*np.conj(zz[:-1]) * (np.diff(kk) == 18))
    slope = np.angle(tau_ph)/18
    z = z*np.exp(-1j*slope*K[pos])
    H = []
    for par in (0, 1):
        m = K[pos] % 2 == par
        kk, zz = K[pos][m], z[m]
        if smooth > 1:
            zz = np.convolve(np.r_[zz[:1].repeat(smooth//2), zz, zz[-1:].repeat(smooth//2)], np.ones(smooth)/smooth, 'valid')
        H.append(np.interp(K, kk, zz.real) + 1j*np.interp(K, kk, zz.imag))
    return np.array(H)*np.exp(1j*slope*K), pos

def alamouti(R, p):
    """Rows 2p, 2p+1 -> (a, b) on the data carriers, one RX. Model as mh: [u; v*] = [[h0,h1],[s*g0*, s*g1*]][a;b]."""
    r0, r1 = 2*p, 2*p+1
    h, pos = chan(R[r0], r0); g, pos1 = chan(R[r1], r1)
    data = np.ones(1728, bool); data[pos] = False
    u, v = R[r0, data], R[r1, data]
    h, g = h[:, data], g[:, data]
    best = None
    for s in ((1,1),(1,-1),(-1,1),(-1,-1)):
        M = np.array([[h[0], h[1]], [s[0]*np.conj(g[0]), s[1]*np.conj(g[1])]])   # 2x2xn
        M = np.moveaxis(M, 2, 0)
        rhs = np.stack([u, np.conj(v)], 1)[..., None]
        ab = np.linalg.solve(M, rhs)[..., 0]
        # sign choice: the one giving orthogonal (Alamouti) structure -> smallest residual of 64QAM grid
        sc = qam_err(ab.ravel())
        if best is None or sc < best[0]: best = (sc, ab, s)
    return best[1].T, data, best[2]

LV = np.array([-7, -5, -3, -1, 1, 3, 5, 7])/np.sqrt(42)
def qam_err(z):
    e = lambda a: np.min((a[:, None]-LV)**2, 1)
    return np.mean(e(z.real)+e(z.imag))

def frame_channels(R, taps=(-48, 160)):
    """Pool every row's pilots per transmit antenna (labels by correlation with row 0), fit a delay-domain model.
    Returns Hall[row, antenna, 1728] including each row's common phase and timing slope."""
    nr = len(R)
    per = []
    for r in range(nr):
        Hr, pos = chan(R[r], r, 1)
        pos_, sg = tones(r)
        per.append((Hr, pos_, sg))
    ref = per[0][0]
    tau = np.arange(*taps)
    E = lambda kk: np.exp(-2j*np.pi*np.outer(kk, tau)/N)
    acc = {0: ([], []), 1: ([], [])}
    rowinfo = []
    for r in range(nr):
        Hr, pos, sg = per[r]
        z = R[r][pos]*sg
        info = {}
        # antenna of parity 0 by correlation with row 0 (parity 1 is the other antenna)
        c00 = abs(np.vdot(ref[0], Hr[0])) + abs(np.vdot(ref[1], Hr[1]))
        c01 = abs(np.vdot(ref[1], Hr[0])) + abs(np.vdot(ref[0], Hr[1]))
        ant0 = 0 if c00 >= c01 else 1
        for q in (0, 1):
            ant = ant0 if q == 0 else 1 - ant0
            ratio = Hr[q]*np.conj(ref[ant])
            slope = np.angle(np.sum(ratio[1:]*np.conj(ratio[:-1])))
            gain = np.sum(ratio*np.exp(-1j*slope*K))/np.sum(abs(ref[ant])**2)
            m = K[pos] % 2 == q
            kk = K[pos][m]
            acc[ant][0].append(kk); acc[ant][1].append(z[m]/(gain*np.exp(1j*slope*kk)))
            info[q] = (ant, gain, slope)
        rowinfo.append(info)
    coef = {}
    for ant in (0, 1):
        kk = np.concatenate(acc[ant][0]); zz = np.concatenate(acc[ant][1])
        coef[ant] = np.linalg.lstsq(E(kk), zz, rcond=None)[0]
    Hs = {ant: E(K) @ coef[ant] for ant in (0, 1)}
    Hall = np.zeros((nr, 2, 1728), complex)
    for r in range(nr):
        for q in (0, 1):
            ant, gain, slope = rowinfo[r][q]
            Hall[r, q] = Hs[ant]*gain*np.exp(1j*slope*K)
    labels = np.array([[rowinfo[r][q][0] for q in (0, 1)] for r in range(nr)])
    return Hall, labels

def whiten(r, data):
    return 1 - 2*A[(1758 + (r % 32) - K[data]) % 2047].astype(int)

def decode_pair(R, Hall, p, signs=None):
    r0, r1 = 2*p, 2*p+1
    pos, _ = tones(r0)
    data = np.ones(1728, bool); data[pos] = False
    u, v = R[r0, data]*whiten(r0, data), R[r1, data]*whiten(r1, data)
    h, g = Hall[r0][:, data], Hall[r1][:, data]
    cands = [signs] if signs else [(1, -1), (-1, 1), (1, 1), (-1, -1)]
    best = None
    for s0, s1 in cands:
        M = np.moveaxis(np.array([[h[0], h[1]], [s0*np.conj(g[0]), s1*np.conj(g[1])]]), 2, 0)
        ab = np.linalg.solve(M, np.stack([u, np.conj(v)], 1)[..., None])[..., 0]
        e = qam_err(ab[:, 0]/np.sqrt(np.mean(abs(ab[:, 0])**2)))
        if best is None or e < best[0]: best = (e, (s0, s1), ab.T, M)
    return best[2], data, best[1], best[3]

DELTA = 2/np.sqrt(42)
def grid_lock(z, ret_scale=False):
    z = z/np.median(abs(z))*0.9
    best = (-9, 1)
    for sc in np.linspace(0.75, 1.3, 45):
        zz = z*sc
        zz = zz[(abs(zz.real) < 1.3) & (abs(zz.imag) < 1.3)]
        v = -np.mean(np.cos(2*np.pi*zz.real/DELTA) + np.cos(2*np.pi*zz.imag/DELTA))/2
        if v > best[0]: best = (v, sc)
    return best if ret_scale else best[0]

def frame_channels2(R, taps=(-48, 160), iters=3):
    """Iterative: pooled per-antenna delay model + per-row (gain, slope) fitted on the row's own pilots."""
    nr = len(R)
    Hall, labels = frame_channels(R, taps)
    tau = np.arange(*taps)
    E = lambda kk: np.exp(-2j*np.pi*np.outer(kk, tau)/N)
    # pooled per antenna, initial: undo the row gains from frame_channels via labels
    pil = []
    for r in range(nr):
        pos, sg = tones(r); pil.append((pos, R[r][pos]*sg))
    Hs = None
    gains = np.ones((nr, 2), complex); slopes = np.zeros((nr, 2))
    for it in range(iters):
        if Hs is not None:
            # per row/parity: fit gain*exp(j slope k) to z / Hs_ant
            for r in range(nr):
                pos, z = pil[r]
                for q in (0, 1):
                    m = K[pos] % 2 == q; kk = K[pos][m]; ant = labels[r, q]
                    ratio = z[m]/Hs[ant][kk + 864 - (kk > 0)]
                    w = abs(Hs[ant][kk + 864 - (kk > 0)])**2
                    best = None
                    for s in np.linspace(-0.004, 0.004, 161):
                        v = np.sum(w*ratio*np.exp(-1j*s*kk))
                        if best is None or abs(v) > best[0]: best = (abs(v), s, v)
                    slopes[r, q] = best[1]; gains[r, q] = best[2]/np.sum(w)
        else:
            for r in range(nr):
                for q in (0, 1):
                    ant = labels[r, q]
                    # recover from Hall: gain/slope relative to row 0 antenna estimate
                    ratio = Hall[r, q]/Hall[0, list(labels[0]).index(ant)]
                    slopes[r, q] = np.angle(np.sum(ratio[1:]*np.conj(ratio[:-1])))
                    gains[r, q] = np.mean(ratio*np.exp(-1j*slopes[r, q]*K))
        acc = {0: ([], []), 1: ([], [])}
        for r in range(nr):
            pos, z = pil[r]
            for q in (0, 1):
                m = K[pos] % 2 == q; kk = K[pos][m]; ant = labels[r, q]
                acc[ant][0].append(kk); acc[ant][1].append(z[m]/(gains[r, q]*np.exp(1j*slopes[r, q]*kk)))
        Hs = {}
        for ant in (0, 1):
            kk = np.concatenate(acc[ant][0]); zz = np.concatenate(acc[ant][1])
            Hs[ant] = E(K) @ np.linalg.lstsq(E(kk), zz, rcond=None)[0]
    for r in range(nr):
        for q in (0, 1):
            Hall[r, q] = Hs[labels[r, q]]*gains[r, q]*np.exp(1j*slopes[r, q]*K)
    return Hall, labels
