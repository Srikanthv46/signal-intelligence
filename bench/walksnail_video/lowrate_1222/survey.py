"""Per snapshot: Walksnail video frames, carrier offset, CP-fold SNR, pilot coherence (bench survey)."""
import sys, glob, os, numpy as np
sys.path.insert(0, '/Users/srikanth/Documents/modules/spectrum_intelligence/bench/walksnail_video')
from fe import *
F0 = float(os.environ.get('WS_F0', 5770.0e6))

def train_metric(y):
    p = np.abs(y)**2
    c = y[:-1024]*np.conj(y[1024:])
    cs = np.r_[0, np.cumsum(c)]; ps = np.r_[0, np.cumsum(p)]
    W = 3072
    num = cs[W:] - cs[:-W]; den = ps[W:len(cs)] - ps[:len(cs)-W] + 1e-9
    return np.abs(num)/den, num

def find_frames(y, thr=0.35):
    a, num = train_metric(y)
    out = []; i = 0
    while i < len(a):
        if a[i] > thr:
            j = i + int(np.argmax(a[i:i+3000]))
            out.append((j + 4096, -np.angle(num[j])/(2*np.pi*1024)*FS2, a[j])); i = j + 150000
        else: i += 1
    return out

def pilot_coh(R, rows_=range(0, 50, 7)):
    v = []
    for r in rows_:
        pos, sg = tones(r)
        z = R[r][pos]*sg
        # same-parity neighbours 18 apart should be coherent (channel smooth)
        num = den = 0
        for par in (0, 1):
            q = K[pos] % 2 == par; kk = K[pos][q]; zq = z[q]
            m = np.diff(kk) == 18
            zz = zq[:-1][m]*np.conj(zq[1:][m]); num += zz.sum(); den += np.sum(abs(zz))
        v.append(abs(num)/max(den, 1e-12))
    return float(np.mean(v))

def cp_snr(y, g):
    s = e = 0
    for r in range(50):
        a = g + r*L
        if a+L > len(y): break
        u, w = y[a:a+CP], y[a+N:a+N+CP]
        s += np.vdot(u, w); e += np.sqrt(np.sum(abs(u)**2)*np.sum(abs(w)**2))
    rho = abs(s)/max(e, 1e-12)
    return rho, 10*np.log10(max(rho, 1e-3)/max(1-rho, 1e-3))

def survey(f, verbose=False):
    x, fs, fc = load(f)
    if abs(F0 - fc) > fs/2 - 10e6: return None
    y = baseband(x, fs, F0 - fc)
    res = []
    for g0, c, a in find_frames(y):
        try:
            g, _ = refine(y, g0)
        except Exception: continue
        rho, snr = cp_snr(y, g)
        best = None
        for k in range(-4, 9):
            cc = c + k*FS2/1024
            R = rows(y, g, cc)
            if R is None: break
            pc = pilot_coh(R)
            if best is None or pc > best[0]: best = (pc, cc)
        if best: res.append((g, a, rho, snr, best[0], best[1]))
    return fc, res

if __name__ == '__main__':
    for f in sys.argv[1:]:
        r = survey(f)
        if r is None: print(f.split('/')[-2], 'link outside'); continue
        fc, res = r
        print(f.split('/')[-2], 'LO %.0f' % (fc/1e6), 'frames', len(res), ' '.join('[g%d tr%.2f cp%.2f %+.1fdB pil%.2f cfo%+.0f]' % rr for rr in res), flush=True)
