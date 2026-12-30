"""Step 1: timing, fractional CFO and sample-clock drift of an HDZero block from the CP."""
import sys, numpy as np
from scipy.signal import resample_poly
N, CP = 1024, 32; T = N + CP
def load(path, offset_hz):
    x = np.fromfile(path, '<i2').astype(np.float32).view(np.complex64)
    fs = 61.44e6
    x = x * np.exp(-2j*np.pi*offset_hz/fs*np.arange(len(x)))
    return resample_poly(x, 225, 512).astype(np.complex64)     # 27 MSps
def cp_metric(y):
    c = y[N:] * np.conj(y[:-N]); cs = np.concatenate(([0], np.cumsum(c)))
    return cs[CP:] - cs[:-CP]                                    # m[t]: CP starting at t
if __name__ == '__main__':
    y = load(sys.argv[1], float(sys.argv[2]))
    m = cp_metric(y)
    # per chunk of 64 symbols: fold on T, peak position
    for c0 in range(0, len(m)//T - 64, 64):
        seg = m[c0*T:(c0+64)*T].reshape(64, T).sum(0)
        p = np.argmax(np.abs(seg)); print(c0, p, round(np.abs(seg[p])/np.abs(seg).mean(),1), round(np.angle(seg[p])/(2*np.pi)*27e6/N, 1))
