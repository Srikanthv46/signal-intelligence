"""Per-burst band edges + Wi-Fi numerology for the review boxes (full 61.44 MSps)."""
import sys, numpy as np, scipy.signal as ss
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.wifi.ofdm_rx import cp_score
x, fs, fc, _ = load_capture(sys.argv[1]); x = np.asarray(x, np.complex64)
def bb(f0, bw):
    z = x * np.exp(-2j*np.pi*(f0-fc)/fs*np.arange(len(x))).astype(np.complex64)
    t = ss.firwin(255, bw/2/(fs/2)); return ss.lfilter(t, 1, z).astype(np.complex64)[127:]
def to20(z): return ss.resample_poly(z, 125, 384)
for name, f0, bw, t0, t1 in [("U1", 2415.35e6, 13e6, 5.7, 8.0), ("U2", 2447.2e6, 20e6, 5.4, 7.7), ("U3", 2447.2e6, 20e6, 0.85, 3.2)]:
    z = bb(f0, bw); k = int(2e-6*fs)
    e = 10*np.log10(np.convolve(np.abs(z)**2, np.ones(k)/k, 'same')+1e-20); fl = np.percentile(e, 2)
    a, b = int(t0*1e-3*fs), int(t1*1e-3*fs); on = e[a:b] > fl + 8
    d = np.diff(np.r_[0, on.astype(int), 0]); st = np.where(d == 1)[0]; en = np.where(d == -1)[0]
    bs = [(s, e_) for s, e_ in zip(st, en) if (e_-s)/fs > 10e-6]
    print("=====", name, f"floor {fl:.1f} dB")
    for s, e_ in bs:
        seg = x[a+s:a+e_]; n = 4096
        if len(seg) < n: continue
        f, P = ss.welch(seg, fs, nperseg=n, return_onesided=False); o = np.argsort(f); f, P = f[o]+fc, 10*np.log10(P[o])
        ref = np.percentile(P, 98); m = P > ref - 12; lo, hi = f[m].min(), f[m].max()
        sub = f[(f > lo) & (f < hi)]
        z20 = to20(bb((lo+hi)/2, 18e6)[a+s:a+e_])
        s64 = cp_score(z20, 64); oth = np.median([cp_score(z20, l) for l in (37, 51, 77, 93, 111)])
        print(f"  t {(a+s)/fs*1e3:7.3f} ms  dur {(e_-s)/fs*1e6:7.1f} us  {np.median(e[a+s:a+e_])-fl:5.1f} dB  "
              f"band(-12dB) {lo/1e6:.2f}-{hi/1e6:.2f} MHz (w {(hi-lo)/1e6:.1f}, centre {(lo+hi)/2e6:.2f})  cp64 {s64:.2f} other {oth:.2f}")
