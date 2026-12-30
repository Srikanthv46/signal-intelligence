"""Bench probe for review boxes U1-U3 of WIFI_ON_MINI_PRO_4_20261223_143254_395-Ch2."""
import sys, numpy as np, scipy.signal as ss
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.wifi.ofdm_rx import cp_score
M = sys.argv[1]
x, fs, fc, _ = load_capture(M); x = np.asarray(x, np.complex64)
def bb(f0, bw, rate):
    z = x * np.exp(-2j*np.pi*(f0-fc)/fs*np.arange(len(x))).astype(np.complex64)
    up, dn = {20e6: (125, 384), 61.44e6: (1, 1)}[rate]
    if up != 1 or dn != 1: z = ss.resample_poly(z, up, dn)
    t = ss.firwin(255, bw/2/(rate/2)); return ss.lfilter(t, 1, z).astype(np.complex64)[127:]
def env(z, r, w_us=4):
    k = int(w_us*1e-6*r); p = np.convolve(np.abs(z)**2, np.ones(k)/k, 'same'); return 10*np.log10(p+1e-20)
def lagscan(seg, r, lags_us):
    return [(l, round(cp_score(seg, int(round(l*1e-6*r)), L=max(8, int(0.4e-6*r))), 2)) for l in lags_us]
def stf(z, r):  # Wi-Fi L-STF: periodic 0.8 us
    L = int(0.8e-6*r); c = z[:-L]*np.conj(z[L:]); w = np.ones(int(6.4e-6*r))
    P = np.abs(np.convolve(c, w, 'same')); R = np.convolve(np.abs(z[L:])**2, w, 'same'); return P/(R+1e-20)
for name, f0, t0, t1 in [("U1", 2415.35e6, 5.84, 7.89), ("U2", 2447.0e6, 5.51, 7.57), ("U3", 2447.0e6, 0.95, 3.07)]:
    print("=====", name, f0/1e6)
    for r, bw in [(20e6, 16.6e6), (61.44e6, 19e6 if name != "U1" else 12e6)]:
        z = bb(f0, bw, r); e = env(z, r); fl = np.percentile(e, 15)
        a, b = int(t0*1e-3*r), int(t1*1e-3*r)
        on = e[a:b] > fl + 6
        # bursts in window
        d = np.diff(np.r_[0, on.astype(int), 0]); st = np.where(d == 1)[0]; en = np.where(d == -1)[0]
        bs = [(round((a+s)/r*1e3, 3), round((e_-s)/r*1e6, 1), round(float(np.median(e[a+s:a+e_]))-fl, 1)) for s, e_ in zip(st, en) if (e_-s)/r > 15e-6]
        print(f" rate {r/1e6} floor {fl:.1f}  bursts(ms,us,dB) {bs[:12]}")
        for (s_ms, d_us, snr) in bs[:4]:
            s = int(s_ms*1e-3*r); seg = z[s:s+int(d_us*1e-6*r)]
            if r == 20e6:
                m = stf(z[s-200:s+400], r)
                print(f"   burst {s_ms} ms {d_us} us: STF max {m.max():.2f}  cp lags", lagscan(seg, r, [3.2, 1.85, 2.55, 3.85, 4.65]))
            else:
                ls = np.arange(1, 80, 0.25); sc = lagscan(seg, r, ls); best = sorted(sc, key=lambda q: -q[1])[:6]
                print(f"   burst {s_ms} ms {d_us} us: best CP lags {best}  median {np.median([q[1] for q in sc]):.2f}")
