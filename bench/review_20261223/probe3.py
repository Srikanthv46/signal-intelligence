"""Wi-Fi ch-8 (2447 MHz) burst map: start, length, STF, numerology, excess PSD centre."""
import sys, numpy as np, scipy.signal as ss
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.wifi.ofdm_rx import cp_score
x, fs, fc, _ = load_capture(sys.argv[1]); x = np.asarray(x, np.complex64)
fch = float(sys.argv[2])*1e6; T = (float(sys.argv[3]), float(sys.argv[4]))
z = x * np.exp(-2j*np.pi*(fch-fc)/fs*np.arange(len(x))).astype(np.complex64)
z = ss.resample_poly(z, 125, 384); r = 20e6
z = ss.lfilter(ss.firwin(127, 0.9), 1, z)[63:]
k = 40; p = np.convolve(np.abs(z)**2, np.ones(k)/k, 'same'); e = 10*np.log10(p+1e-20); fl = np.percentile(e, 2)
L = 16; c = z[:-L]*np.conj(z[L:]); w = np.ones(128)
stf = np.abs(np.convolve(c, w, 'same'))/(np.convolve(np.abs(z[L:])**2, w, 'same')+1e-20)
on = e > fl + 8; d = np.diff(np.r_[0, on.astype(int), 0]); st = np.where(d == 1)[0]; en = np.where(d == -1)[0]
# merge gaps < 4 us
seg = []
for s, e_ in zip(st, en):
    if seg and s - seg[-1][1] < 80: seg[-1][1] = e_
    else: seg.append([s, e_])
Xall = None
for s, e_ in seg:
    t = s/r*1e3
    if not (T[0] <= t <= T[1]) or e_-s < 200: continue
    q = z[s:e_]
    s64 = cp_score(q[min(400, len(q)//4):], 64); oth = np.median([cp_score(q, l) for l in (37, 51, 77, 93, 111)])
    f, P = ss.welch(q, r, nperseg=256, return_onesided=False); P = np.fft.fftshift(P); f = np.fft.fftshift(f)
    occ = f[P > P.max()/10]
    print(f"t {t:7.3f} ms dur {(e_-s)/r*1e6:7.1f} us lvl {np.median(e[s:e_])-fl:5.1f} dB  STF@start {stf[s:s+200].max():.2f}"
          f"  cp64 {s64:.2f}/{oth:.2f}  -10dB {occ.min()/1e6:+.1f}..{occ.max()/1e6:+.1f} MHz")
