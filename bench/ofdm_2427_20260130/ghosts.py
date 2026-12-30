"""Are the library's three weak 'unknown OFDM' links (Tu 77.0 / 83.0 / 74.0 us) real?
Lag-autocorrelation |rho(lag)| over lags 50-110 us in each reported band, on all samples, inside the main link's
bursts only, and outside them only."""
import json, sys
import numpy as np
from scipy.signal import resample_poly
meta = sys.argv[1]; m = json.load(open(meta)); fs = m["global"]["core:sample_rate"]; fc = m["captures"][0]["core:frequency"]
x = np.fromfile(meta.replace(".sigmf-meta", ".sigmf-data"), dtype=np.complex64)
# main-link burst mask (from analyze.py, ms)
B = [(0, 4.739), (5.886, 7.181), (11.339, 21.180), (25.344, 25.824), (26.157, 27.543), (28.3, 29.798), (30.133, 31.461), (31.795, 32.552)]
t = np.arange(len(x)) / fs * 1e3
inb = np.zeros(len(x), bool)
for a, b in B: inb |= (t >= a - 0.05) & (t <= b + 0.05)
for name, f0, bw, tu in [("Tu77", 2418.488, 25.26, 77.001), ("Tu83", 2423.481, 5.62, 83.001), ("Tu74", 2425.966, 10.34, 74.0),
                         ("main Tu91.4", 2425.519, 9.46, 91.4286)]:
    n = np.arange(len(x)); y = x * np.exp(-2j*np.pi*(f0*1e6-fc)/fs*n).astype(np.complex64)
    f = np.fft.fft(y); fr = np.fft.fftfreq(len(y), 1/fs); f[np.abs(fr) > bw*1e6/2] = 0; y = np.fft.ifft(f).astype(np.complex64)
    lags = np.arange(int(50e-6*fs), int(110e-6*fs))
    def rho(mask):
        out = []
        for L in lags:
            mm = mask[:-L] & mask[L:]
            a, b = y[:-L][mm], y[L:][mm]
            out.append(abs(np.vdot(b, a)) / np.sqrt(np.vdot(a, a).real * np.vdot(b, b).real))
        return np.array(out)
    for lab, mk in [("all", np.ones(len(x), bool)), ("in bursts", inb), ("outside", ~inb)]:
        r = rho(mk); i = int(np.argmax(r)); k = int(round(tu*1e-6*fs)) - lags[0]
        med = np.median(r)
        print(f"{name:12s} {lab:10s}: rho at reported Tu {r[k]:.4f} (median over lags {med:.4f}, x{r[k]/med:.1f}); "
              f"strongest lag {lags[i]/fs*1e6:.2f} us rho {r[i]:.4f}")
