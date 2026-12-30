"""Half-band STF metric: L-STF tones sit on both sides of DC, so each 10 MHz half is 0.8 us periodic on its own.
A narrowband signal in one half lowers the full-band metric but not the other half's."""
import sys, numpy as np, scipy.signal as ss, time
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.wifi import ofdm_rx as W
x, fs, fc, _ = load_capture(sys.argv[1]); x = np.asarray(x, np.complex64)
det = W.WifiDetector(fs, fc)
ch = [c for c in det.channels if abs(c["freq_hz"]-2447e6) < 1e3][0]
x20 = det.baseband(x, ch["offset_hz"])
def metric(r):
    P, R = W.WifiDetector.stf_metric(r); return np.abs(P)/(R+1e-20), R/48
h = ss.firwin(63, 4.6e6, fs=20e6)                     # 0..9.2 MHz half after a +-4.6 MHz shift
n = np.arange(len(x20))
t0 = time.perf_counter()
lo = np.convolve(x20*np.exp(2j*np.pi*4.6e6/20e6*n), h, "same"); hi = np.convolve(x20*np.exp(-2j*np.pi*4.6e6/20e6*n), h, "same")
Mf, _ = metric(x20); Ml, _ = metric(lo); Mh, _ = metric(hi)
print(f"half-band cost {1e3*(time.perf_counter()-t0):.0f} ms for {len(x20)/20e3:.1f} ms of channel")
for t in (0.996, 3.424, 5.574, 7.822, 19.542, 24.951):
    s = int(t*20e3); sl = slice(s-40, s+140)
    print(f"t {t:7.3f}: full {Mf[sl].max():.2f}  lower {Ml[sl].max():.2f}  upper {Mh[sl].max():.2f}")
# false-alarm check: fraction of samples with half-band metric > 0.9 for >= 50 samples, excluding decoded/known PPDUs
for name, M in (("full", Mf), ("lower", Ml), ("upper", Mh)):
    ok = M > 0.9; d = np.diff(np.r_[0, ok.astype(np.int8), 0]); st = np.where(d == 1)[0]; en = np.where(d == -1)[0]
    runs = [(round(a/20e3, 3), int(b-a)) for a, b in zip(st, en) if b-a >= 50]
    print(name, "plateaus>0.9 x50:", runs)
