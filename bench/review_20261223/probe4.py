"""Fine look at a time window on one 20 MHz channel: 10 us power profile, STF and cp64 per 50 us."""
import sys, numpy as np, scipy.signal as ss
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.wifi.ofdm_rx import cp_score
x, fs, fc, _ = load_capture(sys.argv[1]); x = np.asarray(x, np.complex64)
fch = float(sys.argv[2])*1e6; t0, t1 = float(sys.argv[3]), float(sys.argv[4])
a, b = int((t0-0.05)*1e-3*fs), int((t1+0.05)*1e-3*fs); xs = x[a:b]
z = xs * np.exp(-2j*np.pi*(fch-fc)/fs*np.arange(a, b)).astype(np.complex64)
z = ss.resample_poly(z, 125, 384); r = 20e6; z = ss.lfilter(ss.firwin(127, 0.85), 1, z)[63:]
tz = (t0-0.05) + np.arange(len(z))/r*1e3
L = 16; c = z[:-L]*np.conj(z[L:]); w = np.ones(128)
stf = np.abs(np.convolve(c, w, 'same'))/(np.convolve(np.abs(z[L:])**2, w, 'same')+1e-20)
blk = int(float(sys.argv[5]) * 1e-6 * r) if len(sys.argv) > 5 else 1000
for i in range(0, len(z)-blk, blk):
    q = z[i:i+blk]; P = 10*np.log10(np.mean(np.abs(q)**2))
    f, S = ss.welch(q, r, nperseg=128, return_onesided=False); S = np.fft.fftshift(S); f = np.fft.fftshift(f)
    occ = f[S > S.max()/10]; lo, hi = occ.min()/1e6, occ.max()/1e6
    print(f"{tz[i]:7.3f} ms  P {P:5.1f}  STF {stf[i:i+blk].max():.2f}  cp64 {cp_score(q, 64):.2f}/{np.median([cp_score(q,l) for l in (37,51,77,93)]):.2f}  -10dB {lo:+5.1f}..{hi:+5.1f}")
