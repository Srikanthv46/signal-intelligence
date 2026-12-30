"""U1: off-grid Wi-Fi scan 2408-2424 MHz (1 MHz step) + burst PSD vs quiet PSD."""
import sys, numpy as np, scipy.signal as ss
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.wifi import ofdm_rx as W, payload as PL
x, fs, fc, _ = load_capture(sys.argv[1]); x = np.asarray(x, np.complex64)
det = W.WifiDetector(fs, fc, stf_thresh=0.75, scan_step_hz=1e6)
det.channels = [c for c in det.channels if 2407e6 <= c["freq_hz"] <= 2424e6]
print("scan centres", [c["freq_hz"]/1e6 for c in det.channels])
for p in det.run(x):
    rx, off, uh = p.extra.pop("_rx")
    if not (5.5e3 < p.start_us < 8.2e3): continue
    res = PL.decode_nonht_payload(rx, p.lsig_rate_mbps, p.lsig_length, off, uh) if p.fmt == "NON_HT" and rx is not None else None
    s = res[3]["summary"] if res and res[1] else ("fcs fail" if res else "")
    print(f"{p.channel:6s} c {p.center_mhz:9.3f} t {p.start_us/1e3:7.3f} {p.fmt:6s} {p.lsig_rate_mbps}M len {p.lsig_length} snr {p.snr_db} cfo {p.cfo_khz} stf {p.stf_metric} {s}")
def psd(a, b):
    f, P = ss.welch(x[int(a*fs):int(b*fs)], fs, nperseg=2048, return_onesided=False); o = np.argsort(f); return f[o]+fc, 10*np.log10(P[o])
f, Pb = psd(5.94e-3, 7.70e-3); _, Pq = psd(7.85e-3, 7.9e-3) if False else psd(9.0e-3, 9.6e-3)
ex = Pb - np.median(np.vstack([psd(t, t+0.3e-3)[1] for t in np.arange(0, 32e-3, 0.3e-3)]), axis=0)
for lo in np.arange(2400, 2432, 1.0):
    m = (f >= lo*1e6) & (f < (lo+1)*1e6); print(f"{lo:.0f} MHz: burst-minus-median {ex[m].mean():5.1f} dB")
