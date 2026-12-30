"""(a) WifiDetector on one channel at several STF thresholds; (b) U1 numerology at 20 vs 10 MHz Wi-Fi."""
import sys, numpy as np, scipy.signal as ss
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.wifi import ofdm_rx as W
x, fs, fc, _ = load_capture(sys.argv[1]); x = np.asarray(x, np.complex64)
print("channels:", [(c.get("name"), c["freq_hz"]/1e6) for c in W.channel_plan(fc, fs, 60e6)][:20])
for thr in (0.75, 0.65, 0.55):
    det = W.WifiDetector(fs, fc, stf_thresh=thr)
    ch = [c for c in det.channels if abs(c["freq_hz"]-2447e6) < 1e3]
    if not ch: print("no ch 2447"); break
    x20 = det.baseband(x, ch[0]["freq_hz"]-fc)
    pk = det.detect_channel(x20, ch[0])
    print(f"thr {thr}: ", [(round(p["start20"]/20/1e3, 3) if "start20" in p else None, {k: p.get(k) for k in ("fmt","rate_mbps","length","fcs_ok","snr_db","mcs")}) for p in pk])
    print("   rejects:", [(round(r["start20"]/20e3, 3), r["reason"], round(r["stf"], 2)) for r in det.rejects][:15])
print("keys:", sorted(pk[0].keys()))
for p in pk:
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in p.items() if not isinstance(v, (np.ndarray, list, dict)) or k in ("extra",)})
