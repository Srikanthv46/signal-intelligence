"""U1: decode Wi-Fi ch1 (2412 MHz) at the capture's lower edge by allowing more missing bandwidth."""
import sys, numpy as np
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.wifi import ofdm_rx as W, payload as PL
x, fs, fc, _ = load_capture(sys.argv[1]); x = np.asarray(x, np.complex64)
mm = float(sys.argv[2])*1e6
chans = [c for c in W.channel_plan(fc, fs, 60e6, max_missing_hz=mm) if c["freq_hz"] <= 2412e6]
print("chans", [(c["name"], c["freq_hz"]/1e6, round(c.get("usable_half_hz", 0)/1e6, 2), c["offset_hz"]/1e6) for c in chans])
det = W.WifiDetector(fs, fc, channels=chans)
for p in det.run(x):
    rx, off, uh = p.extra.pop("_rx")
    res = PL.decode_nonht_payload(rx, p.lsig_rate_mbps, p.lsig_length, off, uh) if p.fmt == "NON_HT" and rx is not None else None
    s = res[3]["summary"] if res and res[1] else ("fcs fail" if res else "")
    print(f"{p.channel:6s} c {p.center_mhz:9.3f} t {p.start_us/1e3:7.3f} {p.fmt:6s} {p.lsig_rate_mbps}M len {p.lsig_length} dur {p.duration_us} snr {p.snr_db} cfo {p.cfo_khz} stf {p.stf_metric} erased {p.extra.get('erased_subcarriers')} {s}")
print("rejects", [(round(r['start20']/20e3,3), r['reason']) for r in det.rejects])
