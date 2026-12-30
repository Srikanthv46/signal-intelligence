"""Full WifiDetector.run on the review capture at a given STF threshold, then non-HT payload FCS for new frames."""
import sys, numpy as np
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.wifi import ofdm_rx as W, payload as PL
x, fs, fc, _ = load_capture(sys.argv[1]); x = np.asarray(x, np.complex64)
thr = float(sys.argv[2])
det = W.WifiDetector(fs, fc, stf_thresh=thr)
det.channels = [c for c in det.channels if abs(c["freq_hz"] - 2447e6) < 1e3 or abs(c["freq_hz"] - 2417e6) < 1e3 or abs(c["freq_hz"]-2412e6) < 1e3]
for p in det.run(x):
    rx, off, uh = p.extra.pop("_rx")
    res = None
    if p.fmt == "NON_HT" and rx is not None:
        try: res = PL.decode_nonht_payload(rx, p.lsig_rate_mbps, p.lsig_length, off, uh)
        except Exception as e: res = f"err {e}"
    fcs = res.get("fcs_ok") if isinstance(res, dict) else res
    mac = PL.parse_mac(res["mpdu"]) if isinstance(res, dict) and res.get("fcs_ok") and res.get("mpdu") is not None else None
    print(f"{p.channel:5s} t {p.start_us/1e3:7.3f} ms {p.fmt:6s} {p.lsig_rate_mbps}M len {p.lsig_length:5d} snr {p.snr_db:5.1f} cfo {p.cfo_khz:7.2f} kHz stf {p.stf_metric:.2f} ev {p.extra.get('evidence')} fcs {fcs} {mac if mac else ''}")
