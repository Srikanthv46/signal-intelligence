"""Run the Python Wi-Fi OFDM detector (all channels) on the review capture; list PPDUs in the box windows + timing."""
import sys, time, numpy as np
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.wifi import ofdm_rx as W
x, fs, fc, _ = load_capture(sys.argv[1]); x = np.asarray(x, np.complex64)
for hb in (False, True):
    det = W.WifiDetector(fs, fc, half_band=hb)
    t = time.perf_counter(); pk = det.run(x); dt = time.perf_counter() - t
    print(f"half_band={hb}: {len(pk)} PPDUs, {dt*1e3:.0f} ms, channels {[c['name'] for c in det.channels]}")
    for p in pk:
        if p.extra.get("stf_half_band") or p.channel == "2g1" or 0.9e3 < p.start_us < 1.1e3 or 5.5e3 < p.start_us < 5.7e3:
            print(f"   {p.channel} {p.center_mhz} t {p.start_us/1e3:.3f} {p.fmt} {p.lsig_rate_mbps}M len {p.lsig_length} snr {p.snr_db} cfo {p.cfo_khz} stf {p.stf_metric} half {p.extra.get('stf_half_band', False)} ev {p.extra.get('evidence')}")
import collections
det = W.WifiDetector(fs, fc); calls = collections.Counter()
orig = det._half_band_at
def wrap(*a): calls["half"] += 1; return orig(*a)
det._half_band_at = wrap; det.run(x); print("half-band window tests:", calls["half"])
