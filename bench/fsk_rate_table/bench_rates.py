#!/usr/bin/env python3
"""bench_rates.py -- what rc_link measures and labels for every data-sheet FSK rate (synthetic bench).

For each radio-chip rate / deviation (SX1280 FLRC + GFSK, nRF24, CC2500 / A7105, BLE 2M) a 2.4 GHz FHSS link is
synthesised on white noise (one packet per ms on a 2 MHz grid), run through detect_fsk, and the per-packet label,
measured symbol rate and deviation are recorded. Sets and checks the FSK_CLASSES rate ranges.

  cd python && nice -n 19 ../.venv/bin/python ../bench/fsk_rate_table/bench_rates.py [--snr 20] [--seeds 3]
"""
import argparse, json, sys
from collections import Counter
import numpy as np
from spectrum_intel.receivers.rc_link import detector as D, synth as S

FS, FC = 61.44e6, 2440e6
# (name, bit rate, deviation Hz, BT, bytes)  -- data-sheet operating points
POINTS = [
    ("SX1280 FLRC 2.6M", 2.6e6, 650e3, 0.5, 32), ("SX1280 FLRC 2.08M", 2.08e6, 520e3, 0.5, 32),
    ("SX1280 GFSK 2.0M h0.5 / BLE 2M", 2.0e6, 500e3, 0.5, 32), ("nRF24 2M", 2.0e6, 320e3, 0.5, 32),
    ("SX1280 GFSK 1.6M h0.5", 1.6e6, 400e3, 0.5, 32), ("SX1280 GFSK 1.6M h1", 1.6e6, 800e3, 0.5, 32),
    ("SX1280 FLRC 1.3M", 1.3e6, 325e3, 0.5, 32), ("SX1280 FLRC 1.04M", 1.04e6, 260e3, 0.5, 32),
    ("nRF24 1M", 1.0e6, 160e3, 0.5, 32), ("SX1280 GFSK 0.8M h0.5", 0.8e6, 200e3, 0.5, 32),
    ("SX1280 GFSK 0.8M h1", 0.8e6, 400e3, 0.5, 32),
    ("SX1280 FLRC 0.65M", 0.65e6, 162.5e3, 0.5, 30), ("SX1280 FLRC 0.52M", 0.52e6, 130e3, 0.5, 30),
    ("SX1280 GFSK 0.5M h0.5", 0.5e6, 125e3, 0.5, 30), ("A7105 AFHDS2A 0.5M", 0.5e6, 186e3, 0.5, 30),
    ("SX1280 GFSK 0.4M h0.5", 0.4e6, 100e3, 0.5, 24), ("SX1280 GFSK 0.4M h1", 0.4e6, 200e3, 0.5, 24),
    ("SX1280 FLRC 0.325M", 0.325e6, 81.25e3, 0.5, 20), ("ELRS LR1121 GFSK 0.3M", 0.3e6, 100e3, 0.5, 12),
    ("SX1280 FLRC 0.26M", 0.26e6, 65e3, 0.5, 20), ("nRF24 250k", 0.25e6, 160e3, 0.5, 20),
    ("SX1280 GFSK 0.25M h0.5", 0.25e6, 62.5e3, 0.5, 20), ("CC2500 HoTT/Hitec MSK 250k", 0.25e6, 62.5e3, 0.5, 20),
    ("SX1280 GFSK 0.125M h0.5", 0.125e6, 31.25e3, 0.5, 16), ("SX1280 GFSK 0.125M h1", 0.125e6, 62.5e3, 0.5, 16),
    ("CC2500 S-FHSS 128k", 0.1281e6, 38.1e3, 0.5, 16), ("CC2500 FrSky LBT 100k", 0.1e6, 70e3, 0.5, 16),
    ("CC2500 FrSky D16 70k", 0.07e6, 57e3, 0.5, 30),
]


def run(name, R, dev, bt, nb, snr, seed):
    rng = np.random.default_rng(seed)
    x = S.noise_capture(rng=np.random.default_rng(1000 + seed))
    ch = np.arange(FC - 24e6, FC + 24e6, 2.0e6) + 0.3e6
    b = S.gfsk_fhss_link(bitrate=R, dev_hz=dev, n_bytes=nb, interval_us=1000, channels=ch, bt=bt, rng=rng,
                         f_window=(FC - 26e6, FC + 26e6), dur_s=len(x) / FS - 1e-3)[:8]
    y, b = S.embed(x, FS, FC, b, snr)
    ems = D.detect_fsk(y, np.fft.fft(y), FS, FC)
    out = []
    for bb in b:
        ft = bb["f_hz"] + bb["info"].get("cfo_hz", 0.0)
        m = [e for e in ems if abs(e.center_mhz * 1e6 - ft) < max(bb["bw_hz"], 300e3)
             and e.start_us < bb["t1_us"] and e.end_us > bb["t0_us"]]
        if not m:
            out.append(("missed", None, None)); continue
        e = max(m, key=lambda e: e.end_us - e.start_us)
        out.append((e.label, e.features.get("symbol_rate"), e.features.get("dev_hz")))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snr", type=float, default=20.0)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--json")
    a = ap.parse_args()
    res = {}
    for name, R, dev, bt, nb in POINTS:
        rows = [r for s in range(a.seeds) for r in run(name, R, dev, bt, nb, a.snr, s)]
        rs = [r[1] for r in rows if r[1]]; ds = [r[2] for r in rows if r[2]]
        lab = Counter(r[0] for r in rows)
        res[name] = dict(rate=R, dev=dev, labels=dict(lab),
                         rate_med=float(np.median(rs)) if rs else None,
                         rate_err_pct=[round(100 * (min(rs) / R - 1), 1), round(100 * (max(rs) / R - 1), 1)] if rs else None,
                         dev_med=float(np.median(ds)) if ds else None)
        q = res[name]
        print(f"{name:32s} R {R/1e3:7.1f}k  meas {q['rate_med'] and q['rate_med']/1e3 or 0:7.1f}k "
              f"err% {q['rate_err_pct']}  dev {q['dev_med'] and q['dev_med']/1e3 or 0:6.1f}k (true {dev/1e3:.1f})  {dict(lab)}",
              flush=True)
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    sys.exit(main())
