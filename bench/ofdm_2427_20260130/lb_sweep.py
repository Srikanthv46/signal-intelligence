#!/usr/bin/env python3
"""Bench: Lightbridge preamble search (digital_vtx/lightbridge.py) vs in-band SNR, on the testdata capture.

    .venv/bin/python bench/ofdm_2427_20260130/lb_sweep.py [--levels 0,-3,-6,-9,-12] [--seeds 3] [--d 64] [--noise-only 4]

White noise is added so the link's in-band SNR (bench/lowsnr/sweep.py inband(): band power over its on-windows /
the floor in the band) is each level; a level passes for a seed when a link within 30 kHz of 2425.515 MHz is found.
--noise-only k: k blocks of pure noise (61.44 MS/s at 2427 and 5787 MHz): any link is a false alarm.
"""
import argparse
import dataclasses
import sys
import time
from pathlib import Path

import numpy as np
from scipy import fft as sfft

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "bench/lowsnr"))
from spectrum_intel.core import common as C  # noqa: E402
from spectrum_intel.receivers.digital_vtx import detector as DT, lightbridge as LB, preamble as PR  # noqa: E402

CAP = REPO / "testdata/live/LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz/LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz.sigmf-meta"
TRUE = 2425.515e6
REF = dict(f_low_hz=2420.785e6, f_high_hz=2430.245e6, t_start_s=0.0, t_end_s=0.0325)


def run(x, fs, fc, S):
    X = sfft.fft(x, workers=-1)
    nz = C.noise_floor_psd(x)["floor_power_per_sample"]
    t = time.time()
    links = PR.search(S, lambda f, h, r: DT._slice32(X, fs, f, h, r), fs, fc, len(x), nz)
    return links, time.time() - t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--levels", default="0,-3,-6,-9,-12")
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--d", type=int, default=LB.D)
    ap.add_argument("--noise-only", type=int, default=0)
    ap.add_argument("--set", default="", help="spec overrides k=v,k=v (n_fold, z_fold, n_raw, z_raw, z_coh, ...)")
    a = ap.parse_args()
    kw = {k: type(getattr(LB.SPEC, k))(v) for k, v in (kv.split("=") for kv in a.set.split(",") if kv)}
    S = dataclasses.replace(LB.SPEC, d=a.d, name=f"lightbridge_d{a.d}_{a.set}", **kw)
    print("spec overrides", kw)
    x, fs, fc, _ = C.load_capture(str(CAP))
    x = np.asarray(x, np.complex64)
    import sweep
    ps, pn, bw = sweep.inband(x, fs, fc, REF)
    print(f"clean in-band SNR {10 * np.log10(ps / pn):.1f} dB; D = {a.d}")
    links, dt = run(x, fs, fc, S)
    print(f"clean: {[(round((fc + l['center_off']) / 1e6, 4), [round(b[0] * 1e3, 3) for b in l['bursts']], round(l['z'], 1), round(l['snr_db'], 1)) for l in links]} {dt:.2f} s")
    for lev in [float(v) for v in a.levels.split(",")]:
        add = (ps / 10 ** (lev / 10) - pn) * fs / bw
        res = []
        for sd in range(a.seeds):
            rng = np.random.default_rng(1000 + sd)
            y = (x + (rng.standard_normal(len(x)) + 1j * rng.standard_normal(len(x))).astype(np.complex64)
                 * np.float32(np.sqrt(add / 2))).astype(np.complex64)
            links, dt = run(y, fs, fc, S)
            hit = [l for l in links if abs(fc + l["center_off"] - TRUE) < 30e3]
            false = [l for l in links if l not in hit]
            res.append((bool(hit), round(hit[0]["z"], 1) if hit else None, len(hit[0]["bursts"]) if hit else 0,
                        len(false), round(dt, 2)))
        print(f"  {lev:6.1f} dB: {sum(r[0] for r in res)}/{len(res)} found  (z, preambles, false, s) {[r[1:] for r in res]}",
              flush=True)
    for k in range(a.noise_only):
        rng = np.random.default_rng(50 + k)
        y = ((rng.standard_normal(len(x)) + 1j * rng.standard_normal(len(x))) / np.sqrt(2)).astype(np.complex64)
        for f0 in (2427e6, 5787e6):
            links, dt = run(y, fs, f0, S)
            print(f"  noise {k} at {f0 / 1e6:.0f} MHz: {len(links)} links {[(round(l['z'], 1)) for l in links]} {dt:.2f} s")


if __name__ == "__main__":
    main()
