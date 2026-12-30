#!/usr/bin/env python3
"""Bench: how weak can each signal get? AWGN sweep of the library on testdata (Python), one case per signal.

    .venv/bin/python bench/lowsnr/sweep.py list
    .venv/bin/python bench/lowsnr/sweep.py run [--cases a,b] [--levels 10,6,3,0,-3,-6,-10] [--seeds 3] [--tag T]
    .venv/bin/python bench/lowsnr/sweep.py table [--tag T]

A case (cases.json) names a testdata input, the receivers to run (only those: the time is theirs) and a regex for
the label of the target signal. The clean run gives the reference: the target's band, time span and decode status.
In-band SNR of the reference = band power over its time span (on-windows above the floor) / the capture's noise
floor in that band (core noise_floor_psd). For each level, white noise is added so the target's in-band SNR is that
level, and the case passes "detect" when a signal with the label regex overlaps >= half the reference band, "decode"
when such a signal also has the reference's decode status "success" (only judged where the clean run decoded).
Results: out/lowsnr/<tag>/<case>.json; `table` prints the lowest level passing in >= 2/3 of the seeds, and the
receiver time per block.
"""
import argparse
import json
import re
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "c++" / "tools"))
sys.path.insert(0, str(REPO / "python"))
import parity  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = REPO / "out" / "lowsnr"


def load(inp):
    from spectrum_intel.io.sigmf import Capture
    if inp["kind"] == "sigmf":
        cap = Capture.from_sigmf(inp["path"]) if hasattr(Capture, "from_sigmf") else None
        if cap is None:
            from spectrum_intel.core.common import load_capture
            x, fs, fc, _ = load_capture(inp["path"])
            return np.asarray(x, np.complex64), fs, fc
        return np.asarray(cap.iq, np.complex64), cap.fs, cap.fc
    return np.fromfile(inp["path"], np.complex64), inp["fs"], inp["fc"]


def report(x, fs, fc, name, receivers, ppm):
    from spectrum_intel.analyze import analyze
    from spectrum_intel.decode import registry
    from spectrum_intel.io.sigmf import Capture
    from spectrum_intel.report.writer import build
    p = {"ppm": ppm, "source": "caller (IQBlock.receiver_ppm)"} if ppm is not None else None
    t = time.time()
    a = analyze(Capture.from_iq(x, fs, fc, name=name), None, registry.plugins(receivers), ppm=p)
    dt = time.time() - t
    for s in a.signals:
        s.features.pop("_video_frame", None)
        s.features.pop("_audio", None)
    r = json.loads(json.dumps(build(a), default=str))
    return r, dt


def targets(r, rx):
    return [s for s in r["signals"] if re.search(rx, s["label"])]


def overlap(s, ref):
    ov = min(s["f_high_hz"], ref["f_high_hz"]) - max(s["f_low_hz"], ref["f_low_hz"])
    return ov >= 0.5 * min(ref["f_high_hz"] - ref["f_low_hz"], s["f_high_hz"] - s["f_low_hz"])


def inband(x, fs, fc, ref):
    """(signal power, noise power) per sample in the reference band, over its on-windows."""
    from spectrum_intel.core.common import noise_floor_psd
    lo, hi = ref["f_low_hz"] - fc, ref["f_high_hz"] - fc
    bw = max(hi - lo, 1e3)
    X = np.fft.fft(x)
    f = np.fft.fftfreq(len(x), 1 / fs)
    X[(f < lo) | (f > hi)] = 0
    y = np.fft.ifft(X)
    a = max(0, int(ref["t_start_s"] * fs))
    b = min(len(x), max(a + 1, int(ref["t_end_s"] * fs)))
    p = np.abs(y[a:b]) ** 2
    pn = noise_floor_psd(x)["floor_power_per_sample"] * bw / fs
    w = max(1, int(max(20e-6, 50 / bw) * fs))
    nb = len(p) // w
    if nb == 0:
        return float(p.mean()) - pn, pn, bw
    blk = p[:nb * w].reshape(nb, w).mean(1)
    on = blk[blk > 2 * pn]
    ps = float(on.mean()) - pn if len(on) else float(blk.mean()) - pn
    return max(ps, 1e-30), pn, bw


def run_case(c, levels, seeds, tag):
    inp = next(i for i in parity.inputs() if i["name"] == c["input"])
    x, fs, fc = load(inp)
    r0, t0 = report(x, fs, fc, inp["name"], c["receivers"], inp.get("ppm"))
    refs = targets(r0, c["label"])
    if not refs:
        return dict(case=c["name"], error="target not found in the clean run", clean_labels=[s["label"] for s in r0["signals"]])
    ref = max(refs, key=lambda s: s.get("snr_db") or -99)
    ps, pn, bw = inband(x, fs, fc, ref)
    snr0 = 10 * np.log10(ps / pn)
    want_dec = ref["decoded"]["status"] == "success"
    rows = []
    for lev in levels:
        if lev > snr0 - 1:
            continue
        add = (ps / 10 ** (lev / 10) - pn) * fs / bw      # white noise per sample over fs
        for sd in range(seeds):
            rng = np.random.default_rng(1000 + sd)
            y = (x + (rng.standard_normal(len(x)) + 1j * rng.standard_normal(len(x))).astype(np.complex64)
                 * np.float32(np.sqrt(add / 2))).astype(np.complex64)
            r, dt = report(y, fs, fc, inp["name"], c["receivers"], inp.get("ppm"))
            hit = [s for s in targets(r, c["label"]) if overlap(s, ref)]
            rows.append(dict(level=lev, seed=sd, detect=bool(hit),
                             decode=bool([s for s in hit if s["decoded"]["status"] == "success"]) if want_dec else None,
                             t_s=round(dt, 3), rx_s=r["processing"]["timings_s"].get("receiver_s")))
            print(f"  {c['name']:28s} {lev:6.1f} dB seed {sd}: detect {rows[-1]['detect']!s:5s} "
                  f"decode {rows[-1]['decode']!s:5s} {dt:6.1f} s", flush=True)
    res = dict(case=c["name"], input=c["input"], receivers=c["receivers"], label=ref["label"],
               band_mhz=[ref["f_low_hz"] / 1e6, ref["f_high_hz"] / 1e6], snr0_db=round(float(snr0), 1),
               clean_decode=ref["decoded"]["status"], clean_s=round(t0, 2),
               clean_rx_s=r0["processing"]["timings_s"].get("receiver_s"), rows=rows)
    d = OUT / tag
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{c['name']}.json").write_text(json.dumps(res, indent=1))
    return res


def threshold(rows, key):
    best = None
    for lev in sorted({r["level"] for r in rows}, reverse=True):
        v = [r[key] for r in rows if r["level"] == lev and r[key] is not None]
        if not v:
            return None
        if sum(v) >= 2 / 3 * len(v):
            best = lev
        else:
            break
    return best


def table(tag):
    print(f"{'case':28s} {'clean SNR':>9s} {'detect >=':>9s} {'decode >=':>9s} {'clean s':>8s}  label")
    for f in sorted((OUT / tag).glob("*.json")):
        r = json.loads(f.read_text())
        if "error" in r:
            print(f"{r['case']:28s} ERROR {r['error']}")
            continue
        d, k = threshold(r["rows"], "detect"), threshold(r["rows"], "decode")
        fmt = lambda v: "-" if v is None else f"{v:.0f} dB"
        print(f"{r['case']:28s} {r['snr0_db']:7.1f} dB {fmt(d):>9s} {fmt(k):>9s} {r['clean_s']:7.1f}  {r['label'][:60]}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("list", "run", "table"))
    ap.add_argument("--cases")
    ap.add_argument("--levels", default="10,6,3,0,-3,-6,-10")
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--tag", default="baseline")
    a = ap.parse_args()
    cases = json.loads((HERE / "cases.json").read_text())
    if a.cases:
        want = set(a.cases.split(","))
        cases = [c for c in cases if c["name"] in want]
    if a.cmd == "list":
        for c in cases:
            print(f"{c['name']:28s} {c['input']:45s} {','.join(c['receivers']):14s} /{c['label']}/")
    elif a.cmd == "table":
        table(a.tag)
    else:
        lv = [float(v) for v in a.levels.split(",")]
        for c in cases:
            print(c["name"], flush=True)
            r = run_case(c, lv, a.seeds, a.tag)
            if "error" in r:
                print("  ", r["error"], r.get("clean_labels"))


if __name__ == "__main__":
    main()
