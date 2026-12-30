#!/usr/bin/env python3
"""Box mode, C++ vs Python: the same detection boxes through Engine.analyze_box and si_analyze --box.

    .venv/bin/python c++/tools/box_parity.py --cpp c++/build/si_analyze [--lane wifi|ctrl] [--inputs a,b]
                                             [--max-per-input 12]

Boxes come from the testdata: each burst of a box-capable receiver's signal in the Python block report (cached in
out/parity_cache/box_blocks/) is cut the way a detector plus extractor cuts a detection: the span from the burst's
start, at most MAX_BOX_S long (100,000 samples at 61.44 MSps), mixed to the box centre on a 0.5 MHz grid and
low-passed (order-11 Butterworth, zero phase) to the rounded box width. Each box goes through both implementations
with the box-capable receivers enabled; the responses are compared like c++/tools/parity.py compares reports (every
field; numbers to the last decimal Python shows), ignoring timings and the engine block. Exit status 1 on any
difference.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.signal import butter, sosfiltfilt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parity  # noqa: E402

REPO = parity.REPO
CACHE = REPO / "out" / "parity_cache" / "box_blocks"
MAX_BOX_S = 100_000 / 61.44e6
# lane -> (receivers, decoders whose signals give the boxes)
LANES = {"wifi": (["wifi"], {"wifi_ofdm", "wifi_ofdm_scaled", "wifi_dsss"}), "ctrl": (["rc_link"], {"rc_link"})}
BOX_RECEIVERS, BOX_DECODERS = LANES["wifi"]
IGNORE = {"timing_ms", "engine"}


def extractor_cut(x, fs, fc, t0, t1, f_lo, f_hi, max_s=MAX_BOX_S):
    """A detection [t0, t1] x [f_lo, f_hi] cut like a detector + extractor: (iq, box centre, span lo, span hi)."""
    i0 = int(round(t0 * fs))
    n = min(int(round((t1 - t0) * fs)), int(max_s * fs), len(x) - i0)
    pre = int(0.05 * n)
    a = max(0, i0 - pre)
    cf = round((0.5 * (f_lo + f_hi) - fc) / 1e6 * 2) / 2 * 1e6
    bw = max(0.5, round((f_hi - f_lo) / 1e6 * 2) / 2) * 1e6
    seg = x[a:i0 + n] * np.exp(-2j * np.pi * cf / fs * np.arange(a, i0 + n))
    y = sosfiltfilt(butter(11, min(0.99, bw / fs), output="sos"), seg, padlen=min(36, max(0, len(seg) - 1)))
    return y[i0 - a:].astype(np.complex64), fc + cf, fc + cf - bw / 2, fc + cf + bw / 2


def block_report(inp):
    d = CACHE if BOX_RECEIVERS == ["wifi"] else CACHE.with_name("box_blocks_" + "_".join(BOX_RECEIVERS))
    d.mkdir(parents=True, exist_ok=True)
    f = d / f"{inp['name']}.json"
    if f.exists():
        return json.loads(f.read_text())
    r = parity.python_report(inp, BOX_RECEIVERS)
    f.write_text(json.dumps(r))
    return r


def load(inp):
    if inp["kind"] == "sigmf":
        from spectrum_intel.io.sigmf import load as L
        c = L(inp["path"])
        return np.asarray(c.iq, np.complex64), float(c.fs), float(c.fc)
    return np.fromfile(inp["path"], np.complex64), inp["fs"], inp["fc"]


def boxes(rep, x, fs, fc, max_n):
    out = []
    for s in rep["signals"]:
        if (s.get("features") or {}).get("decoder") not in BOX_DECODERS:
            continue
        bs = (s.get("features") or {}).get("bursts") or [
            {k: s[k] for k in ("t_start_s", "t_end_s", "f_low_hz", "f_high_hz")}]
        if "f_low_hz" not in bs[0]:                       # rc_link bursts carry a centre: the signal's span, x1.5
            half = 1.5 * max(0.25e6, 0.5 * (s["f_high_hz"] - s["f_low_hz"]))
            bs = [dict(b, f_low_hz=b["f_center_hz"] - half, f_high_hz=b["f_center_hz"] + half)
                  for b in (s["decoded"]["fields"].get("bursts") or [])]
            if not bs:
                continue
        for b in bs[::max(1, len(bs) // 4)][:4]:
            if b["t_end_s"] <= b["t_start_s"]:
                continue
            iq, bfc, lo, hi = extractor_cut(x, fs, fc, b["t_start_s"], b["t_end_s"], b["f_low_hz"], b["f_high_hz"])
            if lo < fc - fs / 2 or hi > fc + fs / 2 or len(iq) < 16:
                continue                               # outside the sampled band: no real box
            out.append((iq, bfc, lo, hi))
    return out[:max_n]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpp", required=True)
    ap.add_argument("--inputs", default="")
    ap.add_argument("--max-per-input", type=int, default=12)
    ap.add_argument("--lane", default="wifi", choices=sorted(LANES))
    a = ap.parse_args()
    global BOX_RECEIVERS, BOX_DECODERS
    BOX_RECEIVERS, BOX_DECODERS = LANES[a.lane]
    os.environ.setdefault("SPECTRUM_INTEL_THREADS", "1")
    from spectrum_intel.api import Engine
    eng = Engine(enable=BOX_RECEIVERS)
    sel = set(filter(None, a.inputs.split(",")))
    n_box = n_ok = 0
    bad = []
    with tempfile.TemporaryDirectory() as tmp:
        for inp in parity.inputs():
            if sel and inp["name"] not in sel and inp["group"] not in sel:
                continue
            rep = block_report(inp)
            if not any((s.get("features") or {}).get("decoder") in BOX_DECODERS for s in rep["signals"]):
                continue
            x, fs, fc = load(inp)
            for k, (iq, bfc, lo, hi) in enumerate(boxes(rep, x, fs, fc, a.max_per_input)):
                name = f"{inp['name']}_box{k}"
                py = eng.analyze_box(iq, fs, bfc, lo, hi, source_id=name)
                f = Path(tmp) / f"{name}.cf32"
                iq.tofile(f)
                cmd = [a.cpp, "--raw", str(f), "--format", "cf32", "--fs", repr(fs), "--fc", repr(bfc),
                       "--box", f"{lo!r}:{hi!r}", "--enable", ",".join(BOX_RECEIVERS), "--threads", "1",
                       "--indent", "-1"]
                cc = json.loads(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout)
                py = json.loads(json.dumps(py, default=str))
                for r in (py, cc):
                    for c in r.get("coverage") or []:
                        c.pop("time_s", None)
                d = []
                parity.diff({k_: v for k_, v in py.items() if k_ not in IGNORE},
                            {k_: v for k_, v in cc.items() if k_ not in IGNORE}, name, d)
                n_box += 1
                n_ok += not d
                if d:
                    bad.append((name, d))
                print(f"{name:55s} {len(py['signals']):2d} signals  {'identical' if not d else f'{len(d)} DIFFS'}",
                      flush=True)
    for name, d in bad:
        print(f"\n== {name}")
        for line in d[:20]:
            print("  ", line)
    print(f"\n{n_ok}/{n_box} boxes identical")
    sys.exit(0 if n_ok == n_box else 1)


if __name__ == "__main__":
    main()
