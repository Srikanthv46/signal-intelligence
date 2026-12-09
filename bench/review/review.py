#!/usr/bin/env python3
"""Bench: the user's review boxes (signal-vault "Review boxes", SigMF annotations in the review queue).

The user boxes what the library missed or got wrong on a block in the signal-vault Signal Intelligence tab and saves
it into the review queue (<signal-vault>/signal-vault-data/review, or $SV_REVIEW_DIR). This tool reads those boxes,
measures the samples inside each one (IQ only, no images), and writes the finding back, which the tab then shows.

    review.py list [--all]                          open boxes (or every box) in the queue
    review.py show <capture> <box> [--rerun [--receivers a,b]]  measure the box's IQ; the library's detections overlapping it
                                                    (--rerun: run the current library on the block again)
    review.py crop <capture> <box> --name NAME      testdata sample: the block cut to the box's time (+ margin),
                  [--out testdata/live] [--pad-ms 1] full band, SigMF ci16 (for testdata/live/<NAME>)
    review.py resolve <capture> <box> --status identified|decoded|unknown --label TEXT --evidence TEXT
                  [--testdata PATH] [--receiver NAME]

<capture>: a .sigmf-meta in the queue (or its name, searched in the queue); <box>: U1, U2, ...
Measurements in `show`: box band and time, SNR over the same band outside the box, occupied bandwidth (99 %,
-10 dB), spectral peaks, bursts (on / off from the envelope) and their period, envelope PAPR and kurtosis
(constant-envelope ~1, OFDM / noise-like ~2), instantaneous frequency (FSK levels, chirp rate), symbol-rate lines
(|x|^2 and the phase differential), OFDM cyclic-prefix lags.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy import signal as ss

REPO = Path(__file__).resolve().parents[2]
SV = REPO.parent / "signal-vault"
try:
    from signal_vault.intel import review as R
except ImportError:                                   # signal-vault not installed in this env
    sys.path.insert(0, str(SV / "src"))
    from signal_vault.intel import review as R


def root() -> Path:
    env = os.environ.get("SV_REVIEW_DIR")
    return Path(env) if env else SV / "signal-vault-data" / "review"


def find_capture(name: str) -> Path:
    p = Path(name)
    if p.suffix == ".sigmf-data":
        p = p.with_suffix(".sigmf-meta")
    if p.exists():
        return p
    hits = [m for m in root().rglob("*.sigmf-meta") if m.name.startswith(name)]
    if len(hits) != 1:
        sys.exit(f"capture {name!r}: {len(hits)} matches in {root()}")
    return hits[0]


def get_box(meta: Path, bid: str) -> R.Box:
    for b in R.load_boxes(meta):
        if b.id == bid:
            return b
    sys.exit(f"no box {bid} in {meta.name}")


def load(meta: Path):
    from spectrum_intel.core.emission import load_capture
    x, fs, fc, _ = load_capture(str(meta))
    return np.asarray(x, np.complex64), float(fs), float(fc)


# ----------------------------------------------------------------------------- measurement
def channelise(x, fs, fc, f_lo, f_hi, guard=0.25):
    """Mix the box band to 0 Hz, low-pass, decimate to ~2.5 x the band. -> (z, fs_out)."""
    bw = max(f_hi - f_lo, 10e3)
    f0 = (f_lo + f_hi) / 2 - fc
    z = x * np.exp(-2j * np.pi * f0 / fs * np.arange(len(x))).astype(np.complex64)
    d = max(1, int(fs / (bw * (1 + 2 * guard) * 1.25)))
    if d > 1:
        z = ss.resample_poly(z, 1, d, window=("kaiser", 8.0))
    fso = fs / d
    taps = ss.firwin(129, min(0.99, bw * (0.5 + guard) / (fso / 2)))
    return ss.lfilter(taps, 1, z).astype(np.complex64)[64:], fso


def lines(v, fs, lo, hi, k=3):
    V = np.abs(np.fft.rfft((v - v.mean()) * np.hanning(len(v))))
    f = np.fft.rfftfreq(len(v), 1 / fs)
    s = (f >= lo) & (f <= hi)
    if s.sum() < 8:
        return []
    Vs = V[s] / (np.median(V[s]) + 1e-20)
    i = np.argsort(Vs)[-k:][::-1]
    return [(round(float(f[s][j]), 1), round(float(Vs[j]), 1)) for j in i if Vs[j] > 6]


def bursts_of(env_db, dt, floor_db, peak_db, min_s=20e-6):
    thr = floor_db + max(3.0, 0.5 * (peak_db - floor_db))
    on = env_db > thr
    out, a = [], None
    for i, v in enumerate(np.append(on, False)):
        if v and a is None:
            a = i
        elif not v and a is not None:
            if (i - a) * dt >= min_s:
                out.append((a * dt, (i - a) * dt))
            a = None
    return out, thr


def measure(x, fs, fc, b: R.Box) -> dict:
    n = len(x)
    s0, s1 = max(0, int(b.t0_s * fs)), min(n, int(b.t1_s * fs))
    z_all, fso = channelise(x, fs, fc, b.f_lo_hz, b.f_hi_hz)
    d = fs / fso
    a0, a1 = int(s0 / d), max(int(s0 / d) + 16, int(s1 / d))
    z = z_all[a0:a1]
    rest = np.concatenate([z_all[:a0], z_all[a1:]])
    out = {"box": {"f_lo_mhz": round(b.f_lo_hz / 1e6, 4), "f_hi_mhz": round(b.f_hi_hz / 1e6, 4),
                   "t0_ms": round(b.t0_s * 1e3, 3), "t1_ms": round(b.t1_s * 1e3, 3), "kind": b.kind, "note": b.note},
           "channel_fs_khz": round(fso / 1e3, 1)}
    if len(z) < 64:
        out["error"] = "box too short for measurement"
        return out
    nper = int(min(4096, 2 ** np.floor(np.log2(max(64, len(z) // 4)))))
    f, P = ss.welch(z, fso, nperseg=nper, return_onesided=False)
    f, P = np.fft.fftshift(f), np.fft.fftshift(P)
    inb = np.abs(f) <= (b.f_hi_hz - b.f_lo_hz) / 2
    if len(rest) >= nper:
        _, Pr = ss.welch(rest, fso, nperseg=nper, return_onesided=False)
        # the rest of the block may be busier than the box (Wi-Fi elsewhere in time): never above the box's own
        # quiet bins
        floor = min(float(np.median(np.fft.fftshift(Pr)[inb])), float(np.percentile(P[inb], 10)))
    else:
        floor = float(np.percentile(P[inb], 10))
    Pin = np.where(inb, P, 0)
    Ps = np.clip(Pin - floor, 0, None)
    c = np.cumsum(Ps) / max(Ps.sum(), 1e-30)
    last = len(f) - 1
    occ99 = (float(f[min(last, np.searchsorted(c, 0.995))] - f[min(last, np.searchsorted(c, 0.005))])
             if Ps.sum() > 0 else 0.0)
    pk = int(np.argmax(Pin))
    above = np.flatnonzero(Pin >= P[pk] / 10)
    out["spectrum"] = {
        "snr_db": round(10 * np.log10(Ps[inb].sum() / (floor * inb.sum()) + 1e-12), 1),
        "peak_mhz": round((b.f_lo_hz + b.f_hi_hz) / 2e6 + f[pk] / 1e6, 4),
        "peak_over_floor_db": round(float(10 * np.log10(P[pk] / floor)), 1),
        "occupied_99_khz": round(occ99 / 1e3, 1),
        "bw_minus10db_khz": round(float(f[above[-1]] - f[above[0]]) / 1e3, 1),
        "flatness": round(float(np.exp(np.mean(np.log(P[inb] + 1e-30))) / np.mean(P[inb])), 3),
    }
    pks, _ = ss.find_peaks(10 * np.log10(Pin + 1e-30), prominence=10, distance=max(1, nper // 200))
    pks = sorted(pks, key=lambda i: -P[i])[:6]
    out["spectrum"]["peaks_mhz"] = [round((b.f_lo_hz + b.f_hi_hz) / 2e6 + f[i] / 1e6, 4) for i in pks]
    # time: envelope over the whole block in the box band (10 us steps), bursts inside the box
    step = max(1, int(10e-6 * fso))
    e = np.abs(z_all[: len(z_all) // step * step]) ** 2
    edb = 10 * np.log10(e.reshape(-1, step).mean(1) + 1e-20)
    dt = step / fso
    fl, pkd = float(np.percentile(edb, 20)), float(np.percentile(edb[int(a0 / step):max(int(a0 / step) + 1, int(a1 / step))], 99))
    bl, thr = bursts_of(edb, dt, fl, pkd)
    inbox = [(t, w) for t, w in bl if t + w > b.t0_s and t < b.t1_s]
    allb = bl
    out["time"] = {"bursts_in_box": [(round(t * 1e3, 3), round(w * 1e3, 3)) for t, w in inbox[:20]],
                   "n_bursts_block": len(allb),
                   "duty_block": round(sum(w for _, w in allb) / (len(edb) * dt), 3)}
    if len(allb) >= 3:
        st = np.diff([t for t, _ in allb])
        out["time"]["start_spacing_ms"] = {"median": round(float(np.median(st)) * 1e3, 3),
                                           "min": round(float(st.min()) * 1e3, 3), "max": round(float(st.max()) * 1e3, 3)}
        out["time"]["burst_len_ms"] = {"median": round(float(np.median([w for _, w in allb])) * 1e3, 3)}
    # envelope / frequency inside the bursts of the box (or the whole box)
    sel = np.zeros(len(z), bool)
    for t, w in inbox:
        i0, i1 = int((t - b.t0_s) * fso), int((t + w - b.t0_s) * fso)
        sel[max(0, i0):max(0, i1)] = True
    zz = z[sel] if sel.sum() > 64 else z
    env = np.abs(zz)
    out["envelope"] = {"papr_db": round(float(10 * np.log10(env.max() ** 2 / np.mean(env ** 2))), 1),
                       "kurtosis": round(float(np.mean(env ** 4) / np.mean(env ** 2) ** 2), 2)}
    ph = np.angle(zz[1:] * np.conj(zz[:-1]))
    inst = ph * fso / (2 * np.pi)
    h, edges = np.histogram(inst, bins=64, range=(-fso / 2.5, fso / 2.5))
    hp, _ = ss.find_peaks(np.concatenate([[0], h, [0]]), prominence=max(3, h.max() * 0.15))
    levels = [round(float((edges[i - 1] + edges[i]) / 2) / 1e3, 1) for i in hp]
    tt = np.arange(len(inst)) / fso
    slope = np.polyfit(tt, ss.medfilt(inst, 31), 1)[0] if len(inst) > 100 else 0.0
    out["frequency"] = {"inst_freq_levels_khz": levels, "inst_freq_std_khz": round(float(np.std(inst)) / 1e3, 1),
                        "chirp_rate_mhz_per_ms": round(float(slope) / 1e9, 3)}
    out["cyclic"] = {"envelope_lines_hz": lines(np.abs(zz) ** 2, fso, 1e3, fso / 2.2),
                     "phase_diff_lines_hz": lines(np.abs(ph), fso, 1e3, fso / 2.2)}
    if len(zz) > 4096:
        lags = np.arange(8, min(len(zz) // 4, int(400e-6 * fso)))
        r = np.array([abs(np.vdot(zz[:-L], zz[L:])) / (len(zz) - L) for L in lags]) / np.mean(np.abs(zz) ** 2)
        k = np.argsort(r)[-3:][::-1]
        out["cyclic"]["autocorr_lags_us"] = [(round(float(lags[j] / fso * 1e6), 2), round(float(r[j]), 2))
                                            for j in k if r[j] > 0.15]
    return out


def overlaps(report: dict, b: R.Box) -> list[dict]:
    out = []
    for s in report.get("signals", []):
        ft = max(0.0, min(b.f_hi_hz, s["f_high_hz"]) - max(b.f_lo_hz, s["f_low_hz"]))
        tt = max(0.0, min(b.t1_s, s["t_end_s"]) - max(b.t0_s, s["t_start_s"]))
        if ft > 0 and tt > 0:
            inter = ft * tt
            union = (b.f_hi_hz - b.f_lo_hz) * (b.t1_s - b.t0_s) + (s["f_high_hz"] - s["f_low_hz"]) * \
                (s["t_end_s"] - s["t_start_s"]) - inter
            out.append({"id": s["id"], "label": s["label"], "status": s["decoded"]["status"],
                        "f_mhz": round(s["f_center_hz"] / 1e6, 3), "bw_khz": round(s["bandwidth_hz"] / 1e3, 1),
                        "iou": round(inter / union, 2)})
    return sorted(out, key=lambda o: -o["iou"])


# ----------------------------------------------------------------------------- commands
def cmd_list(a):
    q = R.queue(root(), None if a.all else "open")
    if not q:
        print(f"no {'boxes' if a.all else 'open boxes'} in {root()}")
    for m, b in q:
        print(f"{m.relative_to(root())}  {b.summary()}")


def cmd_show(a):
    meta = find_capture(a.capture)
    b = get_box(meta, a.box)
    x, fs, fc = load(meta)
    m = measure(x, fs, fc, b)
    rep_p = meta.with_name(meta.name[: -len(".sigmf-meta")] + "_report.json")
    if rep_p.exists():
        m["library_then"] = overlaps(json.loads(rep_p.read_text()), b)
    if a.rerun:                                       # the current library code, as the GUI worker runs it
        from spectrum_intel.analyze import analyze
        from spectrum_intel.decode import registry
        from spectrum_intel.report.writer import build
        plugins = registry.plugins(a.receivers.split(",") if a.receivers else None)
        m["library_now"] = overlaps(build(analyze(str(meta), None, plugins)), b)
    print(json.dumps(m, indent=1, default=str))


def cmd_crop(a):
    meta = find_capture(a.capture)
    b = get_box(meta, a.box)
    x, fs, fc = load(meta)
    pad = a.pad_ms * 1e-3
    s0, s1 = max(0, int((b.t0_s - pad) * fs)), min(len(x), int((b.t1_s + pad) * fs))
    s1 = max(s1, min(len(x), s0 + 65536))                # the library's minimum block
    y = x[s0:s1]
    scale = 32000 / max(1e-9, float(np.max(np.abs(np.concatenate([y.real, y.imag])))))
    raw = np.empty(2 * len(y), "<i2")
    raw[0::2], raw[1::2] = np.round(y.real * scale), np.round(y.imag * scale)
    out = Path(a.out) / a.name
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{a.name}.sigmf-data").write_bytes(raw.tobytes())
    src = json.loads(meta.read_text())
    g = {k: v for k, v in src["global"].items() if not k.startswith("core:sha")}
    g.update({"core:datatype": "ci16_le", "core:description": (
        f"{a.name}: review box {b.id} of {meta.name} ({b.f_lo_hz / 1e6:.3f}-{b.f_hi_hz / 1e6:.3f} MHz, "
        f"{b.t0_s * 1e3:.2f}-{b.t1_s * 1e3:.2f} ms; samples {s0}-{s1}). {b.note}").strip()})
    cap = dict(src["captures"][0])
    cap["core:sample_start"] = 0
    meta_out = {"global": g, "captures": [cap], "annotations": [
        {"core:sample_start": max(0, int(b.t0_s * fs) - s0), "core:sample_count": int((b.t1_s - b.t0_s) * fs),
         "core:freq_lower_edge": b.f_lo_hz, "core:freq_upper_edge": b.f_hi_hz, "core:label": b.kind,
         "core:comment": b.note}]}
    (out / f"{a.name}.sigmf-meta").write_text(json.dumps(meta_out, indent=1))
    print(f"wrote {out}/{a.name}.sigmf-{{meta,data}}: {len(y)} samples ({len(y) / fs * 1e3:.2f} ms), ci16")


def cmd_resolve(a):
    meta = find_capture(a.capture)
    boxes = R.load_boxes(meta)
    for b in boxes:
        if b.id == a.box:
            b.status = a.status
            b.result = {"label": a.label, "evidence": a.evidence, "testdata": a.testdata, "receiver": a.receiver,
                        "by": "spectrum_intelligence bench/review",
                        "date_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
            R.write_boxes(meta, boxes)
            print(f"{meta.name} {b.summary()}")
            return
    sys.exit(f"no box {a.box} in {meta.name}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("list")
    p.add_argument("--all", action="store_true")
    p.set_defaults(fn=cmd_list)
    p = sp.add_parser("show")
    p.add_argument("capture")
    p.add_argument("box")
    p.add_argument("--rerun", action="store_true")
    p.add_argument("--receivers", default=None, help="with --rerun: only these receivers (comma list)")
    p.set_defaults(fn=cmd_show)
    p = sp.add_parser("crop")
    p.add_argument("capture")
    p.add_argument("box")
    p.add_argument("--name", required=True)
    p.add_argument("--out", default=str(REPO / "testdata" / "live"))
    p.add_argument("--pad-ms", type=float, default=1.0)
    p.set_defaults(fn=cmd_crop)
    p = sp.add_parser("resolve")
    p.add_argument("capture")
    p.add_argument("box")
    p.add_argument("--status", required=True, choices=["identified", "decoded", "unknown", "open"])
    p.add_argument("--label", required=True)
    p.add_argument("--evidence", required=True)
    p.add_argument("--testdata", default=None)
    p.add_argument("--receiver", default=None)
    p.set_defaults(fn=cmd_resolve)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
