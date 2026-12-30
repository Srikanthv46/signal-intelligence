"""Low-SNR sweep on the ten real captures (bench 2026-12-23): white noise added to each capture, the library's rc_link
detector run, every ground-truth packet scored at its own in-band SNR.

    python awgn.py --out awgn_new.jsonl [--levels 6,3,0,-3,-6,-9] [--seed 1] [--base] ten.txt
    python awgn.py --table awgn_new.jsonl [awgn_base.jsonl]
    python awgn.py --noise --out noise.jsonl [--n 10]        # noise-only blocks: false ExpressLRS packets

In-band SNR of a GT packet = its signal power (clean capture, channel slice of 1.625 MSps around its ELRS channel,
preamble span, minus the slice's noise) over the noise power in its occupied band (LoRa 812.5 kHz, FSK 600 kHz) after
the added noise. Levels set the noise so that the capture's median verified packet sits at that SNR; the packets
spread around it. LoRa captures run the LoRa path only (ctx lora_only: the whole band), FSK captures the full path.
A packet is detected / decoded (same payload) / role-right as in compare.py.
"""
import argparse
import json
import os
import sys
import time
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gt as GT  # noqa: E402

FS = 61.44e6
SYM = {5: 32 / 812.5e3, 6: 64 / 812.5e3, 7: 128 / 812.5e3, 8: 256 / 812.5e3}


def packet_power(x, fc, pk):
    """(signal power S, noise power per slice N0) of each GT packet in the channel slices (1.625 MSps)."""
    chans = sorted({c for p in pk for c in p["channels"]})
    ys = GT.channelise(x, fc, chans)
    out = []
    for p in pk:
        best = None
        for c in p["channels"]:
            y = ys.get(c)
            if y is None:
                continue
            fo = GT.FOUT
            if p["mode"] == "FSK":
                a, b = p["t_us"], p["t_us"] + 400
            else:
                a, b = p["t_us"] - 8 * SYM[p["mode"]] * 1e6, p["t_us"]
            ia, ib = max(0, int(a * 1e-6 * fo)), min(len(y), int(b * 1e-6 * fo))
            if ib - ia < 16:
                continue
            pw = np.abs(y) ** 2
            n0 = float(np.median(pw)) / np.log(2)
            s = float(pw[ia:ib].mean()) - n0
            if best is None or s > best[0]:
                best = (s, n0)
        out.append(best)
    return out


def run_lib(x, fs, fc, lora_only):
    from spectrum_intel.receivers.rc_link import detector as D
    ctx = {"lora_only": (-fs / 2, fs / 2)} if lora_only else {}
    t = time.time()
    em = D.detect(x, fs, fc, ctx)
    dt = time.time() - t
    out = []
    for e in em:
        if not ("elrs" in e.label or "lora" in e.label):
            continue
        d = e.decoded or {}
        out.append(dict(t0=e.start_us, t1=e.end_us, f=e.center_mhz, label=e.label, payload=d.get("payload_hex"),
                        crc_ok=d.get("crc_ok"), role=d.get("role")))
    return out, dt


def score(pk, em):
    res = []
    for p in pk:
        fsk = p["mode"] == "FSK"
        hits = [e for e in em if any(abs(e["f"] - (GT.CH0 + c * GT.CHSP) / 1e6) < 0.6 for c in p["channels"])
                and ((abs(e["t0"] - p["t_us"]) < 100) if fsk else (e["t0"] - 50 <= p["t_us"] <= e["t1"] + 50))]
        dec = [e for e in hits if e["payload"] == p["payload"]]
        ro = next((e["role"] for e in dec if e["role"]), None)
        res.append(dict(det=bool(hits), dec=bool(dec), role=(ro == p.get("role")) if p.get("role") in
                        ("control", "telemetry") else None))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    ap.add_argument("--levels", default="6,3,0,-3,-6,-9")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--table", nargs="*")
    ap.add_argument("--noise", action="store_true")
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("paths", nargs="?")
    a = ap.parse_args()
    if a.table:
        return table(a.table)
    if a.noise:
        rng = np.random.default_rng(a.seed)
        with open(a.out, "a") as fo:
            for i in range(a.n):
                x = ((rng.standard_normal(2_000_000) + 1j * rng.standard_normal(2_000_000)) * 0.01).astype(np.complex64)
                em, dt = run_lib(x, FS, 2440e6, False)
                fo.write(json.dumps(dict(block=i, s=round(dt, 2), elrs=[e for e in em]), default=str) + "\n")
                fo.flush()
                print(i, len(em), [e["label"] for e in em], round(dt, 1), flush=True)
        return
    gtp = [json.loads(l) for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "gt_packets.jsonl"))]
    levels = [float(v) for v in a.levels.split(",")]
    rng = np.random.default_rng(a.seed)
    with open(a.out, "a") as fo:
        for path in open(a.paths).read().split():
            x, _, fc = GT.load(path)
            cap = os.path.basename(os.path.dirname(path))
            pk = [p for p in gtp if p["capture"] == cap and p["verified"]]
            if not pk:
                continue
            sn = packet_power(x, fc, pk)
            keep = [(p, s) for p, s in zip(pk, sn) if s and s[0] > 0]
            pk = [p for p, _ in keep]
            S = np.array([s[0] for _, s in keep])
            N0 = np.median([s[1] for _, s in keep])
            fsk = pk[0]["mode"] == "FSK"
            bw_frac = (600e3 if fsk else 812.5e3) / GT.FOUT
            for lev in levels:
                # noise per slice so that the median packet's in-band SNR = lev: S / ((N0 + n_add) * bw_frac)
                n_add = max(np.median(S) / (10 ** (lev / 10) * bw_frac) - N0, 0.0)
                # slice noise n_add (1.625 MSps slice of a 61.44 MSps block) <-> per-sample variance
                sig2 = n_add * FS / GT.FOUT          # slice noise = per-sample variance x (1.625 / 61.44)
                w = (rng.standard_normal(len(x)) + 1j * rng.standard_normal(len(x))) * np.sqrt(sig2 / 2)
                xn = (x + w.astype(np.complex64)).astype(np.complex64)
                em, dt = run_lib(xn, FS, fc, not fsk)
                sc = score(pk, em)
                snr = 10 * np.log10(S / ((N0 + n_add) * bw_frac))
                rec = dict(capture=cap, mode=pk[0]["mode"], level=lev, s=round(dt, 2),
                           packets=[dict(snr=round(float(q), 2), **r) for q, r in zip(snr, sc)],
                           extra=sum(1 for e in em if not any(
                               abs(e["f"] - (GT.CH0 + c * GT.CHSP) / 1e6) < 0.6 and abs(e["t0"] - p["t_us"]) < 5000
                               for p in pk for c in p["channels"])))
                fo.write(json.dumps(rec) + "\n")
                fo.flush()
                print(cap, lev, f"{dt:.1f}s", sum(r["det"] for r in sc), sum(r["dec"] for r in sc), len(sc), flush=True)
            del x


def table(files):
    for fn in files:
        rows = [json.loads(l) for l in open(fn)]
        print("==", fn)
        by = defaultdict(lambda: defaultdict(lambda: [0, 0, 0, 0, 0]))
        for r in rows:
            m = "FSK" if r["mode"] == "FSK" else f"SF{r['mode']}"
            for p in r["packets"]:
                b = int(np.floor(p["snr"] / 3) * 3)
                c = by[m][b]
                c[0] += 1
                c[1] += p["det"]
                c[2] += p["dec"]
                if p["role"] is not None:
                    c[3] += 1
                    c[4] += p["role"]
        for m in sorted(by):
            print(" ", m, "  SNR bin: det/dec/role-right of n")
            for b in sorted(by[m]):
                n, d, k, rn, rr = by[m][b]
                print(f"    [{b:+3d},{b + 3:+3d}) dB  n {n:3d}  det {d / n:4.0%}  dec {k / n:4.0%}  role {rr}/{rn}")


if __name__ == "__main__":
    main()
