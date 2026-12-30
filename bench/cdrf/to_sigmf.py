"""CageDroneRF (CDRF, arXiv 2601.03302) .dat recording -> SigMF, without copying the IQ.

The .dat is interleaved float32 I/Q (cf32_le). The SigMF data file is a symlink to it, so the conversion costs no
disk space. Centre frequency and sample rate come from the filename when they can be read; the two templates in the
paper disagree, so --fc / --fs override them.

  python bench/cdrf/to_sigmf.py <file.dat> [--fc MHz] [--fs MSps] [--out DIR]
  python bench/cdrf/to_sigmf.py <file.dat> --crop START_S DUR_S --out testdata/live/<NAME>   # cf32 copy (full scale 1.0)
"""
from __future__ import annotations

import argparse
import json
import os
import re
from pathlib import Path

import numpy as np

# Paper III-C: {device}_{status}_{env}_{sdr_gain}_{splitter}_{duration}_{distance}_{altitude}_{center_freq}_
# {drone_c_freq}_{bw}_{snr}_{sampling_rate}_{record_dir}.dat
FIELDS_C = ["device", "status", "env", "sdr_gain", "splitter", "duration", "distance", "altitude", "center_freq",
            "drone_c_freq", "bw", "snr", "sampling_rate", "record_dir"]


def _num(s: str) -> float | None:
    m = re.search(r"-?\d+(?:\.\d+)?", s or "")
    return float(m.group()) if m else None


def parse_name(stem: str) -> dict:
    parts = stem.split("_")
    out: dict = {"stem": stem, "parts": parts}
    if len(parts) >= len(FIELDS_C):
        tail = parts[-(len(FIELDS_C) - 1):]           # the device name may itself hold "_"
        out.update(dict(zip(FIELDS_C[1:], tail)))
        out["device"] = "_".join(parts[: len(parts) - len(tail)])
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("dat")
    ap.add_argument("--fc", type=float, help="SDR centre, MHz")
    ap.add_argument("--fs", type=float, help="sample rate, MSps (CDRF: 20)")
    ap.add_argument("--out", help="output folder (default: next to the .dat)")
    ap.add_argument("--crop", nargs=2, type=float, metavar=("START_S", "DUR_S"), help="write a cf32 copy of a slice (the original floats)")
    a = ap.parse_args()

    dat = Path(a.dat).resolve()
    info = parse_name(dat.stem)
    fc_mhz = a.fc if a.fc is not None else _num(info.get("center_freq", ""))
    fs_msps = a.fs if a.fs is not None else (_num(info.get("sampling_rate", "")) or 20.0)
    if fc_mhz is None:
        raise SystemExit(f"centre frequency not in the name {info['parts']}; give --fc MHz")
    if fc_mhz > 1e5:                                   # given in Hz
        raise SystemExit(f"--fc is in MHz (got {fc_mhz:g})")
    if fs_msps > 1e3:                                  # given in Sps
        fs_msps /= 1e6
    fs = fs_msps * 1e6
    n = dat.stat().st_size // 8
    out = Path(a.out) if a.out else dat.parent / f"{dat.stem}_sigmf"
    out.mkdir(parents=True, exist_ok=True)
    name = dat.stem

    glob = {"core:sample_rate": fs, "core:version": "1.0.0",
            "core:description": "CageDroneRF (CDRF) recording, CC BY-NC-SA 4.0",
            "cdrf:filename": dat.name, "cdrf:fields": {k: v for k, v in info.items() if k not in ("stem", "parts")}}
    if a.crop:
        i0 = int(a.crop[0] * fs)
        m = min(int(a.crop[1] * fs), n - i0)
        x = np.memmap(dat, dtype=np.complex64, mode="r", offset=i0 * 8, shape=(m,))
        # the .dat holds UHD sc16 samples / 32767: keep the floats as they are (cf32, full scale 1.0). A ci16 copy
        # scaled to its own peak (before 2026-12-20) looked like raw 12-bit Pluto counts to the library, so every
        # crop above 2037 counts was flagged adc_clipping_in_capture
        np.asarray(x, np.complex64).tofile(out / f"{name}.sigmf-data")
        glob.update({"core:datatype": "cf32_le", "cdrf:crop_start_s": a.crop[0], "cdrf:full_scale": 1.0})
    else:
        link = out / f"{name}.sigmf-data"
        if link.is_symlink() or link.exists():
            link.unlink()
        os.symlink(dat, link)
        glob["core:datatype"] = "cf32_le"
    meta = {"global": glob, "captures": [{"core:sample_start": 0, "core:frequency": fc_mhz * 1e6}], "annotations": []}
    (out / f"{name}.sigmf-meta").write_text(json.dumps(meta, indent=1))
    print(f"{out / name}.sigmf-meta  fc {fc_mhz} MHz  fs {fs_msps} MSps  "
          f"{(m if a.crop else n) / fs:.3f} s  fields {glob['cdrf:fields'] or info['parts']}")


if __name__ == "__main__":
    main()
