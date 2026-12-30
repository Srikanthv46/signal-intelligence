"""Crop a capture window holding whole ExpressLRS packets into testdata/live/<NAME> (SigMF ci16, meta copied, the crop
offset in custom:comment). python crop.py NAME capture_dir t0_ms t1_ms"""
import glob, json, os, sys, hashlib
import numpy as np
name, cdir, t0, t1 = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
data = glob.glob(os.path.join(cdir, "*.sigmf-data"))[0]
meta = json.load(open(data.replace(".sigmf-data", ".sigmf-meta")))
fs = meta["global"]["core:sample_rate"]
raw = np.fromfile(data, np.int16)
a, b = int(t0 * 1e-3 * fs), int(t1 * 1e-3 * fs)
b = max(b, a + 65536)
cut = raw[2 * a:2 * b]
out = os.path.join(os.path.dirname(__file__), "..", "..", "testdata", "live", name)
os.makedirs(out, exist_ok=True)
cut.tofile(os.path.join(out, name + ".sigmf-data"))
g = meta["global"]
g["core:sha512"] = hashlib.sha512(cut.tobytes()).hexdigest()
src = os.path.basename(data).replace(".sigmf-data", "")
g["signalvault:source_file"] = f"{src} ({os.path.basename(os.path.dirname(cdir))}, Pluto, ci16 as captured)"
g["custom:comment"] = f"crop of samples {a}..{b} ({t0:.3f}-{b / fs * 1e3:.3f} ms) of {src}; bench/elrs_20261223"
json.dump(meta, open(os.path.join(out, name + ".sigmf-meta"), "w"), indent=4)
print(name, b - a, "samples", (b - a) / fs * 1e3, "ms")
