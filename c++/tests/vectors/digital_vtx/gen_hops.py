"""Reference for tests/unit/test_rx_digital_vtx_hops.cpp: digital_vtx blind_links + blind_hops and the hop-scan
statistics exclusion (core ofdm15k_scan stats_exclude) on the synthetic O4+-like capture of
python/tests/receivers/test_hops_o4plus.py (a strong 15 kHz link beside weaker 15 kHz 4.4 MHz hops), stored as
hops.cf32; the reference runs on the cf32 samples.

Run: nice -n 19 .venv/bin/python c++/tests/vectors/digital_vtx/gen_hops.py"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "python" / "tests" / "receivers"))
import test_hops_o4plus as T                                          # noqa: E402
from spectrum_intel.core import common as C, ofdm15k as O15            # noqa: E402
from spectrum_intel.receivers.digital_vtx import blind as BL, detector as D   # noqa: E402

x = T.synth()
x.tofile(HERE / "hops.cf32")
X = np.fft.fft(x.astype(np.complex128))
sl = lambda f, h, r: D._slice(X, T.FS, f, h, r)
usable = T.FS / 2
noise = float(C.noise_floor_psd(x)["floor_power_per_sample"])
links = BL.blind_links(sl, T.FS, T.FC, usable, noise)
hl = BL.blind_hops(sl, T.FS, T.FC, usable, links)
out = dict(fs=T.FS, fc=T.FC, usable=usable, noise=noise,
           links=[dict(tu=lk["tu"], lo=lk["lo"], hi=lk["hi"], runs=[[float(a), float(b), int(n)] for a, b, n in lk["runs"]])
                  for lk in links],
           hops=[dict(tu=f["tu"], ts=f["ts"], cpf=f["cpf"], n_channels=int(f["n_channels"]), frame_s=f["frame_s"],
                      paired=[float(p) for p in f["paired"]], dur_s=f["dur_s"], bw=f["bw"],
                      hops=[dict(t0=h["t0"], t1=h["t1"], lo=h["lo"], hi=h["hi"], z=h["z"], contrast=h["contrast"],
                                 tracked=bool(h["tracked"]), channel=h["channel"]) for h in f["hops"]])
                 for f in hl])
# the 15 kHz hop scan with and without the statistics exclusion
ch = BL._Ch(sl)
tu, cpf = BL.HOP_FAMILIES[0]
W = BL.hop_width(tu)
ofs, N = BL.rate_for(tu, W, tu * cpf)
cp = max(1, int(round(N * cpf)))
prof = [("hop", ofs, N, cp, W, W / 2)]
scan = {}
for name, ex in (("none", []), ("links", [(lk["lo"], lk["hi"]) for lk in links]), ("all", [(-T.FS, T.FS)])):
    hits, st = O15.ofdm15k_scan(ch, T.FC, prof, win_s=BL.HOP_WIN_S, k_sigma=BL.HOP_K, usable_half=usable, stats_exclude=ex)
    scan[name] = dict(exclude=[list(e) for e in ex], median=st["hop"]["median"], sigma=st["hop"]["sigma"],
                      hits=[[h["f_off"], h["t0_s"], h["score"]] for h in hits])
out["scan"] = dict(ofs=ofs, N=N, cp=cp, W=W, **scan)
(HERE / "hops_ref.json").write_text(json.dumps(out, indent=1))
print("links", [(round(lk["lo"] / 1e6, 2), round(lk["hi"] / 1e6, 2)) for lk in links])
print("hops", [[(round(h["t0"] * 1e3, 3), round(h["lo"] / 1e6, 2), round(h["hi"] / 1e6, 2), round(h["z"], 1)) for h in f["hops"]]
               for f in hl])
print("scan hits", {k: len(v["hits"]) for k, v in scan.items()})
