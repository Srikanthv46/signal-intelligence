"""Reference vectors for c++/tests/unit/test_rx_lte_sib1.cpp, written by the Python receiver
(spectrum_intel.receivers.lte pbch.py / sib1.py / network.py).

    .venv/bin/python c++/tests/vectors/lte/gen_sib1.py   -> sib1.json, sib1_<case>.ci16 next to this script

End-to-end cases: synthetic LTE downlinks from python/tests/receivers/test_lte_sib1.py synth() (MIB + SIB1 with
DCI 1A / 1C, 1 / 2 / 4 ports, FDD / TDD, raw-IQ and Channelizer-slice paths) at the lowest rate that holds the
cell, quantised to ci16 (the Python references are computed on the dequantised block). Stage checks: CRC,
tail-biting Viterbi, rate recovery, turbo (max-log-MAP, decoder, rate matching), resource allocation, DCI
parsing, REG maps, UPER SIB1 parser, network checks.
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parents[3] / "python" / "tests" / "receivers"))

from spectrum_intel.core.dsp import IQContext  # noqa: E402
from spectrum_intel.receivers.lte import cellsearch as CS, network as NET, pbch as M, sib1 as S  # noqa: E402
from test_lte_sib1 import SIB1, synth  # noqa: E402

CASES = [
    ("fdd5_1p_raw", True, dict(n_rb=25, P=1, pci=351, duplex="FDD", snr_db=6, dci_vrb=(10, 6), mcs=4, fs=7.68e6,
                               f_off=1.0e6, n_frames=3)),
    ("fdd10_2p_slice", False, dict(n_rb=50, P=2, pci=101, duplex="FDD", snr_db=8, fs=15.36e6, f_off=1.0e6,
                                   n_frames=2)),
    ("tdd10_4p_1c_raw", True, dict(n_rb=50, P=4, pci=152, duplex="TDD", snr_db=8, cfo_hz=-800, dci_fmt="1C", mcs=7,
                                   dci_vrb=(0, 8), fs=15.36e6, f_off=1.0e6, n_frames=2)),
]


def jl(a):
    return np.asarray(a).tolist()


def cell_json(c):
    s = c["sss"]
    return {"raster_hz": c["raster_hz"], "carrier_hz": c["carrier_hz"], "pss_z": c["pss_z"],
            "pss_isolation": c["pss_isolation"], "nid2": c["nid2"], "inst": [[int(k), int(p)] for k, p in c["inst"]],
            "sss_ok": c["sss_ok"], "phase": int(c["phase"]), "err_hz": c["err_hz"],
            "sss": {k: s[k] for k in ("duplex", "cp", "nid1", "parity", "n", "z", "z2")}}


def grid_json(g):
    vs = [(fi, sf) for fi, sf in g.subframes((0, 5))]
    e = {f"{fi},{sf}": float(np.sum(np.abs(g.Y[fi, sf].astype(complex)) ** 2)) for fi, sf in vs}
    fi, sf = vs[0]
    return {"t_frame0": g.tim.t_frame0, "clock": g.tim.clock, "cfo_hz": g.tim.cfo_hz, "f0": int(g.f0),
            "nF": int(g.Y.shape[0]), "valid": [[int(a), int(b)] for a, b in vs], "energy": e,
            "Y_first": [[float(v.real), float(v.imag)] for v in g.Y[fi, sf, 0, :24]]}


def mib_json(m):
    m = dict(m)
    m.pop("decode_ms", None)
    m["frames_ok"] = [[int(f), (-1 if s is None else int(s))] for f, s in m["frames_ok"]]
    return m


TIMING = {"soft", "timings_ms", "decode_ms", "chest_ms", "pcfich_ms", "pdcch_ms", "pdsch_ms", "parse_ms", "total_ms"}


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items() if k not in TIMING}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


out = {"cases": []}
for name, raw, kw in CASES:
    x, fs, fc, tr = synth(**kw)
    sc = 16000.0 / float(np.max(np.abs(np.r_[x.real, x.imag])))
    q = np.empty(2 * len(x), np.int16)
    q[0::2] = np.round(x.real * sc)
    q[1::2] = np.round(x.imag * sc)
    q.tofile(HERE / f"sib1_{name}.ci16")
    xq = (q[0::2].astype(np.float32) + 1j * q[1::2].astype(np.float32)).astype(np.complex64)   # raw ADC counts
    ctx = IQContext(xq, fs, fc)
    car = tr["carrier"]
    ppm_rx = kw.get("cfo_hz", 700.0) / car * 1e6
    sig = SimpleNamespace(f0=car - 0.6e6, f1=car + 0.6e6, fc=car)
    cells = CS.search_cells(ctx, sig, ppm_rx, ppm_known=True, require_sss=True)
    cell = next(c for c in cells if 3 * c["sss"]["nid1"] + c["nid2"] == tr["pci"])
    g6, _ = M.front_end(ctx.ch, cell)
    mib = M.decode_mib(g6)
    assert mib is not None, name
    iq = (xq, fs, fc) if raw else None
    if raw:
        gs, _ = M.front_end_raw(xq, fs, fc, cell, mib["dl_bandwidth_n_rb"], g6.tim)
    else:
        gs, _ = M.front_end(ctx.ch, cell, n_rb=mib["dl_bandwidth_n_rb"])
    r = S.decode_sib1(ctx.ch, cell, mib, g6, iq=iq)
    assert r["sib1"] is not None and all(r["sib1"][k] == v for k, v in SIB1.items()), name
    # per-occasion stage references on the SIB1 grid
    stages = []
    for fi, sf in gs.subframes((5,)):
        Hs = [gs.channel(fi, sf, p) for p in range(mib["n_ports"])]
        cfi, scores, margin = S._cfi(gs, fi, sf, Hs, mib["n_ports"])
        ph = S.phich_regs(gs.n_rb, gs.tim.pci, mib["phich_resource"], mib["phich_duration"], gs.cp, mib["n_ports"], 1)
        llr, n_cce = S._pdcch_llr(gs, fi, sf, Hs, mib["n_ports"], cfi + (1 if gs.n_rb <= 10 else 0), ph)
        stages.append({"fi": fi, "H0_first": [[float(v.real), float(v.imag)] for v in Hs[0][0, :12]],
                       "crs_snr_db": gs.crs_snr_db(fi, sf), "cfi": cfi, "scores": [scores[k] for k in (1, 2, 3)],
                       "margin": margin, "n_cce": n_cce, "pdcch_llr_head": llr[:64].tolist(),
                       "pdcch_llr_abs_sum": float(np.sum(np.abs(llr)))})
    out["cases"].append({
        "name": name, "raw": raw, "fs": fs, "fc": fc, "scale": sc, "n": len(x), "ppm_rx": ppm_rx,
        "sig": [sig.f0, sig.f1], "truth": clean(tr), "cell": cell_json(cell), "grid6": grid_json(g6),
        "grid_sib": grid_json(gs), "mib": clean(mib_json(mib)), "sib1_result": clean(r), "stages": stages})
    print(name, "MIB", mib["n_ports"], mib["sfn"], "SIB1 occasions",
          [(o["sfn"], o.get("cfi"), o.get("tbs"), o.get("crc24a_ok"), o.get("estimator")) for o in r["occasions"]])

# ---------------------------------------------------------------- stage checks on fixed inputs
rng = np.random.default_rng(5)
st = {}
st["crc"] = []
for name in ("24A", "24B", "16", "8"):
    for n in (1, 24, 40, 333):
        a = rng.integers(0, 2, n).astype(np.int8)
        st["crc"].append({"name": name, "bits": jl(a), "crc": jl(M.crc_bits(a, name))})
st["viterbi"] = []
for K, E, sd in ((40, 120, 0.8), (43, 288, 1.0), (57, 576, 1.3), (40, 480, 2.0)):
    a = rng.integers(0, 2, K).astype(np.int8)
    e = M.cc_rate_match(M.cc_encode(a), E)
    llr = (1 - 2 * e.astype(float)) + rng.normal(0, sd, E)
    d3 = M.cc_rate_recover(llr, K)
    st["viterbi"].append({"K": K, "llr": jl(llr), "d3": jl(d3.ravel()), "dec": jl(M.viterbi_tb(d3)), "a": jl(a),
                          "enc": jl(M.cc_encode(a).ravel()), "perm": jl(M.subblock_perm(K))})
st["bch"] = []
for P in (1, 2, 4):
    mib24 = rng.integers(0, 2, 24).astype(np.int8)
    e = M.pbch_encode(mib24, P, 77)[0]
    llr = (1 - 2 * (e ^ M.gold(77, 1920)[:480]).astype(float))       # descrambled frame-0 segment
    llr = llr + rng.normal(0, 0.6, len(llr))
    d3 = M.cc_rate_recover(llr, 40)
    res = M._try_bch_soft(d3, P)
    st["bch"].append({"P": P, "d3": jl(d3.ravel()), "res": clean(res)})
st["maxlog"] = []
st["turbo"] = []
for tbs, rv, sd in ((144, 0, 0.9), (208, 2, 1.0), (1000, 1, 0.95), (56, 3, 1.4)):
    K, F = S.code_block_params(tbs)
    a = rng.integers(0, 2, tbs).astype(np.int8)
    c = np.r_[np.zeros(F, np.int8), a, M.crc_bits(a, "24A")]
    d = S.turbo_encode(c)
    E = int(1.7 * 3 * K)
    idx = S.turbo_rm_index(K, E, rv, F)
    e = d.reshape(-1)[idx]
    llr = 2 * ((1 - 2 * e.astype(float)) + rng.normal(0, sd, E)) / sd ** 2
    acc = np.zeros(3 * (K + 4))
    np.add.at(acc, idx, llr)
    crc_ok = (lambda F_, t_: (lambda x: np.array_equal(M.crc_bits(x[F_:F_ + t_], "24A"), x[F_ + t_:F_ + t_ + 24])))(F, tbs)
    bits, it, ok = S.turbo_decode(acc.reshape(3, -1), K, F, crc_check=crc_ok)
    bits_nc, it_nc, ok_nc = S.turbo_decode(acc.reshape(3, -1), K, F, n_iter=2)
    st["turbo"].append({"tbs": tbs, "K": K, "F": F, "rv": rv, "E": E, "idx": jl(idx), "d": jl(acc), "bits": jl(bits),
                        "it": it, "ok": bool(ok), "bits_nc": jl(bits_nc), "a": jl(a), "qpp": jl(S.qpp(K))})
    la = rng.normal(0, 1, K)
    ls, lp = rng.normal(0, 2, K), rng.normal(0, 2, K)
    ts, tp = rng.normal(0, 2, 3), rng.normal(0, 2, 3)
    st["maxlog"].append({"ls": jl(ls), "lp": jl(lp), "la": jl(la), "ts": jl(ts), "tp": jl(tp),
                         "out": jl(S._maxlog_map(ls, lp, la, ts, tp))})
st["ra"] = []
for n in (6, 15, 25, 50, 75, 100):
    for gap2 in ((False, True) if n >= 50 else (False,)):
        nv = S.vrb_count(n, 1, gap2)
        p0, p1 = S.vrb_to_prb(np.arange(nv), n, 1, gap2)
        st["ra"].append({"n_rb": n, "gap2": gap2, "nvrb": nv, "p0": jl(p0), "p1": jl(p1),
                         "dci_sizes": {d: list(S.dci_sizes(n, d)) for d in ("FDD", "TDD")}})
st["dci"] = []
for n in (6, 25, 50, 100):
    for duplex in ("FDD", "TDD"):
        s1a, s1c = S.dci_sizes(n, duplex)
        for _ in range(6):
            a = rng.integers(0, 2, s1a).astype(np.int8)
            a[0] = 1
            st["dci"].append({"n_rb": n, "duplex": duplex, "fmt": "1A", "bits": jl(a),
                              "f": clean(S.parse_1a(a, n, duplex))})
            b = rng.integers(0, 2, s1c).astype(np.int8)
            st["dci"].append({"n_rb": n, "duplex": duplex, "fmt": "1C", "bits": jl(b), "f": clean(S.parse_1c(b, n))})
st["regs"] = []
for n, pci, ng, dur, P, cfi in ((6, 5, "1", "normal", 1, 2), (25, 351, "1/6", "normal", 2, 1),
                                (50, 101, "1", "normal", 2, 2), (100, 152, "2", "extended", 4, 3),
                                (75, 7, "1/2", "normal", 4, 3), (48, 13, "1/6", "normal", 2, 2)):
    ph = S.phich_regs(n, pci, ng, dur, "normal", P, 1)
    nsym = cfi + (1 if n <= 10 else 0)
    st["regs"].append({"n_rb": n, "pci": pci, "ng": ng, "duration": dur, "P": P, "n_sym": nsym,
                       "pcfich": S.pcfich_regs(n, pci), "phich": [list(x) for x in ph],
                       "pdcch": [list(x) for x in S.pdcch_regs(n, pci, nsym, P, "normal", ph)]})
st["rm"] = []
for K, E, rv, F in ((40, 200, 0, 0), (232, 1000, 1, 8), (1056, 2400, 2, 32), (2240, 3000, 3, 0)):
    st["rm"].append({"K": K, "E": E, "rv": rv, "F": F, "idx": jl(S.turbo_rm_index(K, E, rv, F))})
st["sib1_rv"] = [S.sib1_rv(s) for s in range(0, 40)]
st["parse_sib1"] = []
for hx in ("4850170a9006f034c2318184190208204502c6881524a8080300",
           "5850170e500a3038b31b81a7190208204502c4ee302a495010060000", "48501", "c0"):
    bits = M.int_to_bits(int(hx, 16), 4 * len(hx))
    try:
        p = S.parse_sib1(bits)
        st["parse_sib1"].append({"hex": hx, "bits": jl(bits), "out": p})
    except Exception as e:  # noqa: BLE001
        st["parse_sib1"].append({"hex": hx, "bits": jl(bits), "error": str(e)})
st["encode_parse"] = {"bits": S.encode_sib1(SIB1), "out": S.parse_sib1(S.encode_sib1(SIB1))}
st["network"] = []
sibs = [{"plmn_identity_list": [{"mcc": "405", "mnc": "854", "cellReservedForOperatorUse": False}],
         "tracking_area_code": 111, "freq_band_indicator": 40, "cell_barred": "notBarred"},
        {"plmn_identity_list": [{"mcc": "404", "mnc": "10", "cellReservedForOperatorUse": True},
                                {"mcc": "310", "mnc": "260", "cellReservedForOperatorUse": False},
                                {"mcc": "404", "mnc": "99", "cellReservedForOperatorUse": False}],
         "tracking_area_code": 0xFFFE, "freq_band_indicator": 3, "cell_barred": "barred"},
        {"plmn_identity_list": [{"mcc": None, "mnc": "01", "cellReservedForOperatorUse": False}],
         "tracking_area_code": 0, "freq_band_indicator": 5},
        {"message": "messageClassExtension"}]
for sb in sibs:
    for band in ("B40", "B3", "n78", None):
        p0 = (sb.get("plmn_identity_list") or [{}])[0]
        st["network"].append({"sib1": sb, "band": band, "checks": NET.checks(sb, band),
                              "operator": NET.operator(p0.get("mcc"), p0.get("mnc"))})
out["stages"] = st
(HERE / "sib1.json").write_text(json.dumps(out))
print("wrote sib1.json")
