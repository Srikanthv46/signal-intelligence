#!/usr/bin/env python3
"""Reference vectors for tests/unit/test_rx_wifi_lowsnr.cpp (Wi-Fi low-SNR work, 2026-12-23), written by the Python receiver.

    nice -n 19 .venv/bin/python -I c++/tests/vectors/wifi_lowsnr/gen_wifi_lowsnr.py

  blocks.json     ofdm_rx.smooth_h (flat / selective channels, noise levels), payload.smooth_cpe, ofdm_rx._fast_plan,
                  dsss.sync_metric on noise and on a SYNC m-sequence in noise
  ofdm_weak.cf32  802.11a/g 6 Mb/s PPDUs at 1 dB in-band (30.72 MSps at 2437 MHz, channel 6 only) with
  + .json         WifiDetector.run()'s packets (accepted with lsig+fcs at low SNR) and plugin_ofdm._records()
  dsss_weak.cf32  802.11b long-preamble beacons at -12 dB in-band (30.72 MSps at 2437 MHz) with dsss.scan()'s
  + .json         weak preambles (ctx.cache wifi_dsss_preambles) and weak_preambles() of the channel-6 slice
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path.insert(0, str(REPO / "python"))

from spectrum_intel.core.bands_india import WIFI_24  # noqa: E402
from spectrum_intel.core.dsp import IQContext  # noqa: E402
from spectrum_intel.receivers.wifi import dsss, dsss_tx as DT, ofdm_rx as W, ofdm_tx as T, payload as P  # noqa: E402
from spectrum_intel.receivers.wifi import plugin_ofdm as PO  # noqa: E402


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items() if not str(k).startswith("_")}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, complex):
        return [o.real, o.imag]
    return o


def cplx(a):
    return [[float(v.real), float(v.imag)] for v in np.asarray(a, complex)]


def blocks():
    rng = np.random.default_rng(1)
    sc = W.USED_SC
    sh = []
    for kind, s2 in (("flat", 1.0), ("flat", 0.05), ("selective", 2e-4), ("selective", 0.5), ("flat", 4.0)):
        H = np.full(64, np.inf, complex)
        if kind == "flat":
            h = (0.8 + 0.3j) * np.exp(-2j * np.pi * 0.01 * sc)
        else:
            h = np.exp(2j * np.pi * sc / 6.0) * (1 + 0.8 * np.cos(sc))
        H[W._bins(sc)] = h + np.sqrt(s2 / 4) * (rng.normal(size=len(sc)) + 1j * rng.normal(size=len(sc)))
        Hs, w = W.smooth_h(H, sc, s2)
        sh.append(dict(H=cplx(H[W._bins(sc)]), sigma2=s2, out=cplx(Hs[W._bins(sc)]), w=w))
    sc_part = sc[np.abs(sc) <= 18]                                   # erased edges
    H = np.full(64, np.inf, complex)
    H[W._bins(sc_part)] = 1 + 0.4 * (rng.normal(size=len(sc_part)) + 1j * rng.normal(size=len(sc_part)))
    Hs, w = W.smooth_h(H, sc_part, 0.6)
    sh.append(dict(H=cplx(H[W._bins(sc_part)]), sc=sc_part.tolist(), sigma2=0.6, out=cplx(Hs[W._bins(sc_part)]), w=w))
    cp = []
    for snr in (0.5, 1.0, 3.0, 10.0, 20.0, 100.0):
        c = 2.5 * np.exp(1j * 0.07 * np.arange(23)) + rng.normal(size=23) + 1j * rng.normal(size=23)
        cp.append(dict(c=cplx(c), snr_lin=snr, out=cplx(P.smooth_cpe(c, snr))))
    fp = []
    for n, fs in ((1 << 21, 61.44e6), (1 << 20, 61.44e6), (1998848, 61.44e6), (1 << 21, 20.48e6), (1 << 21, 20e6),
                  (1 << 21, 30.72e6), (1 << 21, 56e6), (1 << 21, 25e6), (1000000, 61.44e6), (1 << 18, 30.72e6),
                  (1 << 21, 80e6), (123457, 61.44e6)):
        p = W._fast_plan(n, fs)
        fp.append(dict(n=n, fs=fs, plan=list(p) if p else None))
    sm = []
    for i in range(6):
        s = rng.normal(size=296) + 1j * rng.normal(size=296)
        if i >= 3:                                                   # a SYNC (+-m-sequence, DBPSK) in noise
            x = np.cumprod(np.concatenate([[1.0], np.roll(dsss._MSEQ, -17 * i)[:120], np.ones(175)]))
            s[30:30 + 296 - 30] += (2.0 - 0.4 * i) * x[:266] * np.exp(1j * 0.3 * np.arange(266))
        m, w, k = dsss.sync_metric(s)
        sm.append(dict(s=cplx(s), metric=m, w=w, k=k))
    return dict(smooth_h=sh, smooth_cpe=cp, fast_plan=fp, sync_metric=sm)


def ofdm_weak():
    fs, fc, n = 30.72e6, 2437e6, 1 << 18
    rng = np.random.default_rng(7)
    pp, t = [], 100e-6
    for _ in range(9):
        mpdu = bytes([0x80, 0, 0, 0]) + bytes(18) + bytes([0x10, 0]) + bytes(rng.integers(0, 256, 100, dtype=np.uint8))
        s = T.ppdu(mpdu, fmt="NON_HT", rate_mbps=6)
        pp.append(dict(samples=s, f_hz=fc, t_s=t, snr_db=1.0, cfo_hz=float(rng.uniform(-40e3, 40e3))))
        t += len(s) / 20e6 + 300e-6
    x = T.scene(pp, n, fs=fs, fc=fc, seed=11).astype(np.complex64)
    ch = [c for c in W.channel_plan(fc, fs, 60e6) if c["name"] == "2g6"]
    det = W.WifiDetector(fs, fc, channels=ch)
    pk = det.run(x)
    recs = PO._records(pk, SimpleNamespace(fs=fs))
    pkts = [{"start_sample": p.start_sample, "lsig_rate_mbps": p.lsig_rate_mbps, "lsig_length": p.lsig_length,
             "snr_db": p.snr_db, "cfo_khz": p.cfo_khz, "stf_metric": p.stf_metric,
             "lsig_bit_agreement": p.extra["lsig_bit_agreement"], "evidence": p.extra["evidence"]} for p in pk]
    x.tofile(HERE / "ofdm_weak.cf32")
    json.dump(clean(dict(fs=fs, fc=fc, n_rejects=len(det.rejects), packets=pkts,
                         fcs_ok=[bool(r.get("fcs_ok")) for r in recs])), open(HERE / "ofdm_weak.json", "w"), indent=0)
    return [(p["start_sample"], p["evidence"]) for p in pkts], sum(bool(r.get("fcs_ok")) for r in recs)


def dsss_weak():
    fs, fc = 30.72e6, 2437e6
    pk, t = [], 0.3e-3
    for i in range(4):
        mp = DT.beacon(ssid=f"weak{i}", channel=6)
        pk.append(dict(mpdu=mp, rate=1.0, preamble="long", f_hz=WIFI_24[6], t_s=t, snr_db=-12.0, cfo_hz=40e3))
        t += len(DT.ppdu_chips(mp, 1.0, "long")) / DT.CHIP_RATE + 250e-6
    x = DT.scene(pk, int((t + 0.5e-3) * fs), fs, fc, seed=21).astype(np.complex64)
    ctx = IQContext(x, fs, fc)
    out = dsss.scan(ctx)
    y2, ofs2 = ctx.ch.slice(WIFI_24[6], 11e6, dsss.FS)
    wp = [dict(a=int(a), b=int(b), ratio=r, metric=m, w=int(w)) for a, b, r, m, w in dsss.weak_preambles(y2)]
    x.tofile(HERE / "dsss_weak.cf32")
    json.dump(clean(dict(fs=fs, fc=fc, n_ppdus=len(out), preambles=ctx.cache["wifi_dsss_preambles"], weak_ch6=wp)),
              open(HERE / "dsss_weak.json", "w"), indent=0)
    return len(ctx.cache["wifi_dsss_preambles"]), wp


if __name__ == "__main__":
    json.dump(clean(blocks()), open(HERE / "blocks.json", "w"), indent=0)
    print("ofdm weak:", ofdm_weak())
    print("dsss weak:", dsss_weak())
