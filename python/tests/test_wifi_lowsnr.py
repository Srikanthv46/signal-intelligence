"""Wi-Fi at low SNR (2026-12-23): weak 802.11 OFDM and 802.11b preambles, decoded or detected near the noise floor.

  1. Fine CFO from the L-LTF pair has the right sign (it used to double the coarse STF error).
  2. Channel-estimate smoothing: width 0 on a frequency-selective channel at high SNR, > 0 on a flat one at low SNR.
  3. CPE smoothing leaves high-SNR PPDUs alone and averages low-SNR ones.
  4. The FFT fast path of WifiDetector.baseband equals the direct mix + resample_poly.
  5. 802.11a/g 6 Mb/s at 1 dB in-band: most PPDUs found and FCS-valid (the 0.75 / 4 dB L-STF trigger found none
     below ~5 dB); noise blocks give no PPDU.
  6. 802.11b long-preamble beacons at -12 dB in-band: found as weak preambles (SYNC m-sequence), none on noise;
     the plugin reports them "-like", partial.
"""
from __future__ import annotations

import os
import sys

import numpy as np

from spectrum_intel.core.bands_india import WIFI_24
from spectrum_intel.core.dsp import IQContext
from spectrum_intel.receivers.wifi import dsss, ofdm_rx as W, ofdm_tx as TX, payload as P
from spectrum_intel.receivers.wifi import dsss_tx as DT

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "receivers"))

FS, FC = 61.44e6, 2437e6
CH6 = [c for c in W.channel_plan(FC, FS, 60e6) if c["name"] == "2g6"]


def _ofdm_scene(snr, seed, n=1 << 20, cfo=0.0, rate=6, k=8):
    rng = np.random.default_rng(seed)
    pp, t = [], 100e-6
    for _ in range(k):
        mpdu = bytes([0x80, 0, 0, 0]) + bytes(18) + bytes([0x10, 0]) + bytes(rng.integers(0, 256, 100, dtype=np.uint8))
        s = TX.ppdu(mpdu, fmt="NON_HT", rate_mbps=rate)
        pp.append(dict(samples=s, f_hz=FC, t_s=t, snr_db=snr, cfo_hz=cfo))
        t += len(s) / 20e6 + 300e-6
    return TX.scene(pp, n, FS, FC, seed=seed), pp


def _fcs(p):
    rx = p.extra["_rx"]
    return P.decode_nonht_payload(rx[0], p.lsig_rate_mbps, p.lsig_length, rx[1], rx[2])[1]


def test_fine_cfo_sign():
    for cfo in (30e3, -80e3):
        x, _ = _ofdm_scene(30, 1, n=1 << 16, cfo=cfo, k=1)
        pk = W.WifiDetector(FS, FC, channels=CH6).run(x)
        assert len(pk) == 1 and abs(pk[0].cfo_khz * 1e3 - cfo) < 1.5e3, (cfo, pk[0].cfo_khz)


def test_channel_smoothing_width():
    sc = W.USED_SC
    rng = np.random.default_rng(3)
    flat = np.zeros(64, complex)
    flat[W._bins(sc)] = 1.0 + 0.5 * (rng.normal(size=len(sc)) + 1j * rng.normal(size=len(sc)))   # noise var 0.5
    assert W.smooth_h(flat, sc, 1.0)[1] >= 4
    sel = np.zeros(64, complex)
    sel[W._bins(sc)] = np.exp(2j * np.pi * sc / 6.0) * (1 + 0.8 * np.cos(sc)) + 0.01 * rng.normal(size=len(sc))
    assert W.smooth_h(sel, sc, 2e-4)[1] == 0


def test_cpe_smoothing():
    c = np.exp(1j * (0.05 * np.arange(20))) * 3
    assert np.array_equal(P.smooth_cpe(c, 10 ** 2.0), c)              # 20 dB: unchanged
    rng = np.random.default_rng(0)
    noisy = c + rng.normal(size=20) + 1j * rng.normal(size=20)
    sm = P.smooth_cpe(noisy, 1.0)
    err = lambda z: np.std(np.angle(z * np.exp(-1j * 0.05 * np.arange(20))))   # noqa: E731
    assert err(sm) < 0.6 * err(noisy)


def test_fast_baseband_equals_direct():
    assert W._fast_plan(1 << 21, 61.44e6) == (768000, 8, 9)
    assert W._fast_plan(1 << 21, 20e6) is None                    # no rate reduction: direct path
    rng = np.random.default_rng(5)
    n = 1 << 18
    x = (rng.normal(size=n) + 1j * rng.normal(size=n)).astype(np.complex64)
    det = W.WifiDetector(FS, FC)
    for c in det.channels[:2] + det.channels[5:6]:
        a = det.baseband(x, c["offset_hz"])
        W._FAST_PLANS[(n, FS)] = None
        b = det.baseband(x, c["offset_hz"])
        W._FAST_PLANS.clear()
        s = slice(2000, -2000)
        assert len(a) == len(b)
        assert abs(np.vdot(a[s], b[s])) / np.linalg.norm(a[s]) / np.linalg.norm(b[s]) > 0.9999


def test_ofdm_6mbps_at_1db():
    found = fcs = total = 0
    for seed in range(2):
        x, pp = _ofdm_scene(1.0, seed)
        pk = W.WifiDetector(FS, FC, channels=CH6).run(x)
        for q in pp:
            m = [p for p in pk if abs(p.start_us - q["t_s"] * 1e6) < 3]
            total += 1
            found += bool(m)
            fcs += bool(m) and bool(_fcs(m[0]))
        assert len(pk) <= len(pp)                                   # nothing that is not a sent PPDU
    assert found >= 0.75 * total and fcs >= 0.6 * total, (found, fcs, total)


def test_ofdm_noise_gives_nothing():
    for seed in range(2):
        rng = np.random.default_rng(900 + seed)
        n = 1 << 20
        x = ((rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2)).astype(np.complex64)
        assert W.WifiDetector(FS, FC).run(x) == []


def _dsss_scene(snr, seed, pre="long", k=6):
    pk, t = [], 0.4e-3
    for i in range(k):
        mp = DT.beacon(ssid=f"t{i}", channel=6)
        pk.append(dict(mpdu=mp, rate=1.0 if pre == "long" else 2.0, preamble=pre, f_hz=WIFI_24[6], t_s=t,
                       snr_db=snr, cfo_hz=50e3))
        t += len(DT.ppdu_chips(mp, pk[-1]["rate"], pre)) / DT.CHIP_RATE + 250e-6
    return DT.scene(pk, int((t + 1e-3) * FS), FS, FC, seed=seed), pk


def test_dsss_weak_preambles_at_minus_12db():
    x, pk = _dsss_scene(-12.0, 4)
    ctx = IQContext(x, FS, FC)
    out = dsss.scan(ctx)
    assert not [r for r in out if r.get("plcp_crc_ok")]             # far below the header threshold
    pre = ctx.cache["wifi_dsss_preambles"]
    hit = sum(any(abs(w["t0"] - p["t_s"]) < 100e-6 and abs(w["channel"] - 6) <= 1 for w in pre) for p in pk)
    assert hit >= 5, (hit, pre)
    assert len(pre) <= len(pk)                                       # one per PPDU
    assert all(w["preamble"] == "long" and w["sync_metric"] >= dsss.PRE_SYNC_METRIC for w in pre)
    from spectrum_intel.receivers.wifi.plugin_dsss import WifiDsssDecoder
    sig = WifiDsssDecoder().capture_signals(ctx)
    assert len(sig) == 1
    assert "802.11b DSSS-like" in sig[0].label and sig[0].decoded["status"] == "partial", sig[0].label


def test_dsss_noise_has_no_preamble():
    for seed in range(2):
        rng = np.random.default_rng(700 + seed)
        n = 1 << 20
        x = ((rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2)).astype(np.complex64)
        ctx = IQContext(x, FS, FC)
        assert dsss.scan(ctx) == [] and ctx.cache["wifi_dsss_preambles"] == []


def test_sync_metric_noise_tail():
    rng = np.random.default_rng(11)
    m = [dsss.sync_metric(rng.normal(size=296) + 1j * rng.normal(size=296))[0] for _ in range(300)]
    assert max(m) < dsss.PRE_SYNC_METRIC


def test_weak_plateau_cfo_gate_real_capture():
    """D_20251119-183758 (2420 MHz): on partial channel 2g8 one weak 6 Mb/s PPDU is kept; a DSSS plateau that decodes
    as '54 Mb/s, CFO 261 kHz' (106 ppm, beyond 802.11's +-40 ppm + receiver error) is rejected by WEAK_MAX_CFO_PPM."""
    from pathlib import Path
    import pytest
    from spectrum_intel.core.dsp import IQContext
    from spectrum_intel.io.sigmf import load
    from spectrum_intel.receivers.wifi import ofdm_rx as W
    meta = Path(__file__).resolve().parents[2] / "testdata/D_20251119-183758/D_20251119-183758.sigmf-meta"
    if not meta.exists():
        pytest.skip("testdata D_20251119-183758 not present")
    cap = load(meta)
    ch = [c for c in W.channel_plan(cap.fc, cap.fs, 60e6) if c["name"] == "2g8"]
    det = W.WifiDetector(cap.fs, cap.fc, channels=ch)
    pk = det.run(cap.iq, X=IQContext(cap.iq, cap.fs, cap.fc).ch.X)
    assert [(p.start_us, p.lsig_rate_mbps, p.lsig_length) for p in pk] == [(7676.058, 6, 14)]
    assert all(abs(p.cfo_khz) < 60e-6 * 2447e3 for p in pk)
