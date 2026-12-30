"""Walksnail goggle / VRX uplink preamble search (digital_vtx/walksnail.py), bench 2026-12-22.

Real captures (testdata/live): LIVE_WALKSNAIL_UPLINK_5770MHz (uplink alone, in-band SNR 32 dB) and
LIVE_OFDM_VTX_5805MHz (uplink in the gaps of its 19.2 MHz video link). Low SNR: the first capture with white
noise added to -8 dB in-band SNR (the AWGN sweep found every burst in 8/8 seeds there). Noise only: nothing.
"""
import base64
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import fft as sfft

from spectrum_intel.core import common as C
from spectrum_intel.receivers.digital_vtx import detector as DT
from spectrum_intel.receivers.digital_vtx import walksnail as WS
from spectrum_intel.receivers.digital_vtx import walksnail_tpl as TPL

REPO = Path(__file__).resolve().parents[2]
LIVE = REPO / "testdata/live"
UPLINK = LIVE / "LIVE_WALKSNAIL_UPLINK_5770MHz/LIVE_WALKSNAIL_UPLINK_5770MHz.sigmf-meta"
VTX = LIVE / "LIVE_OFDM_VTX_5805MHz/LIVE_OFDM_VTX_5805MHz.sigmf-meta"
STARTS = np.array([0.0038, 7.1669, 14.3300, 21.4930, 28.6559]) * 1e-3


def _search(x, fs, fc, noise=None):
    X = sfft.fft(x, workers=-1)
    nz = C.noise_floor_psd(x)["floor_power_per_sample"] if noise is None else noise
    return WS.search(lambda f, h, r: DT._slice32(X, fs, f, h, r), fs, fc, len(x), nz)


def _need(p):
    if not p.exists():
        pytest.skip(f"{p.name} not in testdata")
    return C.load_capture(str(p))


def test_template_matches_generator():
    """the stored int8 template is what gen_walksnail_tpl.py builds from the bench capture (Python = C++ bytes)"""
    _need(UPLINK)
    sys.path.insert(0, str(REPO / "c++/src/receivers/digital_vtx"))
    import gen_walksnail_tpl as G
    q = np.frombuffer(base64.b64decode("".join(TPL.IQ_INT8_B64)), np.int8)
    assert np.array_equal(q, G.build())
    assert len(WS.TPL) == TPL.LENGTH == 3456 and abs(np.linalg.norm(WS.TPL) - 1) < 1e-5


def test_uplink_capture():
    x, fs, fc, _ = _need(UPLINK)
    links = _search(x, fs, fc)
    assert len(links) == 1
    lk = links[0]
    assert abs(fc + lk["center_off"] - 5772.52e6) < 30e3
    t = np.array([b[0] for b in lk["bursts"]])
    assert len(t) == 5 and np.max(np.abs(t - STARTS)) < 20e-6
    assert 30 < lk["snr_db"] < 35
    assert abs(WS.frame_period(t) - WS.FRAME_S) < 5e-6


def test_uplink_beside_video():
    """the uplink in the video link's gaps; a partial match inside the video (5796.1 MHz) fails the purity test"""
    x, fs, fc, _ = _need(VTX)
    links = _search(x, fs, fc)
    assert len(links) == 1
    assert abs(fc + links[0]["center_off"] - 5807.55e6) < 30e3 and len(links[0]["bursts"]) == 5


def test_uplink_below_noise():
    x, fs, fc, _ = _need(UPLINK)
    x = np.asarray(x, np.complex64)
    # in-band SNR -8 dB: the floor in the burst band raised by white noise (burst power from the clean capture)
    nz = C.noise_floor_psd(x)["floor_power_per_sample"]
    X = sfft.fft(x, workers=-1)
    f = sfft.fftfreq(len(x), 1 / fs)
    band = (f > 0.15e6) & (f < 4.89e6)
    Xb = np.zeros_like(X)
    Xb[band] = X[band]
    yb = sfft.ifft(Xb)
    on = np.concatenate([yb[int(s * fs) + 2000:int((s + 0.95e-3) * fs) - 2000] for s in STARTS])
    p_sig = np.mean(np.abs(on) ** 2) - nz * WS.BW_HZ / fs
    n_add = p_sig / 10 ** (-8 / 10) * fs / WS.BW_HZ - nz        # wideband power per sample to add
    r = np.random.default_rng(7)
    y = (x + (r.standard_normal(len(x)) + 1j * r.standard_normal(len(x))) * np.sqrt(n_add / 2)).astype(np.complex64)
    links = _search(y, fs, fc)
    assert len(links) == 1 and len(links[0]["bursts"]) == 5
    assert abs(fc + links[0]["center_off"] - 5772.52e6) < 30e3
    assert -11 < links[0]["snr_db"] < -5


def test_noise_only():
    for seed in range(3):
        r = np.random.default_rng(100 + seed)
        y = ((r.standard_normal(1 << 21) + 1j * r.standard_normal(1 << 21)) * 0.01).astype(np.complex64)
        assert _search(y, 61.44e6, 5800e6, 2e-4) == []


def test_outside_band_or_narrow():
    r = np.random.default_rng(1)
    y = ((r.standard_normal(1 << 18) + 1j * r.standard_normal(1 << 18)) * 0.01).astype(np.complex64)
    assert _search(y, 61.44e6, 2440e6, 2e-4) == []      # 2.4 GHz: not searched
    assert _search(y, 5e6, 5800e6, 2e-4) == []          # too narrow a capture for the 4.74 MHz burst
