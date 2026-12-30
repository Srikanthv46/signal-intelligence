"""DJI Lightbridge video downlink: preamble search (digital_vtx/lightbridge.py on preamble.py) and the detector's
identification, bench 2026-12-30.

Real captures: testdata/live/LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz (user ground truth: a DJI Phantom, Lightbridge,
generation unknown; two preambles 14.000 ms apart) and testdata DJI_Phantom_4_20251119-182450 (the same preamble in
another session, through multipath: purity 0.39, sequence coherence 0.89). Low SNR: white noise to -9 dB in-band SNR
(the bench sweep found the link in 3/3 seeds there). Noise only: nothing. The detector on the Lightbridge capture: one
Lightbridge-identified link and none of the three false weak 'unknown OFDM' links of the old aggregate-CP path.
"""
import base64
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import fft as sfft

from spectrum_intel.core import common as C
from spectrum_intel.receivers.digital_vtx import detector as DT
from spectrum_intel.receivers.digital_vtx import lightbridge as LB
from spectrum_intel.receivers.digital_vtx import lightbridge_tpl as TPL
from spectrum_intel.receivers.digital_vtx import plugin as PL

REPO = Path(__file__).resolve().parents[2]
CAP = REPO / "testdata/live/LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz/LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz.sigmf-meta"
P4 = REPO / "testdata/DJI_Phantom_4_20251119-182450/D_20251119-182450.sigmf-meta"
LABEL = "DJI Lightbridge-like video downlink (Phantom; generation not identified)"


def _search(x, fs, fc, noise=None):
    X = sfft.fft(x, workers=-1)
    nz = C.noise_floor_psd(x)["floor_power_per_sample"] if noise is None else noise
    return LB.search(lambda f, h, r: DT._slice32(X, fs, f, h, r), fs, fc, len(x), nz)


def _need(p):
    if not p.exists():
        pytest.skip(f"{p.name} not in testdata")
    return C.load_capture(str(p))


def test_template_matches_generator():
    """the stored int8 template is what gen_lightbridge_tpl.py builds from the testdata capture (Python = C++ bytes);
    a comb-2 symbol: >= 95 % of its power on the even subcarriers"""
    _need(CAP)
    sys.path.insert(0, str(REPO / "c++/src/receivers/digital_vtx"))
    import gen_lightbridge_tpl as G
    q = np.frombuffer(base64.b64decode("".join(TPL.IQ_INT8_B64)), np.int8)
    assert np.array_equal(q, G.build())
    assert len(LB.TPL) == TPL.LENGTH == 1024 and abs(np.linalg.norm(LB.TPL) - 1) < 1e-5
    S = np.fft.fft(LB.TPL)
    k = np.r_[-432:0, 1:433]
    p = np.abs(S[k % 1024]) ** 2
    assert p[k % 2 == 0].sum() / p.sum() > 0.95


def test_capture():
    x, fs, fc, _ = _need(CAP)
    links = _search(x, fs, fc)
    assert len(links) == 1
    lk = links[0]
    assert abs(fc + lk["center_off"] - 2425.515e6) < 10e3
    t = np.array([b[0] for b in lk["bursts"]])
    assert len(t) == 2 and np.max(np.abs(t - np.array([11.380, 25.379]) * 1e-3)) < 20e-6
    assert abs(LB.frame_period(t) - LB.FRAME_S) < 5e-6


def test_other_session_through_multipath():
    """the Phantom 4 testdata (folder label; frequency label +20 MHz): the same preamble, found by its sequence
    coherence where the multipath channel fails the purity test"""
    x, fs, fc, _ = _need(P4)
    links = _search(x, fs, fc)
    assert len(links) == 1 and abs(fc + links[0]["center_off"] - 2446.53e6) < 20e3


def test_below_noise():
    x, fs, fc, _ = _need(CAP)
    x = np.asarray(x, np.complex64)
    nz = C.noise_floor_psd(x)["floor_power_per_sample"]
    snr0 = _search(x, fs, fc, nz)[0]["snr_db"]
    p_sig = nz * LB.BW_HZ / fs * 10 ** (snr0 / 10)
    n_add = p_sig / 10 ** (-9 / 10) * fs / LB.BW_HZ - nz         # wideband power per sample to add: -9 dB in band
    r = np.random.default_rng(7)
    y = (x + (r.standard_normal(len(x)) + 1j * r.standard_normal(len(x))) * np.sqrt(n_add / 2)).astype(np.complex64)
    links = _search(y, fs, fc, nz + n_add)
    assert len(links) == 1 and len(links[0]["bursts"]) == 2
    assert abs(fc + links[0]["center_off"] - 2425.515e6) < 30e3


def test_noise_only_and_outside():
    for seed, f0 in ((100, 2427e6), (101, 5787e6)):
        r = np.random.default_rng(seed)
        y = ((r.standard_normal(1 << 21) + 1j * r.standard_normal(1 << 21)) * 0.01).astype(np.complex64)
        assert _search(y, 61.44e6, f0, 2e-4) == []
    y = np.full(1 << 18, 0.01, np.complex64)
    assert _search(y, 61.44e6, 5200e6, 2e-4) == []      # 5.2 GHz: not searched
    assert _search(y, 10e6, 2427e6, 2e-4) == []         # too narrow a capture for the 9.46 MHz preamble


def test_walksnail_video_not_lightbridge():
    """Walksnail video (2048-FFT, 18.9 MHz, 5.8 GHz) has a comb-2 training symbol too: partial matches (z ~15,
    coherence 0.47) are dropped"""
    p = REPO / "testdata/live/LIVE_OFDM_VTX_5805MHz/LIVE_OFDM_VTX_5805MHz.sigmf-meta"
    x, fs, fc, _ = _need(p)
    assert _search(x, fs, fc) == []


def test_detector_identifies_lightbridge_no_false_weak_links():
    """digital_vtx on the capture: the blind link is identified by its preamble (label, model candidates, no 2-TX
    claim); the old aggregate-CP path's three weak 'unknown OFDM' links (Tu 74 / 77 / 83 us, whose symbol-rate line
    was as strong at every lag) are gone"""
    x, fs, fc, _ = _need(CAP)
    em = [e for e in DT.detect(x, fs, fc, {"herelink": False, "hdzero": False}) if e.family == "digital_vtx"]
    assert not [e for e in em if e.label.endswith("_lowsnr")]
    lb = [e for e in em if (e.features.get("system_id") or {}).get("system") == "DJI Lightbridge"]
    assert lb and all(abs(e.features["tu_us"] - 91.43) < 0.1 for e in lb)
    assert all(e.features["tx_antennas"].get("tx_antennas") is None for e in lb)
    res = PL.DigitalVtxDecoder().summarise(lb, None)
    assert res["label"] == LABEL
    m = res["fields"]["model"]
    assert m["model"] is None and "Phantom 4" in m["candidates"] and "Phantom 3 Professional / Advanced" in m["candidates"]
