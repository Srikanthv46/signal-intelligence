"""Single-carrier PSK / DSSS data links (receivers.dsss_link; research, PLAN I1,
research/drone_transmitters/22_india_defence_drones.md: HAL UDLU / CDLS-class DSSS links). Synthetic only."""
import numpy as np
import pytest

from spectrum_intel.core.dsp import Channelizer
from spectrum_intel.receivers.dsss_link import analyse
from spectrum_intel.receivers.dsss_link import synth as S

FC = 4.6e9


def _box(x, f_off, width):
    return analyse(Channelizer(x, S.FS, FC), FC + f_off - width / 2, FC + f_off + width / 2)


@pytest.mark.parametrize("rate", [1e6, 5e6, 20e6])
@pytest.mark.parametrize("mod,shape,alpha", [("bpsk", "rect", 0), ("bpsk", "rrc", 0.35), ("qpsk", "rect", 0),
                                             ("qpsk", "rrc", 0.2)])
def test_rates_and_modulations(rate, mod, shape, alpha):
    f = 0.0 if rate >= 20e6 else 7e6
    occ = 2 * rate if shape == "rect" else (1 + alpha) * rate
    r = _box(S.psk(rate, mod, shape, alpha, 15, f), f, 0.9 * occ)
    assert r["class"] == "psk_dsss", r
    assert abs(r["chip_rate_mcps"] - rate / 1e6) < 1e-3 * rate / 1e6 + 1e-3
    assert r["modulation"] == ("BPSK" if mod == "bpsk" else "QPSK / QAM")
    assert abs(r["carrier_mhz"] - (FC + f) / 1e6) < 0.01


@pytest.mark.parametrize("snr", [0, 3])
def test_low_snr(snr):
    for seed in range(3):
        r = _box(S.psk(5e6, "qpsk", "rrc", 0.35, snr, seed=seed), 7e6, 6e6)
        assert r["class"] == "psk_dsss" and abs(r["chip_rate_mcps"] - 5) < 0.01, r


def test_bursts_and_qam():
    on = S.burst_mask(2e-3, 5e-3)
    bur = [(0.3e-3 + k * 5e-3, 2.3e-3 + k * 5e-3) for k in range(3)]
    r = analyse(Channelizer(S.psk(2.5e6, "qpsk", "rrc", 0.35, 15, on=on), S.FS, FC), FC + 5.5e6, FC + 8.5e6, bur)
    assert r["class"] == "psk_dsss" and abs(r["chip_rate_mcps"] - 2.5) < 0.01
    assert _box(S.psk(5e6, "qam16", "rrc", 0.35, 20), 7e6, 6e6)["modulation"] == "QPSK / QAM"


@pytest.mark.parametrize("snr", [6, 20])
def test_lookalikes_rejected(snr):
    for name, x, f, w in (("gfsk", S.gfsk(snr_db=snr), -9e6, 1.2e6), ("msk", S.msk(snr_db=snr), 4e6, 2.4e6),
                          ("ofdm", S.ofdm(snr_db=snr), -5e6, 10e6), ("noise", S.band_noise(snr_db=snr), 10e6, 8e6),
                          ("ook", S.ook_ppm(snr_db=snr), -3e6, 2e6)):
        r = _box(x, f, w)
        assert r["class"] is None, (name, r)


def test_pipeline_labels_a_c_band_dsss_link():
    from spectrum_intel.api import Engine, IQBlock
    x = S.psk(5e6, "qpsk", "rrc", 0.35, 15, f_off=7e6)
    rep = Engine(enable=["dsss_link"]).analyze(IQBlock(x, S.FS, FC, S.FS))
    hit = [s for s in rep["signals"] if s["label"].startswith("Single-carrier PSK / DSSS data link")]
    assert len(hit) == 1, [s["label"] for s in rep["signals"]]
    s = hit[0]
    assert s["label"] == ("Single-carrier PSK / DSSS data link (5 Mchip/s, QPSK / QAM-like) in the 4.4-4.9 GHz "
                          "government / professional band")
    assert s["technology"] == "psk_dsss_link" and s["validation"]["level"] == "research"
    f = s["decode"]["fields"]
    assert s["decode"]["status"] == "partial" and abs(f["chip_rate_mcps"] - 5) < 0.01 and f["modulation"] == "QPSK / QAM"
    assert s["confidence"] == 0.55 and "band_context" in f


def test_pipeline_leaves_802_11b_to_wifi():
    from spectrum_intel.api import Engine, IQBlock
    x = S.psk(11e6, "bpsk", "rect", 0, 15, f_off=0.0)
    rep = Engine(enable=["dsss_link"]).analyze(IQBlock(x, S.FS, 2.437e9, S.FS))
    assert not [s for s in rep["signals"] if s["label"].startswith("Single-carrier PSK")]
