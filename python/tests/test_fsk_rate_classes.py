"""Radio-chip FSK rate classes (2026-12-16, bench/fsk_rate_table): every data-sheet rate the symbol-rate estimator
measures gets a rate class instead of fsk_unknown, and the classes that existed keep their rates."""
import numpy as np
import pytest
from spectrum_intel.receivers.rc_link import detector as D, synth as S
from spectrum_intel.receivers.rc_link.plugin import RcLinkDecoder

# (measured rate, measured deviation) -> label; deviations as measured (~0.8 x true), bench/fsk_rate_table/after.json
CASES = [
    (1.300e6, 242e3, "flrc_1m3_like"), (1.040e6, 183e3, "flrc_1m04_like"), (1.000e6, 200e3, "bluetooth_like"),
    (0.800e6, 142e3, "gfsk_800k_like"), (0.800e6, 339e3, "gfsk_800k_like"), (0.650e6, 117e3, "elrs_flrc_like"),
    (0.520e6, 108e3, "flrc_520k_like"), (0.500e6, 103e3, "afhds2a_like"), (0.500e6, 159e3, "afhds2a_like"),
    (0.400e6, 83e3, "gfsk_400k_like"), (0.400e6, 166e3, "gfsk_400k_like"), (0.325e6, 68e3, "flrc_325k_like"),
    (0.300e6, 82e3, "elrs_gfsk_like"), (0.260e6, 55e3, "gfsk_250k_like"), (0.250e6, 139e3, "gfsk_250k_like"),
    (0.250e6, 53e3, "gfsk_250k_like"), (0.125e6, 27e3, "gfsk_125k_like"), (0.1281e6, 33e3, "gfsk_125k_like"),
    (0.100e6, 62e3, "fsk_100k_like"), (0.070e6, 51e3, "frsky_d16_like"),
]


def _meas(R, dev, fc=2.44e9):
    dur = max(200.0, 120 / R * 1e6)
    return dict(sym_rate=R, dev_hz=dev, sym_conc=0.9, snr_db=20.0, const_env=True, t0_us=0.0, t1_us=dur,
                bw99=2 * (dev + R / 2), fsk_center=fc)


@pytest.mark.parametrize("R,dev,label", CASES)
def test_rate_class(R, dev, label):
    fam, lab, conf, _ = D._fsk_classify(_meas(R, dev))
    assert lab == label and conf < 0.95


def test_chip_classes_have_names_and_stay_2g4():
    for lab in D.CHIP_CLASS_NAMES:
        assert any(c[0] == lab for c in D.FSK_CLASSES)
    # the 2.4 GHz rows do not label sub-GHz bursts (SiK / Crossfire territory)
    assert D._fsk_classify(_meas(0.25e6, 139e3, fc=915e6), fc=915e6)[1] != "gfsk_250k_like"


def test_nrf24_250k_link_end_to_end():
    rng = np.random.default_rng(3)
    fs, fc = 61.44e6, 2440e6
    x = S.noise_capture(rng=np.random.default_rng(1003))
    b = S.gfsk_fhss_link(bitrate=250e3, dev_hz=160e3, n_bytes=20, interval_us=1000,
                         channels=np.arange(fc - 24e6, fc + 24e6, 2e6) + 0.3e6, rng=rng,
                         f_window=(fc - 26e6, fc + 26e6), dur_s=len(x) / fs - 1e-3)[:6]
    y, b = S.embed(x, fs, fc, b, 20.0)
    ems = D.detect_fsk(y, np.fft.fft(y), fs, fc)
    labs = [e.label for e in ems]
    assert labs.count("gfsk_250k_like") >= 5 and "elrs_gfsk_like" not in labs
    e = next(e for e in ems if e.label == "gfsk_250k_like")
    assert RcLinkDecoder().pretty("gfsk_250k_like", [e]).startswith("250 kb/s FSK link-like")
