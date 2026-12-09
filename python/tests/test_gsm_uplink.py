"""GSM uplink normal bursts (bench 2026-12-08, testdata/live/LIVE_ELRS_DUAL150_915MHz: ARFCN 104 TSC 7, ARFCN 79
TSC 4): coherent training-sequence match on synthetic GMSK normal bursts, the uplink ARFCN plan, and the edge gate
that lets an LTE carrier ending inside the sampled band reach the cell search."""
import numpy as np
import pytest

from spectrum_intel.decode.base import searchable
from spectrum_intel.model import Signal
from spectrum_intel.receivers.gsm import uplink as UL


def _normal_burst(tsc, rng):
    bits = np.r_[np.zeros(3, np.uint8), rng.integers(0, 2, 58).astype(np.uint8), UL.TSC[tsc],
                 rng.integers(0, 2, 58).astype(np.uint8), np.zeros(3, np.uint8)]
    return UL.gmsk(bits)


@pytest.mark.parametrize("tsc", range(8))
@pytest.mark.parametrize("snr_db", [20, 8])
def test_tsc_found(tsc, snr_db):
    rng = np.random.default_rng(10 * tsc + snr_db)
    n = int(4e-3 * UL.OFS)
    s0 = n // 3
    cfo = 1.2e3
    b = _normal_burst(tsc, rng) * np.exp(2j * np.pi * cfo * np.arange(148 * UL.SPS) / UL.OFS)
    y = np.zeros(n, np.complex64)
    y[s0:s0 + len(b)] = b
    sig = 1.0
    y += (rng.standard_normal(n) + 1j * rng.standard_normal(n)).astype(np.complex64) * np.sqrt(sig / 10 ** (snr_db / 10) / 2)
    t_c = (s0 + 74 * UL.SPS) / UL.OFS
    m = UL.tsc_match(y, UL.OFS, t_c + 40e-6, 0.15e-3, 3e3)
    assert m["tsc"] == tsc and UL.burst_passes(m), m
    assert abs(m["t_s"] - t_c) < 2 * UL.SPS / UL.OFS


def test_noise_never_passes():
    rng = np.random.default_rng(1)
    y = ((rng.standard_normal(200000) + 1j * rng.standard_normal(200000)) / np.sqrt(2)).astype(np.complex64)
    hits = [UL.burst_passes(UL.tsc_match(y, UL.OFS, t, 0.3e-3, 27e3)) for t in np.arange(0.5e-3, 0.18, 1.5e-3)]
    assert not any(hits)


def test_ul_arfcn_plan():
    assert UL.ul_arfcn(910.8e6)[:3] == (104, 910.8e6, 955.8e6)
    assert UL.ul_arfcn(905.8e6)[0] == 79
    assert UL.ul_arfcn(889.8e6)[0] == 1023 and UL.ul_arfcn(880.2e6)[0] == 975
    assert UL.ul_arfcn(1710.2e6)[0] == 512 and UL.ul_arfcn(1784.8e6)[0] == 885
    assert UL.ul_arfcn(920e6) is None


class _Cap:
    fc, fs = 915e6, 61.44e6


def test_edge_gate():
    s = Signal(bursts=[], f0=934.95e6, f1=944.73e6, snr_db=36.0, flags=["truncated_at_capture_edge"])
    assert searchable(s, _Cap())                                  # ends 0.99 MHz inside the sampled band
    s = Signal(bursts=[], f0=884.25e6, f1=902.73e6, snr_db=28.0, flags=["truncated_at_capture_edge"])
    assert not searchable(s, _Cap())                              # cut by the sampled band's edge
    s = Signal(bursts=[], f0=934.95e6, f1=944.73e6, snr_db=36.0, flags=["truncated_at_capture_edge", "lo_leakage"])
    assert not searchable(s, _Cap())
