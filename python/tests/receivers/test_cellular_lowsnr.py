"""Low-SNR cellular receivers (bench 2026-12-23), synthetic validation:

- GSM: weak FCCH (purity >= FCCH_PUR_WEAK, burst-aligned start, refined CFO) confirmed by the SCH training sequence,
  coherent SCH (least-squares channel + max-log BCJR) -> BSIC at 0 dB in-band; nothing on noise / GMSK data alone.
- LTE: a cell below the energy detector found from the weak-region trigger (mean power over the floor), PCI + MIB.
- NR: an n78 carrier below the energy detector found from the cyclic-prefix trigger; noise + a CW spur do not fire it.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from spectrum_intel.receivers.gsm import sch as G, uplink as UL

sys.path.insert(0, str(Path(__file__).parent))


# ------------------------------------------------------------------ GSM
def _conv(u):
    s, out = 0, []
    for b in u:
        out += [int(v) for v in G._OUT[s, b]]
        s = G._NXT[s, b]
    return out


def _crc10(b25):
    reg = list(b25) + [0] * 10
    for i in range(25):
        if reg[i]:
            for j in range(11):
                reg[i + j] ^= (0b10101110101 >> (10 - j)) & 1
    return [r ^ 1 for r in reg[25:]]


def gsm_c0(snr_db, seed, fcch=True, cfo=2500.0, n_frames=7):
    """GMSK C0 downlink: FCCH in TS0 of frame 1, SCH in TS0 of frame 2, normal bursts elsewhere, 220 kHz noise."""
    rng = np.random.default_rng(seed)
    info = [int(v) for v in rng.integers(0, 2, 25)]
    c = _conv(info + _crc10(info) + [0] * 4)
    sch = np.array([0] * 3 + c[:39] + list(G.TS_SCH) + c[39:] + [0] * 3, np.uint8)
    bits = []
    for f in range(n_frames):
        for ts in range(8):
            if ts == 0 and f == 1 and fcch:
                b = np.zeros(148, np.uint8)
            elif ts == 0 and f == 2 and fcch:
                b = sch
            else:
                b = np.r_[np.zeros(3, np.uint8), rng.integers(0, 2, 58).astype(np.uint8), UL.TSC[3],
                          rng.integers(0, 2, 58).astype(np.uint8), np.zeros(3, np.uint8)]
            bits.append(np.r_[b, np.ones(9 if ts % 4 == 0 else 8, np.uint8)])
    s = UL.gmsk(np.concatenate(bits))
    s = s * np.exp(2j * np.pi * (cfo * np.arange(len(s)) / G.OFS + rng.uniform()))
    nv = 1 / 10 ** (snr_db / 10) * G.OFS / 200e3
    y = s + np.sqrt(nv / 2) * (rng.standard_normal(len(s)) + 1j * rng.standard_normal(len(s)))
    Y = np.fft.fft(y)
    Y[np.abs(np.fft.fftfreq(len(y), 1 / G.OFS)) > 110e3] = 0
    return np.fft.ifft(Y).astype(np.complex64), info, 1250 * G.SPS


def _gsm_rx(y):
    from spectrum_intel.receivers.gsm.plugin import GsmDecoder
    fc = G.find_fcch_cfo(y, 6.7e3, min_pur=G.FCCH_PUR_WEAK)
    if fc is None:
        return None, None
    y2 = y * np.exp(-2j * np.pi * fc[1] * np.arange(len(y)) / G.OFS)
    sch = GsmDecoder._sch(y2, fc[0] + 5000)
    if fc[2] < G.FCCH_PUR_STRONG and not (sch["ok"] or (sch["d"] and sch["d"][1]["ts_corr"] >= G.SCH_CORR_MIN)):
        return None, None
    return fc, sch


@pytest.mark.parametrize("snr_db", [12.0, 3.0])
def test_gsm_sch_decodes_low_snr(snr_db):
    ok = 0
    for seed in range(4):
        y, info, t0 = gsm_c0(snr_db, seed)
        fc, sch = _gsm_rx(y)
        assert fc is not None and abs(fc[0] - t0) <= 8 and abs(fc[1] - 2500) < 200
        ok += bool(sch["ok"]) and list(sch["bits"][:25]) == info
    assert ok == 4


def test_gsm_weak_fcch_confirmed_at_minus3db():
    hits = sum(_gsm_rx(gsm_c0(-3.0, 10 + s)[0])[0] is not None for s in range(6))
    assert hits >= 3


def test_gsm_no_fcch_on_noise_or_data():
    for s in range(6):
        for snr in (25.0, 3.0):
            assert _gsm_rx(gsm_c0(snr, 50 + s, fcch=False)[0])[0] is None
        rng = np.random.default_rng(s)
        n = int(30e-3 * G.OFS)
        assert _gsm_rx(((rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)).astype(np.complex64))[0] is None


# ------------------------------------------------------------------ LTE / NR through the pipeline
def _analyze(x, fs, fc, rx, ppm):
    from spectrum_intel.analyze import analyze
    from spectrum_intel.decode import registry
    from spectrum_intel.io.sigmf import Capture
    a = analyze(Capture.from_iq(x, fs, fc, name="syn"), None, registry.plugins([rx]),
                ppm={"ppm": ppm, "source": "caller"})
    return a.signals


def test_lte_weak_cell_found_below_energy_detector():
    from test_lte_sib1 import synth
    inb = 10 * np.log10(1024 / 300)                       # synth SNR is over fs; in-band = + 5.3 dB
    x, fs, fc, tr = synth(snr_db=-3.0 - inb, seed=21, n_rb=25, P=1, pci=351, duplex="FDD", n_frames=4, mcs=4,
                          dci_vrb=(10, 6), fs=15.36e6, f_off=1.0e6, cfo_hz=700.0)
    sig = _analyze(x[:int(34e-3 * fs)], fs, fc, "lte", 700.0 / 1841e6 * 1e6)
    lte = [s for s in sig if s.features.get("decoder") == "lte"]
    assert len(lte) == 1 and lte[0].decoded["fields"]["pci"] == 351, [s.label for s in lte]
    assert lte[0].decoded["fields"].get("mib"), lte[0].decoded["reason"]


def test_lte_noise_only_no_cell():
    rng = np.random.default_rng(3)
    n = int(34e-3 * 15.36e6)
    x = ((rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)).astype(np.complex64)
    assert not [s for s in _analyze(x, 15.36e6, 1840e6, "lte", 0.4) if s.features.get("decoder") == "lte"]


def test_nr_cp_trigger_and_weak_cell():
    from spectrum_intel.core.dsp import Channelizer
    from spectrum_intel.receivers.nr import ssb as S
    import nr_synth
    x, fs, fc, tr = nr_synth.make(-6.0, seed=0)
    ch = Channelizer(x, fs, fc)
    assert S.cp_trigger(ch, fc - 14.5e6, fc + 14.5e6, 30e3) >= S.CP_TRIGGER_Z
    rng = np.random.default_rng(1)
    w = ((rng.standard_normal(len(x)) + 1j * rng.standard_normal(len(x))) / np.sqrt(2)).astype(np.complex64)
    w += (0.3 * np.exp(2j * np.pi * 1.3e6 * np.arange(len(x)) / fs)).astype(np.complex64)      # a CW spur
    assert S.cp_trigger(Channelizer(w, fs, fc), fc - 14.5e6, fc + 14.5e6, 30e3) < S.CP_TRIGGER_Z
    nr = [s for s in _analyze(x, fs, fc, "nr", 0.43) if s.features.get("decoder") == "nr_ssb"]
    assert len(nr) == 1 and nr[0].decoded["fields"]["pci"] == tr["pci"] and nr[0].decoded["status"] == "success"
    assert nr[0].decoded["steps"][0].startswith("trigger: no energy signal")


def _gsm_wide(snr_db, seed, fcch=True):
    """The C0 of gsm_c0 at +0.6 MHz in a 8.67 MSps block at 939.4 MHz (ARFCN 25), white noise at the same density."""
    from scipy.signal import resample_poly
    y, _, _ = gsm_c0(200.0, 100 + seed, fcch=fcch, n_frames=8)      # noiseless; white noise added at 8.67 MSps
    fs = G.OFS * 8
    x = resample_poly(y, 8, 1) * np.exp(2j * np.pi * 0.6e6 * np.arange(8 * len(y)) / fs)
    rng = np.random.default_rng(seed)
    nv = np.mean(np.abs(x) ** 2) / 10 ** (snr_db / 10) * fs / 200e3   # in-band SNR over 200 kHz
    x = x + np.sqrt(nv / 2) * (rng.standard_normal(len(x)) + 1j * rng.standard_normal(len(x)))
    return x.astype(np.complex64), fs


def test_gsm_weak_carrier_trigger_pipeline():
    """A -3 dB C0 stays below the energy detector; the mean-power trigger + FCCH/SCH confirmation still finds it,
    with the trigger in the provenance. Noise alone gives nothing."""
    found = 0
    for seed in range(4):
        x, fs = _gsm_wide(-3.0, seed)
        g = [s for s in _analyze(x, fs, 939.4e6, "gsm", 2500 / 940e6 * 1e6) if s.features.get("decoder") == "gsm"]
        if g:
            assert len(g) == 1 and g[0].label.startswith("GSM BCCH ARFCN 25"), [s.label for s in g]
            assert g[0].decoded["steps"][0].startswith("trigger: no energy signal")
            found += 1
    assert found >= 2                    # synthetic: 3/4 at -3 dB, 1/4 at -5 dB, success (BSIC) at 0 dB 3/4
    rng = np.random.default_rng(7)
    n = int(34e-3 * G.OFS * 8)
    x = ((rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)).astype(np.complex64)
    assert not [s for s in _analyze(x, G.OFS * 8, 939.4e6, "gsm", 2.66) if s.features.get("decoder") == "gsm"]


def test_nr_single_beam_weak_cell():
    """One SSB beam (1-2 real SSBs per block): noise-level PSS instances are dropped before SSS/PBCH combining and a
    PSS below the scan gate counts with a PBCH CRC. Synthetic: success 4/4 at -6 dB, 4/4 at -7, 3/4 at -8 (was 1/4
    at -6 before)."""
    import nr_synth
    ok = 0
    for seed in range(4):
        x, fs, fc, tr = nr_synth.make(-7.0, seed=seed, n_beams=1)
        nr = [s for s in _analyze(x, fs, fc, "nr", 0.43) if s.features.get("decoder") == "nr_ssb"]
        assert all(s.decoded["fields"]["pci"] == tr["pci"] for s in nr), [s.label for s in nr]
        ok += any(s.decoded["status"] == "success" for s in nr)
    assert ok >= 3
