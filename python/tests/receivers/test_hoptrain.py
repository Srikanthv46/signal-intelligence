"""Hopping links of any modulation identified by published hop timing (digital_vtx hoptrain.py; research, synthetic
only: research/drone_transmitters/20_non_dji_links.md). A 34 ms capture at 2440 MHz / 61.44 MSps holds three hopping
transmitters with noise-like (modulation-agnostic) bursts: Skydroid H12 (6.06 MHz x 0.25 ms every 2.969 ms), SIYI
MK15E (3.32 MHz x 1.55 ms every 4.985 ms) and an Autel EVO II-like 1.2 MHz x 0.8 ms uplink (every 6 ms); plus random
4 MHz bursts with no hop lattice, which must not be named. (Bursts touching in both time and frequency -- an Autel
hop right against an H12 hop -- are measured as one: the synthetic channels keep a gap.)"""
import numpy as np
import pytest

from spectrum_intel.receivers.digital_vtx.hoptrain import _period, hop_trains

FS, FC = 61.44e6, 2.44e9
L = int(0.034 * FS)
# (name, width Hz, on s, period s, first start s, channel offsets Hz)
TRAINS = [("Skydroid H12", 6.06e6, 0.25e-3, 2.969e-3, 0.8e-3, (-20e6, 5e6, -8e6, 18e6, 0.0, -14e6, 11e6, -2e6)),
          ("SIYI MK15E", 3.32e6, 1.55e-3, 4.985e-3, 1.9e-3, (24e6, -25e6, 14e6, -17e6, 22e6)),
          ("Autel EVO II", 1.2e6, 0.8e-3, 6.0e-3, 3.1e-3, (9.5e6, -11.5e6, 2.5e6, 15.5e6))]


def _burst(rng, n, width):
    X = np.fft.fft(rng.standard_normal(n) + 1j * rng.standard_normal(n))
    X[np.abs(np.fft.fftfreq(n, 1 / FS)) > width / 2] = 0
    return np.fft.ifft(X)


def synth(seed=11, random_bursts=True):
    rng = np.random.default_rng(seed)
    x = (rng.standard_normal(L) + 1j * rng.standard_normal(L)) * 0.01
    n = np.arange(L)
    truth = []
    for name, w, on, T, t0, chans in TRAINS:
        k, t = 0, t0
        while t + on < 0.034 - 0.2e-3:
            f = chans[k % len(chans)]
            a, m = int(t * FS), int(on * FS)
            x[a:a + m] += 0.3 * _burst(rng, m, w) * np.exp(2j * np.pi * f * n[a:a + m] / FS)
            truth.append((name, t, f))
            k += 1
            t += T
    if random_bursts:                                   # bursty clutter: no lattice, same width
        for t in rng.uniform(1e-3, 32e-3, 6):
            a, m = int(t * FS), int(0.6e-3 * FS)
            f = rng.uniform(-25e6, 25e6)
            x[a:a + m] += 0.3 * _burst(rng, m, 4e6) * np.exp(2j * np.pi * f * n[a:a + m] / FS)
    return x.astype(np.complex64), truth


def test_period_lattice_with_missed_hops():
    T = 2.969e-3
    s = np.array([0, 1, 2, 4, 5, 7, 8, 9]) * T + 0.4e-3 + np.random.default_rng(1).normal(0, 8e-6, 8)
    p, fit = _period(s)
    assert p is not None and abs(p - T) < 5e-6 and fit >= 0.7
    assert _period(np.sort(np.random.default_rng(2).uniform(0, 0.03, 8)))[0] is None


def test_trains_from_boxes():
    boxes = [(0.8e-3 + k * 2.969e-3, 1.05e-3 + k * 2.969e-3, 2.42e9 + (k % 3) * 20e6, 2.42606e9 + (k % 3) * 20e6, 20)
             for k in range(8)]
    boxes += [(5e-3, 5.6e-3, 2.45e9, 2.454e9, 20), (17e-3, 17.6e-3, 2.43e9, 2.434e9, 20)]
    tr = hop_trains(boxes, 0.034)
    assert len(tr) == 1 and len(tr[0]["bursts"]) == 8 and tr[0]["n_channels"] == 3
    assert abs(tr[0]["period_ms"] - 2.969) < 0.01 and abs(tr[0]["bw_mhz"] - 6.06) < 0.01


@pytest.fixture(scope="module")
def report():
    from spectrum_intel.api import Engine, IQBlock
    x, _ = synth()
    return Engine(enable=["digital_vtx"]).analyze(IQBlock(x, FS, FC, FS))


def test_pipeline_names_the_three_links(report):
    labs = [s["label"] for s in report["signals"] if s["label"].endswith("hopping link (hop timing)")]
    assert any(lab.startswith("Skydroid H12") for lab in labs), labs
    assert any("SIYI MK15E" in lab for lab in labs), labs
    assert any("Autel EVO II" in lab for lab in labs), labs
    for s in report["signals"]:
        if s["label"].endswith("hopping link (hop timing)"):
            f = s["decode"]["fields"]
            assert s["decode"]["status"] == "not_possible" and "-like" in s["label"]
            assert f["model"]["basis"] == "inferred" and f["n_channels"] >= 2
            assert s["technology"] == "drone_hopping_link" and s["validation"]["level"] == "research"
            assert "hop timing" in s["description"] or s["evidence"]


def test_random_bursts_are_not_named(report):
    for s in report["signals"]:
        if s["label"].endswith("hopping link (hop timing)"):
            f = s["decode"]["fields"]
            assert not (abs(f["hop_bw_mhz"] - 4.0) < 0.3 and abs(f["hop_us"] - 600) < 60), s["label"]


def test_refine_splits_a_merged_box_and_tightens_edges():
    """One coarse box over two bursts (overlapping in time, apart in frequency) and spectrogram-widened edges."""
    from spectrum_intel.receivers.digital_vtx.hoptrain import refine_all
    rng = np.random.default_rng(5)
    n = int(4e-3 * FS)
    x = (rng.standard_normal(n) + 1j * rng.standard_normal(n)) * 0.01
    t = np.arange(n) / FS
    for t0, on, w, f in ((1.0e-3, 0.8e-3, 1.2e6, 9.5e6), (1.6e-3, 0.25e-3, 6.06e6, 4.0e6)):
        a, m = int(t0 * FS), int(on * FS)
        x[a:a + m] += 0.3 * _burst(rng, m, w) * np.exp(2j * np.pi * f * t[a:a + m])
    got = refine_all(x.astype(np.complex64), FS, FC, [(0.85e-3, 2.05e-3, FC + 0.5e6, FC + 10.6e6, 20.0)])
    assert len(got) == 2, got
    for (t0, t1, f0, f1, snr), (s0, on, w, f) in zip(sorted(got, key=lambda g: -(g[1] - g[0])),
                                                    ((1.0e-3, 0.8e-3, 1.2e6, 9.5e6), (1.6e-3, 0.25e-3, 6.06e6, 4.0e6))):
        assert abs(t0 - s0) < 10e-6 and abs((t1 - t0) - on) < 15e-6
        assert abs((f1 - f0) - w) < 0.15e6 and abs((f0 + f1) / 2 - FC - f) < 0.1e6 and snr > 20


# ---- PLAN I3 (research/drone_transmitters/22_india_defence_drones.md): unknown frequency-hopping links
UNKNOWN = ("unknown FHSS", 2.0e6, 0.9e-3, 3.7e-3, 0.6e-3, (-22e6, 8e6, -6e6, 20e6, -14e6, 2e6, 14e6))


def synth_unknown(seed=21, bt=True):
    """One hopping link whose timing matches no catalog row (2 MHz x 0.9 ms every 3.7 ms on 7 channels) and a
    Bluetooth BR/EDR-like train (1 MHz x 0.366 ms every 1.25 ms: the 625 us slot lattice), at 2440 MHz."""
    rng = np.random.default_rng(seed)
    x = (rng.standard_normal(L) + 1j * rng.standard_normal(L)) * 0.01
    n = np.arange(L)
    trains = [UNKNOWN] + ([("bt", 1.0e6, 0.366e-3, 1.25e-3, 0.3e-3,
                            tuple(np.linspace(-27e6, 27e6, 23)))] if bt else [])
    for name, w, on, T, t0, chans in trains:
        k, t = 0, t0
        while t + on < 0.034 - 0.2e-3:
            a, m = int(t * FS), int(on * FS)
            f = chans[(k * 5) % len(chans)]
            x[a:a + m] += 0.3 * _burst(rng, m, w) * np.exp(2j * np.pi * f * n[a:a + m] / FS)
            k += 1
            t += T
    return x.astype(np.complex64)


def test_unknown_train_rules():
    from spectrum_intel.receivers.digital_vtx.hoptrain import unknown_train_ok
    base = dict(bursts=[0] * 8, n_channels=4, lattice_fit=0.9, bw_mhz=2.0, period_ms=3.7)
    assert unknown_train_ok(base)
    assert not unknown_train_ok(dict(base, bursts=[0] * 5))                 # too few hops
    assert not unknown_train_ok(dict(base, n_channels=2))                   # two channels: may be two bursty carriers
    assert not unknown_train_ok(dict(base, lattice_fit=0.75))
    assert not unknown_train_ok(dict(base, period_ms=None))
    assert not unknown_train_ok(dict(base, bw_mhz=1.0, period_ms=1.25))     # Bluetooth slot lattice
    assert unknown_train_ok(dict(base, bw_mhz=2.0, period_ms=1.25))         # wider than Bluetooth


@pytest.fixture(scope="module")
def report_unknown():
    from spectrum_intel.api import Engine, IQBlock
    return Engine(enable=["digital_vtx"]).analyze(IQBlock(synth_unknown(), FS, FC, FS))


def test_unknown_hopping_link_reported(report_unknown):
    unk = [s for s in report_unknown["signals"] if s["label"].startswith("unknown frequency-hopping link")]
    assert unk, [s["label"] for s in report_unknown["signals"]]
    for s in unk:
        f = s["decode"]["fields"]
        assert abs(f["hop_bw_mhz"] - 2.0) < 0.2 and abs(f["hop_us"] - 900) < 60
        assert abs(f["hop_period_ms"] - 3.7) < 0.02 and abs(f["hop_rate_per_s"] - 270.3) < 2
        assert f["n_channels"] >= 3 and "model" not in f
        assert s["technology"] == "frequency_hopping_link" and s["validation"]["level"] == "research"
        assert s["decode"]["status"] == "not_possible" and s["confidence"] == 0.5


def test_bluetooth_slot_train_not_reported(report_unknown):
    for s in report_unknown["signals"]:
        if s["label"].startswith("unknown frequency-hopping link"):
            assert s["decode"]["fields"]["hop_bw_mhz"] > 1.6, s["label"]


def test_known_links_not_reported_as_unknown(report):
    assert not [s for s in report["signals"] if s["label"].startswith("unknown frequency-hopping link")]


def test_unknown_train_dropped_where_another_receiver_explains_it():
    from spectrum_intel.core.emission import Emission
    from spectrum_intel.model import Box, Signal
    from spectrum_intel.receivers.digital_vtx.plugin import DigitalVtxDecoder

    def hop(fc, t0, train):
        s = Signal(bursts=[Box(t0, t0 + 0.9e-3, fc - 1e6, fc + 1e6, 20, 20, "receiver")], f0=fc - 1e6, f1=fc + 1e6)
        s.label, s.features["decoder"] = "unknown frequency-hopping link (2.0 MHz hops, 270.3 hops/s)", "digital_vtx"
        s.features["_emissions"] = [Emission("digital_vtx", "hop_train", t0 * 1e6, t0 * 1e6 + 900, (fc - 1e6) / 1e6,
                                             (fc + 1e6) / 1e6, fc / 1e6, 20, 0.5, features={"train_id": train})]
        return s
    a = [hop(2.42e9 + k * 10e6, 1e-3 + k * 3.7e-3, 600.0) for k in range(4)]
    b = [hop(2.47e9 + k * 3e6, 2e-3 + k * 3.7e-3, 2000.0) for k in range(3)]
    other = Signal(bursts=[Box(0, 0.034, 2.415e9, 2.435e9, 20, 20, "receiver")], f0=2.415e9, f1=2.435e9)
    other.label, other.features["decoder"] = "ExpressLRS", "rc_link"
    out = DigitalVtxDecoder()._drop_explained_unknown_hops(a + b + [other])
    assert other in out and all(s in out for s in b) and not any(s in out for s in a)     # 2 of 4 explained >= 30 %
    assert other.detection["explained_receiver_detections"][0]["decoder"] == "digital_vtx"
