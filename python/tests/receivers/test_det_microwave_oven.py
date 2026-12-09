#!/usr/bin/env python3
"""
test_det_microwave_oven.py -- the microwave-oven detector on synthetic ovens and look-alikes, and on the bench capture
of a real oven (testdata/live/LIVE_MICROWAVE_OVEN_2469MHz). Also collected by pytest.

  python test_det_microwave_oven.py      prints one line per case with the bursts found and the run time
"""
from __future__ import annotations

import os
import time

import numpy as np
import pytest

from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.microwave_oven import detect
from spectrum_intel.receivers.microwave_oven import synth as S
from _data import DATA

LIVE = os.path.join(DATA, "live", "LIVE_MICROWAVE_OVEN_2469MHz", "LIVE_MICROWAVE_OVEN_2469MHz.sigmf-meta")

# name, generator, expected mains_gated, expected mains_hz (None = not named)
POSITIVES = [
    ("50 Hz oven, 3 MHz arch", lambda: S.oven(), True, 50.0),
    ("50 Hz oven, weak (15 dB)", lambda: S.oven(snr_db=15, seed=7), True, 50.0),
    ("50 Hz oven, 6 MHz arch at -20 MHz", lambda: S.oven(f_mid=-20e6, arch_hz=6e6, seed=8), True, 50.0),
    ("60 Hz oven, 6 ms on", lambda: S.oven(mains_hz=60.0, on_s=6e-3, phase_s=2e-3, seed=9), True, 60.0),
    ("50 Hz oven over Bluetooth hops", lambda: S.oven(seed=10) + S.bt_hopper(snr_db=15) - S.noise(
        np.random.default_rng(11)), True, 50.0),
    # a weak oven (~22 dB per bin) while a busy Wi-Fi channel (~41 dB per bin) holds the strongest bin of many frames
    ("weak 50 Hz oven beside busy Wi-Fi", lambda: S.oven(f_mid=-15e6, snr_db=0, seed=21) + S.wifi_busy(duty=0.3,
        seed=30), True, 50.0),
    ("weak 50 Hz oven next to busy Wi-Fi (3 MHz gap)", lambda: S.oven(f_mid=-4e6, snr_db=0, seed=22) + S.wifi_busy(
        duty=0.3, seed=31), True, 50.0),
]
NEGATIVES = [
    ("noise", lambda: S.noise(np.random.default_rng(1))),
    ("CW tone", S.cw),
    ("fixed-channel GFSK bursts 5 ms every 20 ms", S.gfsk_bursts),
    ("Bluetooth-like hopper", S.bt_hopper),
    ("Wi-Fi-like OFDM bursts 4 ms every 20 ms", S.ofdm_bursts),
    ("continuous 50 Hz triangle sweep 40 MHz", S.slow_sweep),
    ("busy Wi-Fi with Bluetooth hops", lambda: S.wifi_busy(duty=0.3) + S.bt_hopper()),
]


def run(x, fc=S.FC):
    t = time.time()
    em = detect(x, S.FS, fc)
    return em, time.time() - t


@pytest.mark.parametrize("name,gen,gated,hz", POSITIVES, ids=[p[0] for p in POSITIVES])
def test_positive(name, gen, gated, hz):
    em, _ = run(gen())
    assert em, name
    F = em[0].features
    assert F["mains_gated"] == gated
    assert F["mains_hz"] == hz
    assert all(e.label == "microwave_oven" for e in em)
    full = [e for e in em if not e.features["cut_by_block_edge"]]
    assert full and all(4.5 <= e.features["on_ms"] <= 9.5 for e in full), [e.features["on_ms"] for e in full]
    assert all(e.features["shape"] in ("rise-fall", "rising", "falling") for e in em)


@pytest.mark.parametrize("name,gen", NEGATIVES, ids=[n[0] for n in NEGATIVES])
def test_negative(name, gen):
    em, _ = run(gen())
    assert not em, (name, [(e.start_us, e.features) for e in em])


def test_outside_band():
    """The same oven tuned 200 MHz away (no 2400-2500 MHz bins): nothing."""
    em, _ = run(S.oven(), fc=2.70e9)
    assert not em


@pytest.mark.skipif(not os.path.exists(LIVE), reason="testdata/live/LIVE_MICROWAVE_OVEN_2469MHz not present")
def test_live_oven():
    x, fs, fc, _ = load_capture(LIVE)
    em = detect(x, fs, fc)
    assert len(em) == 2
    F = em[0].features
    assert F["mains_gated"] and F["mains_hz"] == 50.0
    assert all(2455e6 <= e.center_mhz * 1e6 <= 2468e6 for e in em)


if __name__ == "__main__":
    for name, gen, *_ in POSITIVES + [(n, g) for n, g in NEGATIVES]:
        em, dt = run(gen())
        F = em[0].features if em else {}
        print(f"{name:48s} {len(em)} burst(s) gated={F.get('mains_gated')} mains={F.get('mains_hz')} "
              f"on={[e.features['on_ms'] for e in em]} {dt * 1e3:.0f} ms")
    if os.path.exists(LIVE):
        x, fs, fc, _ = load_capture(LIVE)
        em = detect(x, fs, fc)
        print("live", [(round(e.start_us / 1e3, 2), e.features["on_ms"], e.features["mains_hz"]) for e in em])
