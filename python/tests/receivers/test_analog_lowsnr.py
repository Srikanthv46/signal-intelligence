#!/usr/bin/env python3
"""analog_vtx below the FM threshold and its speed work (research/lowsnr, 2026-12-23).

  * the harmonic line-rate search (grid_line_rate: per-block harmonics, phase-rotated per hypothesis) finds the line
    rate of a synthetic sync-band envelope to the fold version's ~0.3 ppm quantisation;
  * a -10 dB PAL VTX is one emitter: the scan peak on its back porch (+5 us, score 11) is a piece of it, not a
    second VTX (it had been reported twice);
  * the Scanner folds every hypothesis once: best() with a column mask == folding again.

Usage: pytest -q tests/receivers/test_analog_lowsnr.py
"""
from __future__ import annotations

import numpy as np

from spectrum_intel.receivers.analog_vtx import detector as D
from spectrum_intel.receivers.analog_vtx import synth

FS = 61.44e6
N = 2 ** 21


def _vtx(seed, std, snr, ppm, off):
    rng = np.random.default_rng(seed)
    s = synth.synth_vtx(N, FS, off, std, 7e6, ppm, rng=rng).astype(np.complex64)
    nb = np.mean(np.abs(s) ** 2) / 10 ** (snr / 10) * FS / 30e6
    return (s + (rng.standard_normal(N) + 1j * rng.standard_normal(N)).astype(np.complex64)
            * np.float32(np.sqrt(nb / 2))).astype(np.complex64)


def test_harmonic_grid_line_rate():
    efs = 7.68e6
    n = int(0.0325 * efs)
    rng = np.random.default_rng(1)
    t = np.arange(n) / efs
    for nom, ppm in ((15625.0, 37.3), (15734.264, -81.6)):
        r = nom * (1 + ppm * 1e-6)
        ph = np.mod(t * r + 0.3, 1.0)
        e = np.where(ph < 4.7e-6 * r, 4.0, 1.0) + rng.exponential(size=n) * 2.0   # sync pulse at ~-3 dB per sample
        got = (D.grid_line_rate(e, efs, nom) / nom - 1) * 1e6
        assert abs(got - ppm) < 0.5, (ppm, got)


def test_weak_pal_back_porch_is_not_a_second_vtx():
    # the case of the 2026-12-23 sweep: PAL at -10 dB, 77.5 ppm, scan peak at +5 us with score 11
    rng = np.random.default_rng(110)
    ppm = rng.uniform(-90, 90)
    s = synth.synth_vtx(N, FS, rng.uniform(-15e6, 15e6), "pal", rng.uniform(4e6, 10e6), ppm, rng=rng).astype(np.complex64)
    nb = np.mean(np.abs(s) ** 2) / 10 ** (-10 / 10) * FS / 30e6
    x = (s + (rng.standard_normal(N) + 1j * rng.standard_normal(N)).astype(np.complex64)
         * np.float32(np.sqrt(nb / 2))).astype(np.complex64)
    em = D.detect(x, FS, 5.8e9)
    assert len(em) == 1 and em[0].label == "pal", [(e.label, e.features["score"]) for e in em]
    assert abs(em[0].features["line_rate_ppm"] - ppm) < 4


def test_scanner_best_equals_fresh_scan():
    x = _vtx(5, "ntsc", -6, -20.0, 4e6)
    q, P, t, f = D.tf_power(x, FS)
    sc = D.Scanner(q, t, f)
    mask = np.zeros(len(f), bool)
    mask[20:30] = True
    for m in (None, mask):
        a, b = sc.best(m), D.scan(q, t, f, m)
        assert (a["score"], a["std"], a["ppm"], a["b0"], a["k0"]) == (b["score"], b["std"], b["ppm"], b["b0"], b["k0"])
        assert np.array_equal(a["zb"], b["zb"])
