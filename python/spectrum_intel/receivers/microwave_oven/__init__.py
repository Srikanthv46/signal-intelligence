"""Microwave-oven receiver (2400-2500 MHz).

    detect(x, fs, fc, spec=None) -> list[Emission]      family / label "microwave_oven", one per burst
    measure(P, f, dt, fs, fc) -> (bursts, diagnostics)   the detector's internals (tests, bench)
    synth                                                synthetic ovens and look-alikes (tests)

Depends on spectrum_intel.core only. See README.md.
"""
from .detector import detect, measure  # noqa: F401
