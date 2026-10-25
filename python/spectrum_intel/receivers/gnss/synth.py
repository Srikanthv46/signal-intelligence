"""Synthetic GNSS skies (research file 02 section 10): satellites with C/N0, Doppler, code phase and their data
modulation, a receiver clock error eps (LO and sample clock from one oscillator), complex noise of unit variance.

    sky(fs, dur, fc, sats, eps_ppm, seed, noise, system="gps")
      system "gps" | "navic" | "beidou" | "glonass"; a satellite is {prn (GLONASS: channel k), cn0, doppler,
      code_phase (chips), [phase]}
"""
from __future__ import annotations

import numpy as np

from . import codes as C
from .codes import CHIPS, F_L1, RATE, ca_code


def _system(system: str, prn: int):
    """(chips +-1, chip rate, carrier Hz, data symbol s, NH chips or None)."""
    if system == "gps":
        return 1.0 - 2.0 * ca_code(prn).astype(np.float64), RATE, F_L1, 0.02, None
    if system == "navic":
        return 1.0 - 2.0 * C.navic_l5_code(prn).astype(np.float64), RATE, C.F_NAVIC_L5, 0.02, None
    if system == "beidou":
        geo = prn in C.B1I_GEO
        return (1.0 - 2.0 * C.b1i_code(prn).astype(np.float64), C.B1I_RATE, C.F_B1I, 0.002 if geo else 0.02,
                None if geo else 1.0 - 2.0 * np.array(C.B1I_NH, np.float64))
    if system == "glonass":
        return (1.0 - 2.0 * C.glonass_code().astype(np.float64), C.GLO_RATE, C.F_GLO_L1 + prn * C.GLO_STEP, 0.01,
                None)
    raise ValueError(system)


def sky(fs: float, dur: float, fc: float, sats: list[dict], eps_ppm: float = 0.0, seed: int = 0,
        noise: bool = True, system: str = "gps") -> np.ndarray:
    """Unit noise variance per sample: N0 = 1 / fs."""
    rng = np.random.default_rng(seed)
    n = int(dur * fs)
    eps = eps_ppm * 1e-6
    t = np.arange(n) / fs
    tt = t / (1 + eps)                                # true time of each sample (the sample clock runs fast)
    x = np.zeros(n, np.complex128)
    for s in sats:
        c, rate, f_c, sym, nh = _system(system, s["prn"])
        cp = s.get("code_phase", 0.0) + rate * (1 + s["doppler"] / f_c) * tt
        chips = c[np.floor(cp).astype(np.int64) % len(c)]
        bit0 = rng.uniform(0, sym)
        bits = rng.choice([-1.0, 1.0], int(dur / sym) + 3)
        d = bits[np.floor((tt + bit0) / sym).astype(np.int64)]
        if nh is not None:                            # D1: the NH chip changes every code period (1 ms)
            d = d * nh[(np.floor(cp / len(c)).astype(np.int64) + int(bit0 / 1e-3)) % len(nh)]
        a = np.sqrt(10 ** (s["cn0"] / 10) / fs)
        f_bb = (f_c + s["doppler"]) - fc * (1 + eps)      # true carrier minus the (fast) LO, in true Hz
        ph = 2 * np.pi * f_bb * tt + s.get("phase", rng.uniform(0, 6))
        x += a * d * chips * np.exp(1j * ph)
    if noise:
        x += np.sqrt(0.5) * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    return x.astype(np.complex64)


def ppd(fs: float, dur: float, centre_hz: float, span_hz: float, period_s: float, amp: float = 3.0,
        ripple: float = 0.0, seed: int = 0) -> np.ndarray:
    """A sawtooth swept tone (GNSS personal privacy device) of the given span and period around centre_hz
    (baseband), with an optional relative period ripple; unit noise added."""
    rng = np.random.default_rng(seed)
    n = int(dur * fs)
    t = np.arange(n) / fs
    per = period_s * (1 + ripple * np.sin(2 * np.pi * t / 1e-3))
    ph = np.cumsum(1 / (per * fs)) % 1.0
    f = centre_hz + span_hz * (ph - 0.5)
    x = amp * np.exp(1j * 2 * np.pi * np.cumsum(f) / fs)
    x += np.sqrt(0.5) * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    return x.astype(np.complex64)
