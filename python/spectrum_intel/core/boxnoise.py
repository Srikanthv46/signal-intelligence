"""Noise padding for box mode: a detection box surrounded by noise at the box's own level.

A detection box (analyze.analyze_box) holds a burst and little else. Receivers that measure a burst against the noise
just before and after it (FSK / LoRa / BLE: rc_link) need that noise; zeros would give a floor of 0. The box's floor
is taken from its own spectrum (the quiet bins inside its passband, which a box wider than its signal has), and the
padding is pseudo-noise at that level, band-limited to the passband. The generator is counter-based (splitmix64 +
Box-Muller), so the C++ library (core/boxnoise.cpp) produces the same samples.

    box_floor(x, fs, fc, lo, hi)                 -> noise power per sample (white over fs) inside the passband
    pseudo_normal(n, seed)                       -> n complex samples, unit variance (deterministic)
    noise_padded(x, fs, fc, lo, hi, n_pad, seed) -> (box with n_pad samples of band-limited noise at both ends, floor)
"""
from __future__ import annotations

import numpy as np

P20_EXP = 0.223                 # 20th percentile of an exponential(1) variable (a noise bin's |X|^2 / mean)
MIN_SNR_DB = 10.0               # a box its signal fills (no quiet bin): the floor is taken this far below its mean
SEED = 0x5EED_B0C5
_GOLDEN = np.uint64(0x9E3779B97F4A7C15)
_M1, _M2 = np.uint64(0xBF58476D1CE4E5B9), np.uint64(0x94D049BB133111EB)


def _splitmix64(k: np.ndarray, seed: int) -> np.ndarray:
    """splitmix64 of the counter values k (uint64): the output for state seed + (k + 1) * golden."""
    with np.errstate(over="ignore"):
        z = np.uint64(seed) + (k + np.uint64(1)) * _GOLDEN
        z = (z ^ (z >> np.uint64(30))) * _M1
        z = (z ^ (z >> np.uint64(27))) * _M2
        return z ^ (z >> np.uint64(31))


def pseudo_normal(n: int, seed: int = SEED) -> np.ndarray:
    """n complex Gaussian samples of unit variance: Box-Muller on two uniforms per sample, u in (0, 1]."""
    k = np.arange(2 * n, dtype=np.uint64)
    u = ((_splitmix64(k, seed) >> np.uint64(11)).astype(np.float64) + 1.0) * 2.0 ** -53
    u1, u2 = u[0::2], u[1::2]
    r = np.sqrt(-2.0 * np.log(u1)) * (1.0 / np.sqrt(2.0))
    th = 2.0 * np.pi * u2
    z = np.empty(n, np.complex128)
    z.real = r * np.cos(th)
    z.imag = r * np.sin(th)
    return z


def box_floor(x, fs: float, fc: float, lo: float, hi: float) -> float:
    """Noise power per sample (white over fs) of a box band-limited to [lo, hi]: the 20th percentile of its
    periodogram bins inside the passband (exponential statistics), at most MIN_SNR_DB below their mean."""
    x = np.asarray(x, np.complex128)
    n = len(x)
    if n == 0:
        return 0.0
    P = np.abs(np.fft.fft(x)) ** 2 / n
    f = np.fft.fftfreq(n, 1.0 / fs) + fc
    inb = (f >= lo) & (f <= hi)
    if np.count_nonzero(inb) < 8:
        inb = np.ones(n, bool)
    p = P[inb]
    return float(min(np.percentile(p, 20) / P20_EXP, np.mean(p) * 10 ** (-MIN_SNR_DB / 10)))


def _band_noise(n: int, fs: float, fc: float, lo: float, hi: float, power: float, seed: int) -> np.ndarray:
    z = pseudo_normal(n, seed)
    a = np.sqrt(power)
    w = np.empty(n, np.complex128)
    w.real = z.real * a
    w.imag = z.imag * a
    W = np.fft.fft(w)
    f = np.fft.fftfreq(n, 1.0 / fs) + fc
    W[(f < lo) | (f > hi)] = 0
    return np.fft.ifft(W)


def noise_padded(x, fs: float, fc: float, lo: float, hi: float, n_pad: int, seed: int = SEED):
    """(the box with n_pad samples of noise at its floor, band-limited to [lo, hi], before and after it; floor)."""
    x = np.asarray(x, np.complex64)
    p = box_floor(x, fs, fc, lo, hi)
    if n_pad <= 0:
        return x, p
    a = _band_noise(n_pad, fs, fc, lo, hi, p, seed)
    b = _band_noise(n_pad, fs, fc, lo, hi, p, seed + 1)
    return np.concatenate([a, x, b]).astype(np.complex64), p
