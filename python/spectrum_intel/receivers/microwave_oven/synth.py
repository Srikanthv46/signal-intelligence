"""Synthetic microwave ovens and look-alikes for the tests (numpy only).

All signals are complex baseband at FS around the capture centre FC (2450 MHz), 2^21 samples, unit-variance noise.
"""
from __future__ import annotations

import numpy as np

FS = 61.44e6
FC = 2450e6
N = 1 << 21


def noise(rng, n=N):
    return ((rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)).astype(np.complex64)


def oven(mains_hz=50.0, f_mid=10e6, arch_hz=3e6, on_s=7e-3, snr_db=25.0, phase_s=4e-3, edge_s=0.6e-3,
         phase_noise_hz=150e3, seed=1, with_noise=True):
    """Half-wave magnetron: on for on_s in each mains period, frequency rising arch_hz and falling back (a sine arch
    on top of a slow drift), a random-walk phase (the magnetron's noisy line), wideband noise at switch-on / off."""
    rng = np.random.default_rng(seed)
    t = np.arange(N) / FS
    T = 1 / mains_hz
    ph = (t - phase_s) % T
    on = ph < on_s
    u = np.clip(ph / on_s, 0, 1)
    f = f_mid - arch_hz / 2 + arch_hz * np.sin(np.pi * u) + 0.4e6 * (u - 0.5)
    phi = 2 * np.pi * np.cumsum(f) / FS + np.cumsum(rng.standard_normal(N)) * (2 * np.pi * phase_noise_hz / FS) ** 0.5
    a = 10 ** (snr_db / 20)
    x = a * np.exp(1j * phi) * on
    edge = on & ((ph < edge_s) | (ph > on_s - edge_s))
    x = x + edge * (a / 4) * (rng.standard_normal(N) + 1j * rng.standard_normal(N))
    if with_noise:
        x = x + noise(rng)
    return x.astype(np.complex64)


def cw(f=5e6, snr_db=25.0, seed=2):
    rng = np.random.default_rng(seed)
    return (10 ** (snr_db / 20) * np.exp(2j * np.pi * f * np.arange(N) / FS) + noise(rng)).astype(np.complex64)


def gfsk_bursts(f=-12e6, burst_s=5e-3, period_s=20e-3, dev=250e3, snr_db=25.0, seed=3):
    """Fixed-channel GFSK bursts (Bluetooth BR / ESB-like): the peak dithers +-dev but does not move."""
    rng = np.random.default_rng(seed)
    t = np.arange(N) / FS
    bits = rng.integers(0, 2, N // 61 + 2) * 2 - 1
    sym = np.repeat(bits, 61)[:N]
    phi = 2 * np.pi * np.cumsum(f + dev * sym) / FS
    on = (t % period_s) < burst_s
    return (10 ** (snr_db / 20) * np.exp(1j * phi) * on + noise(rng)).astype(np.complex64)


def bt_hopper(snr_db=25.0, seed=4):
    """625 us slots on random 1 MHz channels (Bluetooth BR-like)."""
    rng = np.random.default_rng(seed)
    slot = int(625e-6 * FS)
    x = np.zeros(N, np.complex64)
    for k in range(N // slot):
        if rng.random() < 0.6:
            f = rng.integers(-28, 28) * 1e6
            n = int(0.4e-3 * FS)
            s = k * slot
            x[s:s + n] = 10 ** (snr_db / 20) * np.exp(2j * np.pi * f * np.arange(n) / FS + 1j * rng.random() * 6.28)
    return x + noise(rng)


def ofdm_bursts(snr_db=25.0, burst_s=4e-3, period_s=20e-3, seed=5):
    """20 MHz flat noise-like bursts (Wi-Fi OFDM A-MPDUs) on a 50 Hz-like schedule."""
    rng = np.random.default_rng(seed)
    t = np.arange(N) / FS
    on = (t % period_s) < burst_s
    w = noise(rng)
    W = np.fft.fft(w)
    fr = np.fft.fftfreq(N, 1 / FS)
    W[np.abs(fr - 8e6) > 9e6] = 0
    b = np.fft.ifft(W).astype(np.complex64)
    return (10 ** (snr_db / 20) * b * on + noise(rng)).astype(np.complex64)


def slow_sweep(rate_hz=50.0, span=40e6, snr_db=25.0, seed=6):
    """A continuous triangle sweep at 50 Hz: moves, but never switches off and spans far more than an oven."""
    rng = np.random.default_rng(seed)
    t = np.arange(N) / FS
    tri = 2 * np.abs((t * rate_hz) % 1 - 0.5)
    f = -span / 2 + span * tri
    return (10 ** (snr_db / 20) * np.exp(2j * np.pi * np.cumsum(f) / FS) + noise(rng)).astype(np.complex64)


def wifi_busy(f_mid=8e6, bw=18e6, snr_db=40.0, duty=0.5, seed=12):
    """Busy Wi-Fi channel: 20 MHz noise-like frames of random length (0.1-3 ms) at random times, ~duty on, much
    stronger than an oven (it takes the strongest bin of most frames)."""
    rng = np.random.default_rng(seed)
    on = np.zeros(N, bool)
    s = 0
    while s < N:
        n = int(rng.uniform(0.1e-3, 3e-3) * FS)
        on[s:s + n] = True
        s += n + int(rng.exponential(n * (1 - duty) / duty))
    w = noise(rng)
    W = np.fft.fft(w)
    fr = np.fft.fftfreq(N, 1 / FS)
    W[np.abs(fr - f_mid) > bw / 2] = 0
    return (10 ** (snr_db / 20) * np.fft.ifft(W).astype(np.complex64) * on).astype(np.complex64)
