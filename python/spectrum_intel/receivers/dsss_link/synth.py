"""Synthetic single-carrier PSK / DSSS links and look-alikes for the dsss_link tests (research, PLAN I1).

Every generator returns complex64 baseband at FS covering the whole block (or bursts), one emission centred at f_off.
Depends on numpy only.
"""
from __future__ import annotations

import numpy as np

FS = 61.44e6
N = 2 ** 20


def noise(rng, n=N):
    return (rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)


def rrc(alpha, sps, span=8):
    """Root-raised-cosine taps, unit energy, sps samples per symbol (float allowed)."""
    t = np.arange(-span * sps, span * sps + 1) / sps
    h = np.empty_like(t)
    for i, x in enumerate(t):
        if abs(x) < 1e-9:
            h[i] = 1 - alpha + 4 * alpha / np.pi
        elif alpha > 0 and abs(abs(x) - 1 / (4 * alpha)) < 1e-9:
            h[i] = alpha / np.sqrt(2) * ((1 + 2 / np.pi) * np.sin(np.pi / (4 * alpha))
                                         + (1 - 2 / np.pi) * np.cos(np.pi / (4 * alpha)))
        else:
            h[i] = (np.sin(np.pi * x * (1 - alpha)) + 4 * alpha * x * np.cos(np.pi * x * (1 + alpha))) / \
                (np.pi * x * (1 - (4 * alpha * x) ** 2))
    return h / np.sqrt(np.sum(h ** 2))


def _symbols(rng, n, mod):
    if mod == "bpsk":
        return rng.choice([-1.0, 1.0], n).astype(complex)
    if mod == "qpsk":
        return (rng.choice([-1.0, 1.0], n) + 1j * rng.choice([-1.0, 1.0], n)) / np.sqrt(2)
    if mod == "qam16":
        lv = np.array([-3.0, -1.0, 1.0, 3.0])
        return (rng.choice(lv, n) + 1j * rng.choice(lv, n)) / np.sqrt(10)
    raise ValueError(mod)


def psk(rate=5e6, mod="bpsk", shape="rrc", alpha=0.35, snr_db=15.0, f_off=7e6, seed=1, n=N, on=None):
    """Single-carrier PSK / DSSS chips at `rate` (chips/s): rectangular or RRC pulses, `snr_db` in the occupied band,
    a carrier offset f_off from the block centre; `on` = optional boolean burst mask."""
    rng = np.random.default_rng(seed)
    sps = FS / rate
    k = int(np.ceil(n / sps)) + 32
    sym = _symbols(rng, k, mod)
    if shape == "rect":
        idx = np.minimum((np.arange(n) / sps).astype(int), k - 1)
        s = sym[idx]
        occ = 2 * rate                                       # main lobe, null to null
    else:
        up = np.zeros(int(np.ceil(k * sps)) + 1, complex)
        up[(np.arange(k) * sps).astype(int)] = sym
        s = np.convolve(up, rrc(alpha, sps), mode="same")[:n]
        occ = (1 + alpha) * rate
    s = s / np.sqrt(np.mean(np.abs(s) ** 2))
    t = np.arange(n) / FS
    s = s * np.exp(2j * np.pi * f_off * t)
    if on is not None:
        s = s * on
    a = np.sqrt(10 ** (snr_db / 10) * occ / FS)              # in-band SNR over the occupied width
    return (a * s + noise(rng, n)).astype(np.complex64)


def burst_mask(on_s, period_s, n=N, t0=0.3e-3):
    t = np.arange(n) / FS
    return ((t - t0) % period_s < on_s) & (t >= t0)


def _fm(f, n):
    return np.exp(2j * np.pi * np.cumsum(f) / FS)[:n]


def gfsk(rate=1e6, h=0.5, snr_db=20.0, f_off=-9e6, seed=2, n=N):
    """BLE-like GFSK (BT 0.5): constant envelope, two x^2 lines."""
    rng = np.random.default_rng(seed)
    sps = int(round(FS / rate))
    bits = rng.choice([-1.0, 1.0], n // sps + 2).repeat(sps)[:n]
    g = np.exp(-0.5 * (np.arange(-2 * sps, 2 * sps + 1) / (sps * 0.36)) ** 2)
    f = np.convolve(bits, g / g.sum(), mode="same") * h * rate / 2 + f_off
    a = np.sqrt(10 ** (snr_db / 10) * 1.5 * rate / FS)
    return (a * _fm(f, n) + noise(rng, n)).astype(np.complex64)


def msk(rate=2e6, snr_db=20.0, f_off=4e6, seed=3, n=N):
    """802.15.4-like O-QPSK half-sine = MSK at the chip rate: constant envelope."""
    rng = np.random.default_rng(seed)
    sps = FS / rate
    bits = rng.choice([-1.0, 1.0], int(n / sps) + 2)
    f = bits[(np.arange(n) / sps).astype(int)] * rate / 4 + f_off
    a = np.sqrt(10 ** (snr_db / 10) * 1.5 * rate / FS)
    return (a * _fm(f, n) + noise(rng, n)).astype(np.complex64)


def ofdm(bw=10e6, scs=15e3, snr_db=15.0, f_off=-5e6, seed=4, n=N):
    """CP-OFDM-like (random QPSK subcarriers, CP 1/14): no chip line, no carrier line."""
    rng = np.random.default_rng(seed)
    nfft = int(round(FS / scs))
    used = int(bw / scs)
    cp = nfft // 14
    out = []
    while sum(len(o) for o in out) < n:
        X = np.zeros(nfft, complex)
        k = np.arange(-used // 2, used // 2 + 1)
        k = k[k != 0]
        X[k % nfft] = (rng.choice([-1, 1], len(k)) + 1j * rng.choice([-1, 1], len(k))) / np.sqrt(2)
        sym = np.fft.ifft(X) * np.sqrt(nfft)
        out.append(np.r_[sym[-cp:], sym])
    s = np.concatenate(out)[:n]
    s = s / np.sqrt(np.mean(np.abs(s) ** 2)) * np.exp(2j * np.pi * f_off * np.arange(n) / FS)
    a = np.sqrt(10 ** (snr_db / 10) * bw / FS)
    return (a * s + noise(rng, n)).astype(np.complex64)


def band_noise(bw=8e6, snr_db=15.0, f_off=10e6, seed=5, n=N):
    """band-limited Gaussian noise (barrage-jammer-like)."""
    rng = np.random.default_rng(seed)
    X = np.fft.fft(noise(rng, n))
    f = np.fft.fftfreq(n, 1 / FS)
    X[np.abs(f - f_off) > bw / 2] = 0
    s = np.fft.ifft(X)
    s /= np.sqrt(np.mean(np.abs(s) ** 2))
    a = np.sqrt(10 ** (snr_db / 10) * bw / FS)
    return (a * s + noise(rng, n)).astype(np.complex64)


def ook_ppm(snr_db=20.0, f_off=-3e6, seed=6, n=N):
    """ADS-B-like pulse-position bursts (1 us bits, 120 us squitters every 1 ms): OOK, not PSK."""
    rng = np.random.default_rng(seed)
    s = np.zeros(n, complex)
    half = int(0.5e-6 * FS)
    for t0 in np.arange(0.2e-3, n / FS - 0.2e-3, 1e-3):
        a = int(t0 * FS)
        for b in range(112):
            p = a + int((8 + b) * 1e-6 * FS) + (half if rng.random() < 0.5 else 0)
            s[p:p + half] = 1.0
    s *= np.exp(2j * np.pi * f_off * np.arange(n) / FS)
    amp = np.sqrt(10 ** (snr_db / 10) * 2e6 / FS)
    return (amp / np.sqrt(0.5) * s + noise(rng, n)).astype(np.complex64)
