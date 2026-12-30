"""Mode S low-SNR demodulator (modes.demod_lowsnr): synthetic DF17 frames (real hexes from the live capture)
at a pulse SNR of 9 dB in 2 MHz are mostly decoded, with syndrome repairs, and noise alone gives no frame."""
import json
from pathlib import Path

import numpy as np

from spectrum_intel.receivers.adsb import modes

D = Path(__file__).resolve().parents[2] / "testdata/adsb"
SPU = modes.SPU


def _wave(h):
    bits = [int(c) for c in bin(int(h, 16))[2:].zfill(len(h) * 4)]
    s = np.zeros((8 + len(bits)) * SPU)
    for t in (0, 1, 3.5, 4.5):
        s[int(t * SPU):int(t * SPU) + 4] = 1
    for i, b in enumerate(bits):
        o = (8 + i) * SPU + (0 if b else 4)
        s[o:o + 4] = 1
    return s


def _block(snr_db, rng, n=1 << 19, cfo=0.0):
    hexes = [m["hex"] for m in json.load(open(D / "real_live_frames.json")) if m["df"] in (17, 18)][:20]
    x = np.zeros(n, complex)
    sent, p, k = [], 1000, 0
    while p + 130 * SPU < n:
        w = _wave(hexes[k % len(hexes)])
        x[p:p + len(w)] += w * np.exp(1j * (rng.uniform(0, 2 * np.pi) + 2 * np.pi * cfo / modes.FS * np.arange(len(w))))
        sent.append(hexes[k % len(hexes)])
        p += len(w) + 30000 + int(rng.integers(0, 64))
        k += 1
    nvar = 4 * 10 ** (-snr_db / 10)                       # pulse power 1 over the noise in 2 MHz
    y = x + np.sqrt(nvar / 2) * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    Y = np.fft.fft(y)
    Y[np.abs(np.fft.fftfreq(n, 1 / modes.FS)) > 2e6] = 0     # the +-2 MHz channeliser slice
    return np.fft.ifft(Y).astype(np.complex64), sent


def test_weak_frames_decoded_with_repair():
    rng = np.random.default_rng(5)
    y, sent = _block(9.0, rng)
    got = modes.demod_lowsnr(y)
    assert all(m["hex"] in sent for m in got)                 # nothing wrong
    assert len(got) >= 0.6 * len(sent)
    assert any(m["corrected_bits"] for m in got)
    old = modes.demod(np.abs(y), 6 * float(np.median(np.abs(y))) * SPU)
    assert len(got) > len(old)


def test_strong_frames_exact():
    rng = np.random.default_rng(6)
    y, sent = _block(20.0, rng, cfo=200e3)
    got = modes.demod_lowsnr(y)
    assert len(got) == len(sent) and all(m["hex"] in sent for m in got)


def test_noise_only_no_frames():
    rng = np.random.default_rng(7)
    for _ in range(3):
        n = 1 << 20
        y = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        Y = np.fft.fft(y)
        Y[np.abs(np.fft.fftfreq(n, 1 / modes.FS)) > 2e6] = 0
        assert modes.demod_lowsnr(np.fft.ifft(Y).astype(np.complex64)) == []
