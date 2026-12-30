"""Ground truth, independent of the library (bench 2026-12-23): energy bursts on the ExpressLRS 2.4 GHz channel raster.

    python bursts.py <capture dir or .sigmf-data> [...]   -> one line per burst

Each capture: ci16 SigMF, 61.44 MSps. STFT (nfft 128, no overlap: 2.08 us x 480 kHz); per ELRS channel (2400.4 + k MHz,
k = 0..79) the power of the two bins nearest its centre; noise = per-channel median; a burst = >= 8 frames (17 us)
above 4x the noise (6 dB), gaps < 3 frames bridged. Per burst: channel, start / end (us), mean power over noise (dB),
instantaneous-frequency spread (chirp vs FSK test) and the chirp period from the sawtooth of the inst. frequency.
"""
import glob
import json
import os
import sys

import numpy as np

FS = 61.44e6
FC = 2440e6
NFFT = 128
CH0, CHSP, NCH = 2400.4e6, 1e6, 80


def load(path):
    if os.path.isdir(path):
        path = glob.glob(os.path.join(path, "*.sigmf-data"))[0]
    raw = np.fromfile(path, np.int16).astype(np.float32)
    return (raw[0::2] + 1j * raw[1::2]).astype(np.complex64) / 2048.0, path


def channel_power(x):
    n = len(x) // NFFT
    S = np.fft.fftshift(np.fft.fft(x[:n * NFFT].reshape(n, NFFT), axis=1), axes=1)
    P = (S.real ** 2 + S.imag ** 2)
    fb = (np.arange(NFFT) - NFFT // 2) * FS / NFFT + FC
    chans = {}
    for k in range(NCH):
        f = CH0 + k * CHSP
        if abs(f - FC) > FS / 2 - 0.8e6:
            continue
        i = np.argsort(np.abs(fb - f))[:2]
        chans[k] = P[:, i].sum(1)
    return chans


def runs(mask, min_len=8, bridge=3):
    m = mask.astype(np.int8)
    d = np.diff(np.r_[0, m, 0])
    s, e = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    out = []
    for a, b in zip(s, e):
        if out and a - out[-1][1] <= bridge:
            out[-1][1] = b
        else:
            out.append([a, b])
    return [(a, b) for a, b in out if b - a >= min_len]


def inst_freq_stats(x, k, a, b):
    """Mix the channel to DC, low-pass (+-700 kHz box over 44 samples) and decimate x16; inst. frequency in kHz."""
    f = CH0 + k * CHSP - FC
    s0, s1 = a * NFFT, b * NFFT
    seg = x[s0:s1] * np.exp(-2j * np.pi * f / FS * np.arange(s0, s1))
    h = np.ones(44) / 44
    y = np.convolve(seg, h, "same")[::16]
    ifr = np.angle(y[1:] * np.conj(y[:-1])) * FS / 16 / (2 * np.pi) / 1e3
    # chirp period: autocorrelation of the inst. freq over the first 60 % of the burst (preamble)
    v = ifr[: max(16, int(0.6 * len(ifr)))] - np.median(ifr)
    ac = np.correlate(v, v, "full")[len(v) - 1:]
    ac /= ac[0] + 1e-12
    lag = None
    if len(ac) > 20:
        j = 8 + int(np.argmax(ac[8:len(ac) // 2])) if len(ac) // 2 > 9 else None
        if j is not None and ac[j] > 0.5:
            lag = j * 16 / FS * 1e6
    return float(np.percentile(ifr, 95) - np.percentile(ifr, 5)), lag


def bursts(x):
    chans = channel_power(x)
    out = []
    for k, p in chans.items():
        nf = np.median(p)
        for a, b in runs(p > 4 * nf):
            snr = 10 * np.log10(np.mean(p[a:b]) / nf)
            spread, per = inst_freq_stats(x, k, a, b)
            out.append(dict(ch=k, f_mhz=round((CH0 + k * CHSP) / 1e6, 1), t0_us=round(a * NFFT / FS * 1e6, 1),
                            dur_us=round((b - a) * NFFT / FS * 1e6, 1), snr_db=round(float(snr), 1),
                            if_spread_khz=round(spread), chirp_period_us=None if per is None else round(per, 1)))
    out.sort(key=lambda d: d["t0_us"])
    return out


if __name__ == "__main__":
    for p in sys.argv[1:]:
        x, path = load(p)
        bs = bursts(x)
        print(os.path.basename(path), len(bs))
        for b in bs:
            print("  " + json.dumps(b))
