"""GSM uplink normal bursts (bench 2026-12-08, testdata/live/LIVE_ELRS_DUAL150_915MHz): a mobile on a traffic or
signalling channel sends one 577 us normal burst per 4.615 ms TDMA frame. Its middle holds one of the 8 training
sequences (3GPP TS 45.002 §5.2.3, set 1); the network gives a mobile the TSC equal to the serving cell's BCC on the
BCCH-related channels. The burst is identified by coherent correlation with each GMSK-modulated training sequence over
a carrier-offset grid: the strongest TSC must clearly beat the other seven. (A differential detector at one sample per
symbol fails on strong bursts: 21/26 bits at 37 dB SNR on the bench, while the coherent match reached 0.98.)
The payload (interleaved, usually A5-ciphered TCH / SDCCH) is not decoded."""
from __future__ import annotations

import numpy as np

from .sch import OFS, SPS

# training sequence codes 0-7 (TS 45.002 Table 5.2.3a, TSC set 1), 26 bits
TSC = np.array([[0, 0, 1, 0, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 1, 1, 1],
                [0, 0, 1, 0, 1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 0, 0, 0, 1, 0, 1, 1, 0, 1, 1, 1],
                [0, 1, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 0, 1, 0, 0, 1, 0, 0, 0, 0, 1, 1, 1, 0],
                [0, 1, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1, 0],
                [0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1],
                [0, 1, 0, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 0],
                [1, 0, 1, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 1],
                [1, 1, 1, 0, 1, 1, 1, 1, 0, 0, 0, 1, 0, 0, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 0, 0]], np.uint8)
TDMA_FRAME_S = 120e-3 / 26                # 4.615 ms
BURST_S = 156.25 / (1625e3 / 6)           # 577 us
CORR_MIN = 0.80                           # normalised correlation of the winning TSC
MARGIN_MIN = 0.06                         # ... over the best of the other seven (TSC 2 vs 3: ~0.83 at 8 dB)
CFO_STEP = 1.5e3


def ul_arfcn(f_hz: float):
    """(ARFCN, carrier Hz, paired downlink Hz) of the GSM uplink channel nearest f_hz, or None outside the bands:
    P-GSM 890.2-914.8 (1-124), E-GSM 880.2-890.0 (975-1023, 0), DCS 1800 1710.2-1784.8 (512-885)."""
    f = f_hz / 1e6
    if 880.1 <= f < 890.1:
        n = int(round((f - 890.0) / 0.2))
        return (n % 1024 if n < 0 else 0), 890e6 + 0.2e6 * n, 935e6 + 0.2e6 * n
    if 890.1 <= f <= 914.9:
        n = int(round((f - 890.0) / 0.2))
        return n, 890e6 + 0.2e6 * n, 935e6 + 0.2e6 * n
    if 1710.1 <= f <= 1784.9:
        n = int(round((f - 1710.2) / 0.2))
        return 512 + n, 1710.2e6 + 0.2e6 * n, 1805.2e6 + 0.2e6 * n
    return None


def gmsk(bits, sps=SPS, bt=0.3) -> np.ndarray:
    """GSM GMSK baseband of a bit run (differential encoding inside the run; BT 0.3, h 0.5), unit amplitude, complex128."""
    b = np.asarray(bits, np.uint8)
    d = np.r_[b[0], b[1:] ^ b[:-1]]
    a = 1.0 - 2.0 * d
    t = np.arange(-2 * sps, 2 * sps + 1) / sps
    s = np.sqrt(np.log(2)) / (2 * np.pi * bt)
    g = np.exp(-t ** 2 / (2 * s ** 2))
    g /= g.sum()
    return np.exp(1j * np.cumsum(np.convolve(np.repeat(a, sps), g, "same")) * np.pi / 2 / sps)


# references: bits 1..25 of each TSC (the first differential bit depends on the data bit before it)
_REFS = [gmsk(TSC[k][1:]) for k in range(8)]


def tsc_match(y: np.ndarray, ofs: float, t_center_s: float, span_s: float, cfo_max_hz: float) -> dict | None:
    """Best training sequence in y (complex baseband at ofs = 4 samples/symbol, channel-centred) for a burst
    centred near t_center_s: coherent correlation, lags within +-span_s, carrier offsets within +-cfo_max_hz.
    Returns dict(tsc, corr, runner_up, t_s (TSC centre), cfo_hz) or None (window outside y)."""
    L = len(_REFS[0])
    c = int(round(t_center_s * ofs))
    h = int(round(span_s * ofs)) + L
    i0, i1 = max(0, c - h), min(len(y), c + h)
    seg = y[i0:i1].astype(np.complex128)                                  # float64 throughout (C++ parity)
    if len(seg) < 2 * L:
        return None
    n = len(seg)
    nfft = 1 << int(np.ceil(np.log2(n + L)))
    R = np.conj(np.fft.fft(np.array(_REFS), nfft, axis=1))                 # 8 x nfft
    en = np.sqrt(np.convolve(np.abs(seg) ** 2, np.ones(L), "valid") * L) + 1e-20
    nn = np.arange(n)
    grid = np.arange(-cfo_max_hz, cfo_max_hz + 1.0, CFO_STEP) if cfo_max_hz > 0 else np.zeros(1)
    best = np.zeros(8)
    arg = [(0, 0.0)] * 8
    for df in grid:
        z = seg * np.exp(-2j * np.pi * df * nn / ofs)
        cc = np.abs(np.fft.ifft(np.fft.fft(z, nfft)[None, :] * R, axis=1))[:, :n - L + 1] / en[None, :]
        j = np.argmax(cc, axis=1)
        v = cc[np.arange(8), j]
        for k in np.flatnonzero(v > best):
            best[k], arg[k] = v[k], (int(j[k]), float(df))
    k = int(np.argmax(best))
    j, df = arg[k]
    return dict(tsc=k, corr=float(best[k]), runner_up=float(np.max(np.delete(best, k))),
                t_s=(i0 + j + L / 2) / ofs, cfo_hz=df)


def burst_passes(m: dict | None) -> bool:
    return m is not None and m["corr"] >= CORR_MIN and m["corr"] - m["runner_up"] >= MARGIN_MIN


__all__ = ["TSC", "TDMA_FRAME_S", "BURST_S", "OFS", "SPS", "ul_arfcn", "gmsk", "tsc_match", "burst_passes"]
