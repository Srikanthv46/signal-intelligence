#!/usr/bin/env python3
"""Bench: the fixed comb-2 preamble of the 10.94 kHz CP-OFDM link at 2425.5 MHz (DJI Lightbridge, Phantom; user
ground truth) -- instances, alignment, template, and a search for it in another capture.

    .venv/bin/python bench/ofdm_2427_20260130/preamble.py extract <sigmf-meta> [f_link_MHz]
    .venv/bin/python bench/ofdm_2427_20260130/preamble.py search  <sigmf-meta> <f_guess_MHz> [span_kHz]

extract: mix to the link, resample to 11.2 MS/s (1024-FFT), find every symbol whose energy is on even subcarriers
only (comb-2: two identical 512-sample halves; the half-lag correlation peaks at its start), its carrier offset;
phase-aligned mean of the instances -> template (1024 samples: the preamble has no cyclic prefix, its CP slot is the
burst's power ramp), printed with the instance-vs-template correlations.
search: coherent |ncc| sqrt(L) of the template over every start and a carrier grid (+-span) around f_guess.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import resample_poly

N, CP, FS2 = 1024, 128, 11.2e6
L = N + CP
LT = N                                     # the preamble: one 1024-sample symbol, no cyclic prefix
OCC = np.r_[-432:0, 1:433]                 # used subcarriers (DC null)


def load(meta):
    m = json.loads(Path(meta).read_text())
    g = m["global"]
    fs, fc = g["core:sample_rate"], m["captures"][0]["core:frequency"]
    dt = {"cf32_le": np.complex64, "ci16_le": np.int16}[g["core:datatype"]]
    raw = np.fromfile(str(meta).replace(".sigmf-meta", ".sigmf-data"), dtype=dt)
    x = raw.astype(np.complex64) if dt is np.complex64 else (raw[0::2] + 1j * raw[1::2]).astype(np.complex64)
    return x, fs, fc


def to_link(x, fs, fc, fl):
    n = np.arange(len(x))
    y = x * np.exp(-2j * np.pi * (fl - fc) / fs * n).astype(np.complex64)
    if abs(fs - 61.44e6) < 1:
        return resample_poly(y, 35, 192).astype(np.complex64)
    from math import gcd
    a, b = int(FS2 / 1e3), int(fs / 1e3)
    g = gcd(a, b)
    return resample_poly(y, a // g, b // g).astype(np.complex64)


def comb2_symbols(y):
    """starts (samples at 11.2 MS/s) and CFOs of the comb-2 (even-carrier) symbols: a 1024-sample symbol is two
    identical 512-sample halves, so the half-lag correlation over 512 samples peaks (Schmidl-Cox) at its start; its
    phase gives the carrier offset (unambiguous within +-10.9 kHz)."""
    from scipy.signal import find_peaks
    H = N // 2
    c = y[:-H] * np.conj(y[H:])
    cs = np.concatenate(([0], np.cumsum(c)))
    e = np.concatenate(([0], np.cumsum(np.abs(y.astype(np.complex128)) ** 2)))
    n = len(y) - N
    M = cs[H:H + n] - cs[:n]
    r = np.abs(M) / (0.5 * (e[N:N + n] - e[:n]) + 1e-30)
    out = []
    for j in find_peaks(r, height=0.6, distance=N)[0]:
        cfo = -np.angle(M[j]) / (2 * np.pi * H / FS2)
        S = np.fft.fft(y[j:j + N] * np.exp(-2j * np.pi * cfo / FS2 * np.arange(N)))
        p = np.abs(S[OCC % N]) ** 2
        ev = p[OCC % 2 == 0].sum() / p.sum()
        if ev > 0.85:
            out.append((int(j), cfo, float(r[j]), float(ev)))
    return out


def extract(meta, fl, cfo0=-4.15e3, tol=1.5e3):
    x, fs, fc = load(meta)
    y = to_link(x, fs, fc, fl)
    allc = comb2_symbols(y)
    # the link's own transmitter: its carrier offset (-4.15 kHz in every burst); the capture also holds a weaker
    # 512-periodic signal at +6.4 / +7.5 kHz (not the link: other bursts, other sequence) -- listed, not used
    syms = [s for s in allc if abs(s[1] - cfo0) < tol]
    others = [s for s in allc if abs(s[1] - cfo0) >= tol]
    print(f"{len(allc)} comb-2 symbols, {len(syms)} at the link's carrier offset:")
    inst = []
    for j, cfo, r, ev in syms:
        s = y[j:j + LT] * np.exp(-2j * np.pi * cfo / FS2 * np.arange(LT))
        inst.append(s / np.linalg.norm(s))
        print(f"  start {j / FS2 * 1e3:9.4f} ms (sample {j}), CFO {cfo:+.0f} Hz, CP corr {r:.2f}, even share {ev:.3f}")
    # the half-lag metric has a plateau: align every instance to the first by cross-correlation (+-96 samples, CFO
    # residual +-300 Hz), then the start is where the 512-periodic span begins (power ramp of the CP slot before it)
    ref = inst[0]
    aligned = [ref]
    for (j, cfo, _, _), _s in zip(syms[1:], inst[1:]):
        best = (0, 0, 0.0)
        for d in range(-96, 97):
            for dc in np.arange(-300, 301, 50.0):
                cc = cfo + dc
                s = y[j + d:j + d + LT] * np.exp(-2j * np.pi * cc / FS2 * np.arange(LT))
                v = abs(np.vdot(ref, s)) / np.linalg.norm(s)
                if v > best[0]:
                    best = (v, d, cc)
        v, d, cc = best
        s = y[j + d:j + d + LT] * np.exp(-2j * np.pi * cc / FS2 * np.arange(LT))
        print(f"  instance at {j / FS2 * 1e3:.4f} ms aligned: shift {d:+d} samples, CFO {cc:+.0f} Hz, |ncc| with the first {v:.3f}")
        aligned.append(s / np.linalg.norm(s))
    inst = aligned
    acc = np.zeros(LT, complex)
    for s in inst:
        acc += s * np.exp(-1j * np.angle(np.vdot(ref, s)))
    # band limit to the used carriers (+- 433 x 10.9375 kHz)
    F = np.fft.fft(acc)
    k = np.fft.fftfreq(LT, 1 / FS2)
    F[np.abs(k) > 433 * 10937.5] = 0
    tpl = np.fft.ifft(F)
    tpl /= np.linalg.norm(tpl)
    for (j, *_), s in zip(syms, inst):
        print(f"  instance {j / FS2 * 1e3:9.4f} ms vs template |ncc| {abs(np.vdot(tpl, s)):.3f}")
    for j, cfo, r, ev in others[:6]:
        s = y[j:j + LT] * np.exp(-2j * np.pi * cfo / FS2 * np.arange(LT))
        p = np.mean(np.abs(s) ** 2)
        print(f"  other comb-2 at {j / FS2 * 1e3:8.4f} ms CFO {cfo:+.0f} Hz: power {10 * np.log10(p):.1f} dB "
              f"(preamble {10 * np.log10(np.mean(np.abs(y[syms[0][0]:syms[0][0] + LT]) ** 2)):.1f} dB), "
              f"|ncc| with the template {abs(np.vdot(tpl, s)) / np.linalg.norm(s):.3f}")
    if len(syms) > 1:
        print("  spacing (ms):", np.round(np.diff([s[0] for s in syms]) / FS2 * 1e3, 4))
    # structure: 512-periodic (comb-2), CP = last 128 of the symbol
    print(f"  half-symbol repetition |ncc| {abs(np.vdot(tpl[:512], tpl[512:])) / np.linalg.norm(tpl[:512]) / np.linalg.norm(tpl[512:]):.3f}")
    S = np.fft.fft(tpl)
    u = S[OCC[OCC % 2 == 0] % N]
    print(f"  even-carrier amplitude CV {np.std(np.abs(u)) / np.mean(np.abs(u)):.2f}; "
          f"phase of u^2 / u^4 coherence {abs(np.mean((u / np.abs(u)) ** 2)):.2f} / {abs(np.mean((u / np.abs(u)) ** 4)):.2f}")
    np.save(Path(__file__).with_name("lightbridge_tpl.npy"), tpl.astype(np.complex64))
    print("saved", Path(__file__).with_name("lightbridge_tpl.npy"))
    return tpl


def search(meta, fg, span):
    tpl = np.load(Path(__file__).with_name("lightbridge_tpl.npy"))
    L = len(tpl)
    x, fs, fc = load(meta)
    y = to_link(x, fs, fc, fg)
    n = len(y)
    nf = 1 << int(np.ceil(np.log2(n + L)))
    Ft = np.conj(np.fft.fft(tpl, nf))
    e = np.concatenate(([0], np.cumsum(np.abs(y.astype(np.complex128)) ** 2)))
    nrm = np.sqrt(e[L:] - e[:-L])
    best = []
    m = np.arange(n)
    for df in np.arange(-span, span + 1, 2e3):
        c = np.fft.ifft(np.fft.fft(y * np.exp(-2j * np.pi * df / FS2 * m), nf) * Ft)[:n - L + 1]
        v = np.abs(c) / (nrm + 1e-30) * np.sqrt(L)
        i = int(np.argmax(v))
        best.append((float(v[i]), i, df, float(np.median(v))))
    best.sort(reverse=True)
    for v, i, df, med in best[:5]:
        print(f"  z {v:6.1f} at {i / FS2 * 1e3:9.4f} ms, carrier {fg / 1e6:.4f} MHz {df:+.0f} Hz (median {med:.2f})")
    v0, i0, df0, _ = best[0]
    c = np.fft.ifft(np.fft.fft(y * np.exp(-2j * np.pi * df0 / FS2 * m), nf) * Ft)[:n - L + 1]
    v = np.abs(c) / (nrm + 1e-30) * np.sqrt(L)
    pk = []
    vv = v.copy()
    for _ in range(8):
        i = int(np.argmax(vv))
        if vv[i] < 6:
            break
        pk.append((i / FS2 * 1e3, round(float(vv[i]), 1)))
        vv[max(0, i - L):i + L] = 0
    print("  peaks >= 6 at the best carrier (ms, z):", sorted(pk))


if __name__ == "__main__":
    if sys.argv[1] == "extract":
        extract(sys.argv[2], float(sys.argv[3]) * 1e6 if len(sys.argv) > 3 else 2425.519e6)
    else:
        search(sys.argv[2], float(sys.argv[3]) * 1e6, float(sys.argv[4]) * 1e3 if len(sys.argv) > 4 else 20e3)
