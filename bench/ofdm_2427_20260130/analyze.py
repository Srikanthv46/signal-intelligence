#!/usr/bin/env python3
"""Bench: blind PHY measurement of the 9.6 MHz CP-OFDM link at ~2425.5 MHz in
20260130_060318_2427MHz_chunk000_ch1 (file says "herelink capture"; label not trusted).

    .venv/bin/python bench/ofdm_2427_20260130/analyze.py <sigmf-meta> [f_center_MHz]

Steps (all from IQ): mix to the link centre, resample to 11.2 MSps (1024-FFT hypothesis from the library's
Tu = 91.425 us), CP-metric symbol timing per burst, per-subcarrier power (occupied carriers), comb test on
each burst's first symbols, symbol similarity across bursts (fixed / preamble symbols), pilot carriers
(stable differential phase), burst schedule.
"""
import json, sys
from pathlib import Path
import numpy as np
from scipy.signal import resample_poly, firwin, lfilter

meta = Path(sys.argv[1]); fcl = float(sys.argv[2]) * 1e6 if len(sys.argv) > 2 else 2425.53e6
m = json.loads(meta.read_text()); g = m["global"]; fs = g["core:sample_rate"]; fc = m["captures"][0]["core:frequency"]
dt = {"cf32_le": np.complex64, "ci16_le": np.int16}[g["core:datatype"]]
raw = np.fromfile(str(meta).replace(".sigmf-meta", ".sigmf-data"), dtype=dt)
x = raw.astype(np.complex64) if dt is np.complex64 else (raw[0::2] + 1j * raw[1::2]).astype(np.complex64)
print(f"{len(x)} samples, fs {fs/1e6} MSps, fc {fc/1e6} MHz, link centre {fcl/1e6:.3f} MHz")

N, CP, FS2 = 1024, 128, 11.2e6
n = np.arange(len(x))
y = x * np.exp(-2j * np.pi * (fcl - fc) / fs * n).astype(np.complex64)
y = resample_poly(y, 35, 192).astype(np.complex64)            # 61.44 -> 11.2 MSps
L = N + CP
# burst detection on 0.1 ms power
w = int(1e-4 * FS2); p = np.convolve(np.abs(y) ** 2, np.ones(w) / w, "same")
floor = np.percentile(p, 10); on = p > 4 * floor
edges = np.flatnonzero(np.diff(on.astype(int)))
starts = list(edges[0::2] + 1) if on[0] == 0 else [0] + list(edges[1::2] + 1)
ends = list(edges[1::2] + 1) if on[0] == 0 else list(edges[0::2] + 1)
bursts = [(s, e) for s, e in zip(starts, ends + [len(y)]) if e - s > 3 * L]
print(f"noise floor (10th pct) {10*np.log10(floor):.1f} dB; {len(bursts)} bursts:")
for s, e in bursts:
    print(f"  {s/FS2*1e3:7.3f} - {e/FS2*1e3:7.3f} ms  ({(e-s)/FS2*1e3:6.3f} ms, {(e-s)/L:6.1f} symbols)  "
          f"SNR {10*np.log10(np.mean(np.abs(y[s:e])**2)/floor - 1):.1f} dB")

# CP metric -> symbol timing and CFO per burst
def cp_metric(z):
    c = z[:-N] * np.conj(z[N:])
    return np.convolve(c, np.ones(CP), "valid")

syms_all, first_syms = [], []
for bi, (s, e) in enumerate(bursts):
    z = y[s:e]; c = cp_metric(z)
    if len(c) < L: continue
    fold = np.zeros(L, complex)
    for k in range(len(c) // L): fold += c[k * L:(k + 1) * L]
    t0 = int(np.argmax(np.abs(fold))); cfo = -np.angle(fold[t0]) / (2 * np.pi * N / FS2)
    zz = z * np.exp(-2j * np.pi * cfo / FS2 * np.arange(len(z)))
    # the first full symbol: t0 may be up to one symbol into the burst
    k0 = t0
    S = []
    while k0 + L <= len(zz):
        S.append(np.fft.fftshift(np.fft.fft(zz[k0 + CP:k0 + L]))); k0 += L
    S = np.array(S)
    if len(S) < 2: continue
    syms_all.append(S); first_syms.append((bi, t0, cfo, S[:4]))
    print(f"burst {bi}: timing offset {t0} samp ({t0/FS2*1e6:.1f} us), CFO {cfo:+.0f} Hz, CP peak/mean "
          f"{np.abs(fold).max()/np.abs(fold).mean():.2f}, {len(S)} symbols")

allS = np.concatenate(syms_all)
P = np.mean(np.abs(allS) ** 2, axis=0); Pdb = 10 * np.log10(P / np.median(P[:40]))
occ = np.flatnonzero(Pdb > 6)
print(f"\noccupied subcarriers (> 6 dB over the edge floor): {len(occ)}  idx {occ.min()-512}..{occ.max()-512} "
      f"(span {(occ.max()-occ.min()+1)*FS2/N/1e6:.3f} MHz); DC bin {Pdb[512]:.1f} dB, neighbours "
      f"{Pdb[511]:.1f}/{Pdb[513]:.1f} dB")
gaps = np.setdiff1d(np.arange(occ.min(), occ.max() + 1), occ)
print(f"holes inside the band: {len(gaps)} {list(gaps[:20]-512)}")

# comb test on the first symbols of each burst
print("\ncomb test (power share on k mod 2 / mod 3 / mod 4 classes, occupied band only), first 4 symbols per burst:")
for bi, t0, cfo, F in first_syms:
    rows = []
    for j, v in enumerate(F):
        pv = np.abs(v[occ]) ** 2; tot = pv.sum()
        sh = {q: max(pv[(occ % q) == r].sum() / tot for r in range(q)) for q in (2, 3, 4)}
        rows.append(f"s{j}: m2 {sh[2]:.2f} m3 {sh[3]:.2f} m4 {sh[4]:.2f}")
    print(f"  burst {bi}: " + " | ".join(rows))

# symbol similarity across bursts (first 4 symbols): normalised |<a,b>| on the occupied carriers
print("\nfirst-symbol similarity across bursts |rho| (channel-insensitive: on X_k * conj(X_k+1) products):")
def diffprod(v): u = v[occ]; return u[:-1] * np.conj(u[1:])
for j in range(4):
    vs = [diffprod(F[j]) for _, _, _, F in first_syms if len(F) > j]
    R = [abs(np.vdot(a, b)) / (np.linalg.norm(a) * np.linalg.norm(b)) for i, a in enumerate(vs) for b in vs[i + 1:]]
    print(f"  symbol {j}: mean |rho| {np.mean(R):.2f} min {np.min(R):.2f} max {np.max(R):.2f} over {len(R)} pairs")

# pilots: carriers whose symbol-to-symbol phase step is stable (after removing the common phase)
print("\npilot search (stable differential phase within the longest burst):")
S = max(syms_all, key=len)
d = S[1:, occ] * np.conj(S[:-1, occ]); cpe = np.angle(np.sum(d, axis=1, keepdims=True))
d = d * np.exp(-1j * cpe); coh = np.abs(np.mean(d / (np.abs(d) + 1e-12), axis=0))
pil = occ[coh > 0.8]
print(f"  {len(pil)} carriers with coherence > 0.8: offsets {list(pil-512)[:60]}")
if len(pil) > 2: print(f"  spacing histogram: {np.unique(np.diff(pil), return_counts=True)}")

# comb-2 preamble symbols: which parity, same sequence across bursts, Zadoff-Chu test (constant 2nd difference)
print("\ncomb-2 first symbols:")
pre = []
for bi, t0, cfo, F in first_syms:
    v = F[0]; pv = np.abs(v[occ]) ** 2
    if max(pv[occ % 2 == r].sum() for r in (0, 1)) / pv.sum() < 0.9: continue
    par = int(np.argmax([pv[occ % 2 == r].sum() for r in (0, 1)]))
    k = occ[(occ % 2) == par]; u = v[k]
    a = np.angle(u[2:] * np.conj(u[1:-1]) * np.conj(u[1:-1] * np.conj(u[:-2])))     # 2nd phase difference
    zc = abs(np.mean(np.exp(1j * a)))
    amp_cv = np.std(np.abs(u)) / np.mean(np.abs(u))
    # bursts start: preamble start time
    s = bursts[bi][0] + t0
    pre.append((bi, s, u))
    print(f"  burst {bi}: parity {'even' if par == 0 else 'odd'} ({len(k)} carriers), starts {s/FS2*1e3:.4f} ms, "
          f"ZC 2nd-diff coherence {zc:.2f}, amplitude CV {amp_cv:.2f} (BPSK/PN ~0, ZC ~0 too)")
    ph = np.angle(u * np.conj(u[0]))
    bp = np.mean(np.abs(np.cos(2 * np.angle(u * np.exp(-1j*np.angle(np.mean(u**2))/2)))))
    print(f"      BPSK-likeness |cos 2phi| mean {bp:.2f} (1 = BPSK)")
for i in range(len(pre)):
    for j in range(i + 1, len(pre)):
        a, b = pre[i][2], pre[j][2]; n_ = min(len(a), len(b))
        da = a[:n_-1] * np.conj(a[1:n_]); db = b[:n_-1] * np.conj(b[1:n_])
        print(f"  preamble {pre[i][0]} vs {pre[j][0]}: |rho| {abs(np.vdot(da, db))/np.linalg.norm(da)/np.linalg.norm(db):.2f}, "
              f"dt {(pre[j][1]-pre[i][1])/FS2*1e3:.4f} ms")
