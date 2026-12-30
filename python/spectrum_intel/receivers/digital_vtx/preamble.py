"""Matched search for a link's fixed preamble, far below the noise floor (one engine, one Spec per protocol).

Used by walksnail.py (Walksnail goggle / VRX uplink, bench 2026-12-22) and lightbridge.py (DJI Lightbridge video
downlink, bench 2026-12-30). A Spec holds the stored template (int8 I/Q at its rate), the bands, the frame period
and the thresholds; everything else is common:

Search, per band slice (the fast FFT length nearest Spec.slice_rate for the block, every slice_step inside the
protocol's bands and the capture):
  1. delay-multiply P[n] = y[n] y*[n+D]: the carrier offset becomes a constant phase, so one correlation with the
     template's own product covers every offset; robust z-score (median / MAD);
  2. candidates: the score folded over the frame period (the preamble repeats every frame) and the raw score;
  3. coherent check over every carrier (FFT of the template-matched product, then +-1 kHz):
     |ncc| sqrt(L) >= z_coh (|ncc| sqrt(L) of noise is Rayleigh, E = 1);
  4. purity: the preamble must explain >= purity_min of the above-noise power of its band (a chance match inside a
     strong signal does not); or, when Spec.coh_min > 0, its sequence must match carrier by carrier: the adjacent
     products of X_k T_k* over the template's occupied carriers are coherent >= coh_min (a multipath channel lowers
     the time-domain match, not this; another sequence gives ~0.4);
  5. the other frames of the link, coherent at the found carrier (+- 40 us, +- 1 kHz), >= z_track.
The template is resampled to the slice rate (band-limited, exact); tracking correlates by FFT.
"""
from __future__ import annotations

import base64
from dataclasses import dataclass

import numpy as np
from scipy import fft as sfft
from scipy.ndimage import maximum_filter1d

DT_FFT = 16                     # coherent(): position spans wider than +-DT_FFT samples correlate by FFT


@dataclass(frozen=True)
class Spec:
    name: str                   # log tag
    b64: tuple                  # template: int8 I/Q interleaved, base64 chunks
    length: int                 # template samples
    rate: float                 # template rate (Hz)
    bands: tuple                # ((lo, hi), ...) Hz where the protocol operates
    frame_s: float              # preamble period
    burst_s: float              # window after the preamble start for the SNR
    bw_hz: float                # preamble band
    d: int                      # delay of the delay-multiply (samples at the slice rate)
    slice_rate: float           # nominal slice rate
    slice_half: float
    slice_step: float
    slice_edge: float
    min_fs: float
    n_fold: int = 8
    z_fold: float = 3.5
    n_raw: int = 4
    z_raw: float = 6.0
    z_coh: float = 8.0
    z_track: float = 6.0
    purity_gate: float = 2.0
    purity_min: float = 0.5
    coh_min: float = 0.0        # > 0: a candidate failing purity passes on its carrier-by-carrier sequence coherence
    f_fine: tuple = tuple(np.arange(-1e3, 1001, 250.0))
    t_grid: tuple = tuple(np.arange(-1e3, 1001, 500.0))


_tpls = {}


def template(S):
    """The stored int8 template at S.rate, unit norm (float32)."""
    t = _tpls.get(S.name)
    if t is None:
        q = np.frombuffer(base64.b64decode("".join(S.b64)), np.int8).astype(np.float32)
        t = (q[0::2] + 1j * q[1::2]).astype(np.complex64)
        t /= np.linalg.norm(t)
        assert len(t) == S.length
        t = _tpls[S.name] = t
    return t


class _Rate:
    """The template and its tables at one slice rate ofs: band-limited FFT resampling of the stored template, unit
    norm."""

    def __init__(self, S, ofs):
        self.ofs, self.d = ofs, S.d
        T0 = template(S)
        L = self.L = int(round(S.length * ofs / S.rate))
        F = sfft.fft(T0.astype(np.complex128))
        G = np.zeros(L, np.complex128)
        h = min(S.length, L) // 2
        G[:h] = F[:h]
        G[L - h:] = F[S.length - h:]
        t = sfft.ifft(G)
        self.tpl = (t / np.linalg.norm(t)).astype(np.complex64)
        self.ctpl = np.conj(self.tpl)
        D = S.d
        self.p = self.tpl[:-D] * np.conj(self.tpl[D:])
        self.pnorm = float(np.sqrt(np.sum(np.abs(self.p.astype(np.complex128)) ** 2)))
        self.n_fft = 2 * L                                   # coherent check over every carrier
        self.fb = sfft.fftfreq(self.n_fft, 1 / ofs)
        self.fq = sfft.fftfreq(L, 1 / ofs)
        k = np.arange(L)
        Tt = sfft.fft(self.tpl.astype(np.complex128))
        pw = np.abs(Tt) ** 2
        occ = np.flatnonzero(pw >= 0.1 * np.mean(pw[pw >= np.percentile(pw, 90)]))
        self.occ = occ[np.argsort(self.fq[occ], kind="stable")]       # occupied template bins, by frequency
        self.tocc = np.conj(Tt[self.occ])
        self.grids = {"fine": np.asarray(S.f_fine), "track": np.asarray(S.t_grid)}
        self.rows = {name: np.conj(self.tpl.astype(np.complex128)[None, :] *
                                   np.exp(2j * np.pi * g[:, None] / ofs * k[None, :])).astype(np.complex64)
                     for name, g in self.grids.items()}
        self._pf = {}

    def pf(self, n):
        """conj(fft(template product, n))"""
        v = self._pf.get(n)
        if v is None:
            v = self._pf[n] = np.conj(sfft.fft(self.p, n)).astype(np.complex64)
        return v


_rates = {}


def tables(S, ofs):
    t = _rates.get((S.name, ofs))
    if t is None:
        t = _rates[(S.name, ofs)] = _Rate(S, ofs)
    return t


def slice_rate(S, n, fs):
    """The slice rate for a block of n samples at fs: the fast FFT length nearest n S.slice_rate / fs."""
    return sfft.next_fast_len(int(round(n * S.slice_rate / fs))) * fs / n


def dm_score(y, T):
    """Delay-multiply correlation with the template's product: robust z per start sample."""
    D = T.d
    P = y[:-D] * np.conj(y[D:])
    Lp = len(T.p)
    n = sfft.next_fast_len(len(P) + Lp)
    c = sfft.ifft(sfft.fft(P, n, workers=-1) * T.pf(n), workers=-1)[:len(P) - Lp + 1]
    cs = np.concatenate(([0.0], np.cumsum(np.abs(P) ** 2, dtype=np.float64)))
    r = np.abs(c) / (np.sqrt(cs[Lp:] - cs[:-Lp]) * T.pnorm + 1e-30)
    rs = r[::8]
    med = np.median(rs)
    sig = 1.4826 * np.median(np.abs(rs - med)) + 1e-12
    return (r - med) / sig


def coherent(y, T, i, f, dt, grid):
    """Best |ncc| sqrt(L) of the template at start i +- dt samples and carrier f + T.grids[grid] offsets (Hz):
    (z, start, carrier). Wide spans (dt > DT_FFT) correlate by FFT, per carrier offset."""
    L = T.L
    g = T.grids[grid]
    j0, j1 = max(0, i - dt), min(len(y) - L, i + dt)
    if j1 < j0:
        return 0.0, i, f
    nj = j1 - j0 + 1
    if dt <= DT_FFT:
        idx = np.arange(j0, j1 + 1)[:, None] + np.arange(L)[None, :]
        S = y[idx] * np.exp(-2j * np.pi * f / T.ofs * np.arange(L)).astype(np.complex64)[None, :]
        v = np.abs(T.rows[grid] @ S.T) / (np.sqrt(np.sum(np.abs(S.astype(np.complex128)) ** 2, axis=1))[None, :]
                                          + 1e-30) * np.sqrt(L)
    else:
        w = y[j0:j1 + L]
        e = np.concatenate(([0.0], np.cumsum(np.abs(w.astype(np.complex128)) ** 2)))
        nrm = np.sqrt(e[L:L + nj] - e[:nj])
        n = sfft.next_fast_len(len(w) + L)
        Ft = np.conj(sfft.fft(T.tpl, n))
        m = np.arange(len(w))
        v = np.empty((len(g), nj))
        for a, ga in enumerate(g):
            wr = w * np.exp(-2j * np.pi * (f + ga) / T.ofs * m).astype(np.complex64)
            c = sfft.ifft(sfft.fft(wr, n) * Ft)[:nj]
            v[a] = np.abs(c) / (nrm + 1e-30) * np.sqrt(L)
    a, b = np.unravel_index(int(np.argmax(v)), v.shape)
    return float(v[a, b]), int(j0 + b), float(f + g[a])


def coherent_any(y, T, i, dt, f_max):
    """Best |ncc| sqrt(L) at start i +- dt over every carrier |f| <= f_max (FFT of the template-matched product,
    zero-padded 2x, then +-1 kHz refinement): (z, start, carrier)."""
    L = T.L
    j0, j1 = max(0, i - dt), min(len(y) - L, i + dt)
    if j1 < j0:
        return 0.0, i, 0.0
    idx = np.arange(j0, j1 + 1)[:, None] + np.arange(L)[None, :]
    S = y[idx]
    nrm = np.sqrt(np.sum(np.abs(S.astype(np.complex128)) ** 2, axis=1)) + 1e-30
    V = np.abs(sfft.fft(S * T.ctpl[None, :], T.n_fft, axis=1, workers=-1)) / nrm[:, None]
    V[:, np.abs(T.fb) > f_max] = 0
    a, b = np.unravel_index(int(np.argmax(V)), V.shape)
    return coherent(y, T, int(j0 + a), float(T.fb[b]), 1, "fine")


def _candidates(S, z, ofs):
    """Start samples to verify: per frame-folded peak, its frames' local dm peaks; per raw peak, itself."""
    zm = maximum_filter1d(z, 5)
    tn = S.frame_s * ofs
    m = int(np.ceil(tn))
    K = int(len(zm) // tn) + 1
    acc, cnt = np.zeros(m), np.zeros(m)
    for k in range(K):
        a = int(round(k * tn))
        seg = zm[a:a + m]
        acc[:len(seg)] += seg
        cnt[:len(seg)] += 1
    zf = acc / np.sqrt(np.maximum(cnt, 1))
    out = []
    for src, thr, nmax, fold in ((zf, S.z_fold, S.n_fold, True), (z, S.z_raw, S.n_raw, False)):
        zz = src.copy()
        for _ in range(nmax):
            i = int(np.argmax(zz))
            if zz[i] < thr:
                break
            zz[max(0, i - 200):i + 200] = -np.inf
            if not fold:
                out.append([i])
                continue
            ks = []
            for k in range(K):
                q = int(round(i + k * tn))
                if q < len(z) - 2:
                    a0 = max(0, q - 2)
                    ks.append(a0 + int(np.argmax(z[a0:q + 3])))
            out.append(ks)
    return out


def purity(S, y, T, j, f, v, nb):
    """Share of the window's above-noise preamble-band power that the preamble explains (1.0 when the band is under
    S.purity_gate x the noise: not testable). nb: noise power per sample in the band. A real preamble: ~0.9;
    a chance resemblance inside a strong signal: < 0.1."""
    L = T.L
    seg = y[j:j + L]
    if len(seg) < L:
        return 1.0
    F = sfft.fft(seg.astype(np.complex128))
    e_band = float(np.sum(np.abs(F[np.abs(T.fq - f) <= S.bw_hz / 2]) ** 2)) / L
    n_band = nb * L
    if e_band < S.purity_gate * n_band:
        return 1.0
    return float(v * v * np.sum(np.abs(seg.astype(np.complex128)) ** 2) / L / (e_band - n_band))


def seq_coherence(y, T, j, f):
    """Carrier-by-carrier match of the window at j (carrier f) with the template: |sum q_{k+1} q_k*| / sum |q_{k+1}
    q_k| over consecutive occupied template carriers, q_k = X_k T_k*. ~1 for the template's sequence through any
    smooth channel, ~1/sqrt(K) for noise, ~0.4 for another comb-2 sequence (Walksnail video's training symbol)."""
    L = T.L
    seg = y[j:j + L]
    if len(seg) < L:
        return 0.0
    X = sfft.fft(seg.astype(np.complex128) * np.exp(-2j * np.pi * f / T.ofs * np.arange(L)))
    q = X[T.occ] * T.tocc
    d = q[1:] * np.conj(q[:-1])
    return float(abs(d.sum()) / (np.abs(d).sum() + 1e-30))


def accepted(S, y, T, j, f, v, nb):
    """purity >= purity_min, or (coh_min > 0) sequence coherence >= coh_min: (ok, purity, coherence or None)"""
    pu = purity(S, y, T, j, f, v, nb)
    if pu >= S.purity_min or S.coh_min <= 0:
        return pu >= S.purity_min, pu, None
    c = seq_coherence(y, T, j, f)
    return c >= S.coh_min, pu, c


def burst_snr(S, y, ofs, f, starts, nb):
    """In-band SNR (dB) of the bursts: their energy in the preamble band (carrier f, +-bw/2; per burst window of
    S.burst_s, by Parseval) over the noise in that band (nb per sample)."""
    nbur = int(S.burst_s * ofs)
    e = cnt = 0.0
    for j in starts:
        seg = y[max(0, j):j + nbur].astype(np.complex128)
        if not len(seg):
            continue
        F = sfft.fft(seg * np.exp(-2j * np.pi * f / ofs * np.arange(len(seg))))
        e += float(np.sum(np.abs(F[np.abs(sfft.fftfreq(len(seg), 1 / ofs)) <= S.bw_hz / 2]) ** 2)) / len(seg)
        cnt += len(seg)
    pb = e / max(cnt, 1.0)
    return float(10 * np.log10(max(pb / max(nb, 1e-30) - 1, 1e-3)))


def centres(S, fs, fc):
    """Slice centres (offsets from fc): every slice_step inside each band within +-0.45 fs."""
    out = []
    if fs < S.min_fs:
        return out
    for b_lo, b_hi in S.bands:
        lo, hi = max(fc - 0.45 * fs, b_lo), min(fc + 0.45 * fs, b_hi)
        if hi - lo < 2 * S.slice_edge + 0.2e6:
            continue
        out += [float(c) for c in np.arange(lo - fc + S.slice_edge, hi - fc - S.slice_edge + 1, S.slice_step)]
    return out


def search(S, slicer, fs, fc, n, noise, log=None):
    """Links of protocol S in a block of n samples. slicer(f_off, half_bw, rate) -> (y, ofs)
    (detector._slice32 on the block FFT); noise: the capture's noise floor, power per sample over fs.
    Returns [dict(center_off, ofs, bursts=[(t_s, z)], snr_db, z)], strongest first."""
    cs = centres(S, fs, fc)
    if not cs:
        return []
    nb = noise * S.bw_hz / fs
    rate = slice_rate(S, n, fs)
    found, ys = [], {}
    for c in cs:
        y, ofs = slicer(float(c), S.slice_half, rate)
        y = np.asarray(y, np.complex64)
        T = tables(S, ofs)
        if len(y) < T.L + S.d + 8:
            continue
        ys[float(c)] = (y, ofs)
        z = dm_score(y, T)
        for ks in _candidates(S, z, ofs):
            v, j, f = max((coherent_any(y, T, q, 4, S.slice_step / 2 + 0.5e6)
                           for q in sorted(ks, key=lambda q: -z[q])[:3]), key=lambda t: t[0])
            if v < S.z_coh or any(abs(j - g[1]) < 200 and abs((c + f) - (g[0] + g[2])) < 1e6 for g in found):
                continue
            ok, pu, co = accepted(S, y, T, j, f, v, nb)
            if not ok:
                if log:
                    log(f"{S.name} preamble z {v:.1f} at {(fc + c + f) / 1e6:.3f} MHz: purity {pu:.2f}"
                        + ("" if co is None else f", sequence coherence {co:.2f}") + ", dropped")
                continue
            found.append((float(c), j, f, v))
    links = []
    for c, j, f, v in sorted(found, key=lambda g: -g[3]):
        y, ofs = ys[c]
        T = tables(S, ofs)
        tn = S.frame_s * ofs
        # the same link from a neighbouring slice or a one-symbol sidelobe: same carrier, same frame phase
        if any(abs((c + f) - lk["center_off"]) < 1e6 and
               abs(((j / ofs - lk["bursts"][0][0]) / S.frame_s + 0.5) % 1 - 0.5) * S.frame_s < 0.5e-3 for lk in links):
            continue
        bursts = [(j, v)]
        for k in range(-int(j // tn) - 1, int((len(y) - j) // tn) + 2):
            jj = int(round(j + k * tn))
            if k == 0 or jj < 0 or jj + T.L > len(y):
                continue
            vv, j2, _ = coherent(y, T, jj, f, int(40e-6 * ofs), "track")
            if vv >= S.z_track and accepted(S, y, T, j2, f, vv, nb)[0]:
                bursts.append((j2, vv))
        bursts.sort()
        links.append(dict(center_off=c + f, ofs=ofs, bursts=[(b[0] / ofs, b[1]) for b in bursts],
                          z=v, snr_db=burst_snr(S, y, ofs, f, [b[0] for b in bursts], nb)))
        if log:
            log(f"{S.name} preamble at {(fc + c + f) / 1e6:.3f} MHz: {len(bursts)} bursts, z {v:.1f}")
    return links


def frame_period(S, times):
    """Preamble period (s) from >= 2 starts on the frame lattice, or None."""
    if len(times) < 2:
        return None
    t = np.asarray(times)
    k = np.round((t - t[0]) / S.frame_s)
    if len(set(k)) < 2:
        return None
    return float(np.polyfit(k, t, 1)[0])
