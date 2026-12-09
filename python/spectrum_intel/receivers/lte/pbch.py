"""LTE downlink front end and PBCH / MIB decoder (bench research code).

Implemented from 3GPP TS 36.211 (OFDM numerology, CRS 6.10.1, PBCH 6.6, transmit diversity 6.3.4.3),
TS 36.212 (CRC 5.1.1, tail-biting convolutional code 5.1.3.1, sub-block interleaver / rate matching 5.1.4.2,
BCH 5.3.1) and TS 36.331 (MasterInformationBlock). numpy/scipy only; no third-party decoder code.

Pipeline (one block of IQ, a cell from spectrum_intel.receivers.lte.cellsearch):
    Channelizer slice centred on the carrier  ->  fine PSS timing per half-frame, linear fit (timing +
    sample-clock error)  ->  OFDM grid of every complete subframe (fractional timing corrected per symbol)
    ->  residual CFO from slot-to-slot CRS phase  ->  CRS channel estimate per antenna port  ->  PBCH REs,
    SFBC combining, QPSK LLRs  ->  descrambling (4 frame offsets)  ->  rate recovery to 120 coded bits
    ->  tail-biting Viterbi  ->  CRC-16 with antenna-port mask  ->  MIB fields.

Conventions: LLR > 0 means bit 0. Subcarrier index k = 0..12*N_RB-1 (DC not counted), as in 36.211.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
import scipy.fft as sfft

from spectrum_intel.core.seq3gpp import gold, lte_pss_freq

# ============================================================== numerology
F_REF = 30.72e6                  # 36.211 Ts = 1/30.72 MHz
N_REF = 2048
SUBFRAME_REF = 30720
FRAME_REF = 307200
N_RB_MAX = 110
BW_N_RB = (6, 15, 25, 50, 75, 100)   # MIB dl-Bandwidth n6..n100
PSS_ROOTS = (25, 29, 34)


def symbols_per_slot(cp):
    return 7 if cp == "normal" else 6


def symbol_useful_offsets_ref(cp):
    """Useful-part start of each of the 2*N_symb symbols of a subframe, in Ts (30.72 MHz samples)."""
    if cp == "normal":
        cps = [160] + [144] * 6
    else:
        cps = [512] * 6
    out, t = [], 0
    for slot in range(2):
        for c in cps:
            out.append(t + c)
            t += c + N_REF
    assert t == SUBFRAME_REF
    return np.array(out, float)


def pss_offset_ref(duplex, cp):
    """Useful-part start of the PSS that follows SSS of subframe 0, relative to the start of subframe 0 (Ts)."""
    so = symbol_useful_offsets_ref(cp)
    ns = symbols_per_slot(cp)
    if duplex == "FDD":
        return so[ns - 1]                       # last symbol of slot 0
    return SUBFRAME_REF + so[2]                 # third symbol of subframe 1


def k_to_bin(k, n_sc, nfft):
    """36.211 subcarrier index -> FFT bin (DC unused)."""
    k = np.asarray(k)
    half = n_sc // 2
    b = np.where(k < half, k - half, k - half + 1)
    return b % nfft


# ============================================================== CRC (36.212 5.1.1)
CRC_POLY = {"24A": (0x864CFB, 24), "24B": (0x800063, 24), "16": (0x1021, 16), "8": (0x9B, 8)}


def crc_bits(bits, name):
    """Parity bits p_0..p_{L-1} (p_0 = highest-degree coefficient) of a 0/1 sequence, zero initial state."""
    poly, L = CRC_POLY[name]
    reg = 0
    top = 1 << (L - 1)
    mask = (1 << L) - 1
    for b in np.asarray(bits, np.int64).tolist():
        fb = ((reg & top) != 0) ^ (b & 1)
        reg = (reg << 1) & mask
        if fb:
            reg ^= poly
    return np.array([(reg >> (L - 1 - i)) & 1 for i in range(L)], np.int8)


def bits_to_int(b):
    v = 0
    for x in np.asarray(b).tolist():
        v = (v << 1) | int(x)
    return v


def int_to_bits(v, n):
    return np.array([(v >> (n - 1 - i)) & 1 for i in range(n)], np.int8)


# ============================================================== tail-biting convolutional code (36.212 5.1.3.1)
CC_POLYS = (0o133, 0o171, 0o165)          # MSB = tap on the current input bit


def _parity7(v):
    v = v ^ (v >> 4)
    v = v ^ (v >> 2)
    v = v ^ (v >> 1)
    return v & 1


_S = np.arange(64)
# transition into state s' = (u << 5) | (s >> 1); register r = (u << 6) | s, s bit 5 = c_{k-1}
_PRED = np.stack([((_S << 1) & 63) | b for b in (0, 1)])            # [2, 64] predecessors of s'
_U = _S >> 5                                                         # input bit that leads into s'
_OUT = np.stack([[_parity7(((_U[sp] << 6) | _PRED[b, sp]) & g) for sp in range(64)] for b in (0, 1)
                 for g in CC_POLYS]).reshape(2, 3, 64)               # [b, stream, s'] output bit
_SGN = (1 - 2 * _OUT).astype(np.float64)


def cc_encode(bits):
    """Tail-biting rate-1/3 encoder -> d (3, K)."""
    c = np.asarray(bits, np.int64)
    K = len(c)
    s = 0
    for i in range(6):                      # s_i = c_{K-1-i}; state bit 5 = most recent
        s |= int(c[K - 1 - i]) << (5 - i)
    out = np.zeros((3, K), np.int8)
    for k in range(K):
        r = (int(c[k]) << 6) | s
        for i, g in enumerate(CC_POLYS):
            out[i, k] = _parity7(r & g)
        s = (int(c[k]) << 5) | (s >> 1)
    return out


def viterbi_tb(llr3, n_wrap=1):
    """Wrap-around Viterbi for the tail-biting code. llr3 (3, K) per stream (LLR > 0 = bit 0).
    Runs over (2*n_wrap+1) copies of the codeword and keeps the decisions of the middle one."""
    llr3 = np.asarray(llr3, np.float64)
    K = llr3.shape[1]
    reps = 2 * n_wrap + 1
    L = np.tile(llr3, (1, reps))
    T = L.shape[1]
    pm = np.zeros(64)
    surv = np.zeros((T, 64), bool)
    BM = np.einsum("bis,it->tbs", _SGN, L)                                  # [T, 2, 64] branch metrics
    P0, P1 = _PRED[0], _PRED[1]
    for t in range(T):
        c0 = pm[P0] + BM[t, 0]
        c1 = pm[P1] + BM[t, 1]
        b = c1 > c0
        pm = np.where(b, c1, c0)
        pm -= pm[0]
        surv[t] = b
    s = int(np.argmax(pm))
    dec = np.zeros(T, np.int8)
    for t in range(T - 1, -1, -1):
        dec[t] = s >> 5
        s = int(_PRED[int(surv[t, s]), s])
    return dec[n_wrap * K:(n_wrap + 1) * K]


# ============================================================== sub-block interleaver (36.212 5.1.4.2.1)
P_COL = np.array([1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31,
                  0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30])


def subblock_perm(D):
    """Index map for the convolutional sub-block interleaver: v[j] = y[perm[j]], -1 for <NULL>."""
    C = 32
    R = -(-D // C)
    ND = R * C - D
    y = np.r_[-np.ones(ND, np.int64), np.arange(D)]
    M = y.reshape(R, C)[:, P_COL]
    return M.T.reshape(-1)                  # column-by-column read-out


def cc_rate_match_index(D, E):
    """Positions (stream, index) of the E transmitted bits for a rate-1/3 conv codeword of D bits per stream
    (36.212 5.1.4.2): w = [v0 v1 v2], circular from k0 = 0 skipping <NULL>. Returns flat indices into d (3*D)."""
    p = subblock_perm(D)
    w = np.concatenate([np.where(p >= 0, i * D + p, -1) for i in range(3)])
    w = w[w >= 0]
    return w[np.arange(E) % len(w)]


def cc_rate_recover(llr, D):
    """Soft-combine E received LLRs back into (3, D)."""
    idx = cc_rate_match_index(D, len(llr))
    acc = np.zeros(3 * D)
    np.add.at(acc, idx, llr)
    return acc.reshape(3, D)


def cc_rate_match(d3, E):
    idx = cc_rate_match_index(d3.shape[1], E)
    return d3.reshape(-1)[idx]


# ============================================================== reference signals
_CRS_CACHE: dict = {}


def crs_seq(ns, l, pci, cp):
    """r_{l,ns}(m'), m' = 0..2*N_RB_MAX-1 (36.211 6.10.1.1)."""
    key = (ns, l, pci, cp)
    r = _CRS_CACHE.get(key)
    if r is None:
        ncp = 1 if cp == "normal" else 0
        cinit = (1 << 10) * (7 * (ns + 1) + l + 1) * (2 * pci + 1) + 2 * pci + ncp
        c = gold(cinit, 4 * N_RB_MAX).astype(np.float64)
        r = ((1 - 2 * c[0::2]) + 1j * (1 - 2 * c[1::2])) / np.sqrt(2)
        _CRS_CACHE[key] = r
    return r


def crs_symbols(port, cp):
    """OFDM symbols (0..2*N_symb-1 within a subframe) carrying CRS of an antenna port."""
    ns = symbols_per_slot(cp)
    if port in (0, 1):
        return [0, ns - 3, ns, 2 * ns - 3]
    return [1, ns + 1]


def crs_pos(port, l_sf, sf, pci, n_rb, cp):
    """(k array, values) of port's CRS in subframe symbol l_sf of subframe sf."""
    nsym = symbols_per_slot(cp)
    slot = 2 * sf + l_sf // nsym
    l = l_sf % nsym
    if port == 0:
        v = 0 if l == 0 else 3
    elif port == 1:
        v = 3 if l == 0 else 0
    elif port == 2:
        v = 3 * (slot % 2)
    else:
        v = 3 + 3 * (slot % 2)
    m = np.arange(2 * n_rb)
    k = 6 * m + (v + pci % 6) % 6
    r = crs_seq(slot, l, pci, cp)[m + N_RB_MAX - n_rb]
    return k, r


def crs_mask(n_ports, l_sf, n_sc, pci, cp):
    """Boolean mask of subcarriers in subframe symbol l_sf reserved for CRS (n_ports ports)."""
    nsym = symbols_per_slot(cp)
    l = l_sf % nsym
    m = np.zeros(n_sc, bool)
    k = np.arange(n_sc)
    if l == 0 or l == nsym - 3 or (n_ports == 4 and l == 1):
        m[(k - pci) % 3 == 0] = True
    return m


# ============================================================== timing and the OFDM grid
@dataclass
class CellTiming:
    """Frame timing of a cell, in seconds of the capture's time base."""
    t_frame0: float              # start of a radio frame (subframe 0)
    clock: float                 # actual / nominal sample-time ratio (1 + receiver clock error)
    cfo_hz: float = 0.0          # residual carrier offset after the slice centre
    duplex: str = "FDD"
    cp: str = "normal"
    pci: int = 0
    carrier_hz: float = 0.0
    notes: list = field(default_factory=list)


def slice_carrier(ch, carrier_hz, n_rb):
    """Baseband of the cell at 1.92 MSps * nfft/128 (Channelizer brick-wall slice). Returns (y, fs, residual_hz)."""
    nfft = {6: 128, 15: 256, 25: 512, 50: 1024, 75: 1536, 100: 2048}[n_rb]
    out_fs = 15e3 * nfft
    y, fs_s = ch.slice(carrier_hz, min(out_fs, 15e3 * (12 * n_rb + 24)) / 2, out_fs)
    f_off = carrier_hz - ch.fc
    k0 = int(round(f_off / ch.fs * ch.L))
    resid = f_off - k0 * ch.fs / ch.L        # slice is centred on the nearest bin
    y = np.asarray(y, np.complex64)
    if abs(resid) > 0.1:
        y = y * np.exp(-2j * np.pi * resid * np.arange(len(y)) / fs_s).astype(np.complex64)
    return y, fs_s, nfft


def _pss_fine(y, fs_s, nfft, nid2, p, span=6):
    """Refine a PSS useful-part start p (samples at fs_s): time-domain correlation with the PSS over
    +-span samples, parabolic interpolation of the peak. Returns (p_refined, normalised |correlation|)."""
    d = lte_pss_freq(PSS_ROOTS[nid2])
    sc = np.r_[np.arange(-31, 0), np.arange(1, 32)]
    X = np.zeros(nfft, complex)
    X[sc % nfft] = d
    tpl = np.fft.ifft(X)
    tpl /= np.linalg.norm(tpl)
    i0 = int(round(p)) - span
    if i0 < 0 or i0 + 2 * span + nfft > len(y):
        return None, 0.0
    seg = y[i0:i0 + 2 * span + nfft].astype(complex)
    v = np.abs(np.correlate(seg, tpl, "valid"))
    e = np.sqrt(np.convolve(np.abs(seg) ** 2, np.ones(nfft), "valid")) + 1e-30
    v = v / e
    j = int(np.argmax(v))
    frac = 0.0
    if 0 < j < len(v) - 1:
        den = v[j - 1] - 2 * v[j] + v[j + 1]
        frac = 0.5 * (v[j - 1] - v[j + 1]) / den if den < 0 else 0.0
    return i0 + j + frac, float(v[j])


def acquire(y, fs_s, nfft, cell, clock_prior=None):
    """Frame timing from the cell-search PSS instances. cell: dict from cellsearch.search_cells
    (needs 'inst' [(half_frame_idx, sample@3.84MSps)], 'nid2', 'carrier_hz', 'sss' with
    duplex/cp/parity/nid1).

    clock_prior: actual/nominal sample-time ratio. Default: from the carrier's offset to the 100 kHz
    raster (the eNodeB is accurate; on an SDR whose LO and ADC clock share one oscillator a carrier
    measured +e ppm high means the sample clock runs e ppm slow, i.e. ratio 1 - e*1e-6)."""
    s = cell["sss"]
    duplex, cp = s["duplex"], s["cp"]
    pci = 3 * s["nid1"] + cell["nid2"]
    half_s = 5e-3 * fs_s
    if clock_prior is None:
        r = round(cell["carrier_hz"] / 100e3) * 100e3
        clock_prior = 1 - (cell["carrier_hz"] - r) / r
    ks, ps, qs = [], [], []
    for k, p in cell["inst"]:
        pf, q = _pss_fine(y, fs_s, nfft, cell["nid2"], p * fs_s / 3.84e6)
        if pf is not None:
            ks.append(k)
            ps.append(pf)
            qs.append(q)
    ks, ps = np.array(ks, float), np.array(ps)
    # Some eNodeBs send the PSS of subframes 0 and 5 from different antennas (different delay): one
    # intercept per half-frame parity, common slope (clock); the frame start is the mean intercept.
    par = (ks % 2).astype(int)
    both = len(set(par.tolist())) == 2
    b = clock_prior
    how = "clock from carrier ppm"
    if len(ks) >= 5:
        A = np.c_[1 - par, par, ks * half_s] if both else np.c_[np.ones_like(ks), ks * half_s]
        sol, *_ = np.linalg.lstsq(A, ps, rcond=None)
        if abs(sol[-1] - clock_prior) < 2e-6:
            b, how = sol[-1], "clock fitted on PSS"
    icpt = {q: float(np.median(ps[par == q] - b * ks[par == q] * half_s)) for q in set(par.tolist())}
    a = float(np.mean(list(icpt.values())))
    timing_note = (f"SF0/SF5 PSS delay differ by {(icpt[1] - icpt[0]) / fs_s * 1e9:+.0f} ns" if both else "")
    # a PSS instance k is in subframe 0 (FDD) / 1 (TDD) when (k + parity) is even
    k0 = next(k for k, _ in cell["inst"] if (k + s["parity"]) % 2 == 0) if any(
        (k + s["parity"]) % 2 == 0 for k, _ in cell["inst"]) else cell["inst"][0][0] + 1
    p0 = a + b * k0 * half_s
    t_sf0 = (p0 - b * pss_offset_ref(duplex, cp) * fs_s / F_REF) / fs_s
    return CellTiming(t_frame0=t_sf0, clock=float(b), duplex=duplex, cp=cp, pci=pci,
                      carrier_hz=cell["carrier_hz"],
                      notes=[f"PSS fine timing over {len(ks)} half-frames, clock {(b - 1) * 1e6:+.2f} ppm, "
                             f"PSS quality {np.median(qs):.2f}"] + ([how, timing_note] if timing_note else [how]))


class Grid:
    """Resource grid of all complete subframes of a block.

    Y[f, sf, l, k]: frame f (0 = first frame starting at/after... see frame_start), subframe sf, symbol l,
    subcarrier k (0..n_sc-1). valid[f, sf] marks subframes lying fully inside the block."""

    def __init__(self, y, fs_s, nfft, n_rb, tim: CellTiming, backoff_frac=0.25, sfs=tuple(range(10)), f_shift=0.0):
        self.y, self.fs, self.nfft, self.n_rb, self.tim = y, fs_s, nfft, n_rb, tim
        self.n_sc = 12 * n_rb
        self.cp = tim.cp
        self.nsym = 2 * symbols_per_slot(tim.cp)
        scale = fs_s / F_REF
        self.frame_len = FRAME_REF * scale * tim.clock
        T0 = tim.t_frame0 * fs_s
        f_first = int(np.ceil((0 - T0) / self.frame_len - 1e-9)) - 1
        self.frames = []
        n_fr = int((len(y) - T0) / self.frame_len) + 2
        offs = symbol_useful_offsets_ref(tim.cp) * scale
        cp_len = (144 if tim.cp == "normal" else 512) * scale
        back = backoff_frac * cp_len
        bins = k_to_bin(np.arange(self.n_sc), self.n_sc, nfft)
        kk = np.where(np.arange(self.n_sc) < self.n_sc // 2, np.arange(self.n_sc) - self.n_sc // 2,
                      np.arange(self.n_sc) - self.n_sc // 2 + 1)
        starts, meta = [], []
        for f in range(f_first, f_first + n_fr + 1):
            for sf in sfs:
                u = T0 + tim.clock * (f * FRAME_REF + sf * SUBFRAME_REF) * scale + tim.clock * offs
                i = np.floor(u - back).astype(np.int64)
                if i[0] < 0 or i[-1] + nfft > len(y):
                    continue
                starts.append(i)
                meta.append((f, sf, u))
        if not meta:
            raise ValueError("no complete subframe in the block")
        fs_ = sorted({m[0] for m in meta})
        self.f0 = fs_[0]
        nF = fs_[-1] - fs_[0] + 1
        self.Y = np.zeros((nF, 10, self.nsym, self.n_sc), np.complex64)
        self.t = np.zeros((nF, 10, self.nsym))
        self.valid = np.zeros((nF, 10), bool)
        I = np.concatenate(starts)
        U = np.concatenate([m[2] for m in meta])
        idx = I[:, None] + np.arange(nfft)[None, :]
        seg = y[idx]
        if f_shift:                                      # raw IQ: mix the carrier to DC on the fly
            w = 2 * np.pi * f_shift / fs_s
            seg = seg * (np.exp(-1j * w * I)[:, None] * np.exp(-1j * w * np.arange(nfft))[None, :]).astype(
                np.complex64)
        X = sfft.fft(seg, axis=1, workers=2)[:, bins]
        frac = U - I                                     # window starts this many samples early
        X *= np.exp(2j * np.pi * np.outer(frac, kk) / nfft).astype(np.complex64)
        X = X.reshape(len(meta), self.nsym, self.n_sc)
        for j, (f, sf, u) in enumerate(meta):
            self.Y[f - self.f0, sf] = X[j]
            self.t[f - self.f0, sf] = u / fs_s
            self.valid[f - self.f0, sf] = True
        self.Y /= np.sqrt(nfft)
        self._U = U
        self.f_shift = f_shift

    def cp_cfo(self):
        """Coarse CFO (+-7.5 kHz) from the cyclic prefix of every demodulated symbol."""
        nfft = self.nfft
        cpn = int((144 if self.cp == "normal" else 512) * self.fs / F_REF)
        lo = int(round(cpn * 0.25))
        st = np.round(self._U).astype(np.int64) - cpn + lo
        st = st[(st >= 0) & (st + nfft + cpn < len(self.y))]
        idx = st[:, None] + np.arange(cpn - lo)[None, :]
        a = self.y[idx]
        b = self.y[idx + nfft]
        c = np.sum(np.conj(a) * b)
        return float(np.angle(c) * self.fs / (2 * np.pi * nfft))

    def apply_cfo(self, cfo_hz):
        """Common phase of a residual carrier offset, per symbol (ICI neglected: |cfo| << 15 kHz)."""
        self.Y *= np.exp(-2j * np.pi * cfo_hz * self.t)[..., None].astype(np.complex64)
        self.tim.cfo_hz += cfo_hz

    def subframes(self, sf_list=range(10)):
        for fi in range(self.Y.shape[0]):
            for sf in sf_list:
                if self.valid[fi, sf]:
                    yield fi, sf

    # ---------------------------------------------------------------- CRS based estimation
    def crs_ls(self, fi, sf, port, l):
        k, r = crs_pos(port, l, sf, self.tim.pci, self.n_rb, self.cp)
        return k, self.Y[fi, sf, l, k] * np.conj(r)

    def estimate_cfo(self, sfs=(0, 5), ports=(0, 1)):
        """Residual CFO from the phase of CRS between the same symbol of the two slots of a subframe
        (0.5 ms apart: unambiguous within +-1 kHz), summed over ports 0/1 (a port may be weak) and over
        the two CRS symbols of a slot. Returns (cfo_hz, coherence 0..1)."""
        ns = self.nsym // 2
        acc, den = 0j, 0.0
        for fi, sf in self.subframes(sfs):
            for p in ports:
                for l in (0, ns - 3):
                    _, h0 = self.crs_ls(fi, sf, p, l)
                    _, h1 = self.crs_ls(fi, sf, p, l + ns)
                    acc += np.sum(np.conj(h0) * h1)
                    den += np.sum(np.abs(h0) * np.abs(h1))
        return float(np.angle(acc) / (2 * np.pi * 0.5e-3 * self.tim.clock)), float(np.abs(acc) / (den + 1e-30))

    def cfo_alias(self, sfs=(0, 5), ports=(0, 1)):
        """The slot-spaced CRS estimate is ambiguous by multiples of 2 kHz. Resolve it from the CRS of
        symbols 0 and N_symb-3 of the same slot (~0.29 ms apart, frequency-interpolated onto each other):
        returns the 2 kHz multiple to add."""
        ns = self.nsym // 2
        acc = 0j
        for fi, sf in self.subframes(sfs):
            for p in ports:
                for slot in (0, ns):
                    ka, ha = self.crs_ls(fi, sf, p, slot)
                    kb, hb = self.crs_ls(fi, sf, p, slot + ns - 3)
                    hi = np.interp(kb, ka, ha.real) + 1j * np.interp(kb, ka, ha.imag)
                    acc += np.sum(np.conj(hi) * hb)
        dt = (ns - 3) * (N_REF + 144) / F_REF if self.cp == "normal" else (ns - 3) * (N_REF + 512) / F_REF
        fr = np.angle(acc) / (2 * np.pi * dt)
        return 2000.0 * round(fr / 2000.0), float(fr)

    def crs_snr_db(self, fi, sf, ports=(0, 1)):
        """Per-RE SNR from the CRS: noise from the difference of the same pilot in the two slots of the
        subframe (0.5 ms apart; static channel, CFO removed), signal from the pilot power."""
        ns = self.nsym // 2
        sig, noi = 0.0, 0.0
        for p in ports:
            for l in crs_symbols(p, self.cp)[:2]:
                _, h0 = self.crs_ls(fi, sf, p, l)
                _, h1 = self.crs_ls(fi, sf, p, l + ns)
                noi += np.mean(np.abs(h1 - h0) ** 2) / 2
                sig += np.mean(np.abs(h0) ** 2 + np.abs(h1) ** 2) / 2
        return float(10 * np.log10(max(sig - noi, 1e-12) / (noi + 1e-30)))

    def channel(self, fi, sf, port, smooth=2, time_avg=True):
        """Channel estimate H[l, k] of a port over one subframe: LS on CRS, linear phase (timing) removed,
        moving average over 2*smooth+1 pilots, linear interpolation in frequency and in time."""
        n_sc = self.n_sc
        ls = crs_symbols(port, self.cp)
        H_l = []
        kk = np.arange(n_sc)
        for l in ls:
            k, h = self.crs_ls(fi, sf, port, l)
            ph = np.angle(np.sum(np.conj(h[:-1]) * h[1:]))            # slope per 6 subcarriers
            rot = np.exp(-1j * ph * np.arange(len(h)))
            hs = h * rot
            if smooth:
                w = np.ones(2 * smooth + 1)
                hs = np.convolve(hs, w, "same") / np.convolve(np.ones(len(hs)), w, "same")
            hi = np.interp(kk, k, hs.real) + 1j * np.interp(kk, k, hs.imag)
            hi *= np.exp(1j * ph * (kk - k[0]) / 6.0)
            H_l.append(hi)
        H_l = np.array(H_l)
        if time_avg:                    # static channel over the subframe (CFO removed): average the CRS symbols
            return np.repeat(H_l.mean(0, keepdims=True), self.nsym, 0).astype(np.complex64)
        lt = np.array(ls, float)
        H = np.empty((self.nsym, n_sc), np.complex64)
        for l in range(self.nsym):
            j = np.searchsorted(lt, l)
            if j == 0:
                H[l] = H_l[0]
            elif j >= len(lt):
                H[l] = H_l[-1]
            else:
                a = (l - lt[j - 1]) / (lt[j] - lt[j - 1])
                H[l] = (1 - a) * H_l[j - 1] + a * H_l[j]
        return H


# ============================================================== transmit diversity combining (36.211 6.3.4.3)
def td_combine(r, H):
    """r: received REs in mapping order (M,), H: (P, M) channel per port. Returns soft symbols z (M,)
    whose real/imag parts are QPSK LLRs up to a common scale (maximum-ratio / Alamouti combining)."""
    P = H.shape[0]
    M = len(r)
    if P == 1:
        return np.conj(H[0]) * r
    z = np.zeros(M, complex)
    if P == 2:
        h0 = H[0, 0::2]
        h1 = H[1, 0::2]               # channel assumed equal on both REs of a pair: average them
        h0 = 0.5 * (H[0, 0::2] + H[0, 1::2])
        h1 = 0.5 * (H[1, 0::2] + H[1, 1::2])
        r0, r1 = r[0::2], r[1::2]
        z[0::2] = np.conj(h0) * r0 + h1 * np.conj(r1)
        z[1::2] = np.conj(h0) * r1 - h1 * np.conj(r0)
        return z
    # 4 ports: SFBC + FSTD, pairs (4i, 4i+1) on ports {0, 2}, (4i+2, 4i+3) on ports {1, 3}
    for off, (pa, pb) in ((0, (0, 2)), (2, (1, 3))):
        i0 = np.arange(off, M, 4)
        i1 = i0 + 1
        ha = 0.5 * (H[pa, i0] + H[pa, i1])
        hb = 0.5 * (H[pb, i0] + H[pb, i1])
        z[i0] = np.conj(ha) * r[i0] + hb * np.conj(r[i1])
        z[i1] = np.conj(ha) * r[i1] - hb * np.conj(r[i0])
    return z


def qpsk_llr(z):
    out = np.empty(2 * len(z))
    out[0::2] = z.real
    out[1::2] = z.imag
    return out


# ============================================================== PBCH (36.211 6.6, 36.212 5.3.1)
def pbch_re(cp, pci):
    """(l_sf, k72) of the PBCH REs of subframe 0 in mapping order (k first, then l), k72 relative to the
    72 central subcarriers. CRS positions of 4 ports are always skipped."""
    ns = symbols_per_slot(cp)
    out = []
    for l in range(4):
        l_sf = ns + l
        for k in range(72):
            reserved = (l in (0, 1) or (cp == "extended" and l == 3)) and (k - pci) % 3 == 0
            if not reserved:
                out.append((l_sf, k))
    return np.array(out)


ANT_MASK = {1: np.zeros(16, np.int8), 2: np.ones(16, np.int8), 4: np.tile([0, 1], 8).astype(np.int8)}
PHICH_NG = ("1/6", "1/2", "1", "2")


def parse_mib(a):
    a = np.asarray(a)
    bw = bits_to_int(a[0:3])
    return {"dl_bandwidth_n_rb": BW_N_RB[bw] if bw < 6 else None,
            "phich_duration": "extended" if a[3] else "normal",
            "phich_resource": PHICH_NG[bits_to_int(a[4:6])],
            "sfn_msb8": bits_to_int(a[6:14]),
            "spare_bits": "".join(map(str, a[14:24].tolist()))}


def pbch_encode(mib24, n_ports, pci, cp="normal"):
    """Transmitter side (synthetic tests): 24 MIB bits -> 4 frames x M_bit/4 scrambled bits."""
    crc = crc_bits(mib24, "16") ^ ANT_MASK[n_ports]
    d = cc_encode(np.r_[mib24, crc])
    m_bit = 1920 if cp == "normal" else 1728
    e = cc_rate_match(d, m_bit)
    return (e ^ gold(pci, m_bit)).reshape(4, -1)


def decode_mib(grid: Grid, port_hyp=(1, 2, 4)):
    """Decode the MIB from every complete subframe 0 of the grid. Frames are decoded singly first,
    then soft-combined within each 40 ms BCH period for weak cells. Returns dict or None."""
    tim = grid.tim
    pci, cp = tim.pci, tim.cp
    re = pbch_re(cp, pci)
    off = grid.n_sc // 2 - 36
    m_bit = 1920 if cp == "normal" else 1728
    c = 1 - 2 * gold(pci, m_bit).astype(np.float64)
    nper = m_bit // 4
    frames = [fi for fi, sf in grid.subframes((0,))]
    t0 = time.perf_counter()
    H_cache = {}
    best = None
    for P in port_hyp:
        llrs = {}
        for fi in frames:
            H = []
            for p in range(P):
                key = (fi, p)
                if key not in H_cache:
                    H_cache[key] = grid.channel(fi, 0, p)
                H.append(H_cache[key][re[:, 0], re[:, 1] + off])
            r = grid.Y[fi, 0, re[:, 0], re[:, 1] + off]
            z = td_combine(r, np.array(H))
            llr = qpsk_llr(z)
            llrs[fi] = llr / (np.mean(np.abs(llr)) + 1e-30)
        # single frames, each with its 4 possible positions in the 40 ms scrambling period
        for fi in frames:
            # the 480 (432) bits of a frame hold 4 copies of the 120-bit codeword: only the right
            # scrambling segment makes the copies agree, so Viterbi runs on the best one or two only
            cons = []
            for j in range(4):
                d = (llrs[fi] * c[j * nper:(j + 1) * nper])[:4 * 120].reshape(4, 120)
                cons.append(float(np.sum(d.sum(0) ** 2) - np.sum(d ** 2)))
            order = np.argsort(cons)[::-1]
            tries = order[:1] if cons[order[0]] > 2 * max(cons[order[1]], 1e-9) else order[:2]
            for j in tries:
                res = _try_bch(llrs[fi] * c[j * nper:(j + 1) * nper], P)
                if res is not None:
                    sfn = (res["sfn_msb8"] << 2) | j
                    out = dict(res, n_ports=P, sfn=sfn, frame_index=fi, frames_combined=1,
                               sfn_frame0=(sfn - (fi)) % 1024)
                    if best is None:
                        best = out
                        best["frames_ok"] = []
                    if best["n_ports"] == P:
                        best["frames_ok"].append((fi, sfn))
        if best is not None:
            break
        # soft combination over frames of the same BCH period
        for j0 in range(4):
            groups = {}
            for fi in frames:
                g, j = divmod(fi + j0, 4)
                groups.setdefault(g, []).append((fi, j))
            for g, mem in groups.items():
                if len(mem) < 2:
                    continue
                acc = sum(cc_rate_recover(llrs[fi] * c[j * nper:(j + 1) * nper], 40) for fi, j in mem)
                res = _try_bch_soft(acc, P)
                if res is not None:
                    fi, j = mem[0]
                    sfn = (res["sfn_msb8"] << 2) | j
                    best = dict(res, n_ports=P, sfn=sfn, frame_index=fi, frames_combined=len(mem),
                                sfn_frame0=(sfn - fi) % 1024, frames_ok=[(f, None) for f, _ in mem])
                    break
            if best is not None:
                break
        if best is not None:
            break
    if best is None:
        return None
    best["decode_ms"] = round((time.perf_counter() - t0) * 1e3, 1)
    return best


def _try_bch(llr, P):
    return _try_bch_soft(cc_rate_recover(llr, 40), P)


def _try_bch_soft(d3, P):
    a = viterbi_tb(d3)
    crc = crc_bits(a[:24], "16") ^ ANT_MASK[P]
    if np.array_equal(crc, a[24:]):
        # confidence: re-encode and measure agreement with the soft input
        ref = 1 - 2 * cc_encode(a).astype(float)
        agree = float(np.mean(np.sign(d3) == ref))
        out = parse_mib(a[:24])
        out["mib_bits"] = "".join(map(str, a[:24].tolist()))
        out["coded_bit_agreement"] = round(agree, 3)
        return out
    return None


# ============================================================== one-call front end
def front_end(ch, cell, n_rb=6, timing: CellTiming | None = None, sfs=(0, 5)):
    """Slice + timing + grid (subframes sfs only: 0 for PBCH, 5 for SIB1; CFO uses both) + residual CFO.
    Returns (grid, timings dict)."""
    tm = {}
    t = time.perf_counter()
    y, fs_s, nfft = slice_carrier(ch, cell["carrier_hz"], n_rb)
    tm["slice_ms"] = (time.perf_counter() - t) * 1e3
    t = time.perf_counter()
    if timing is None:
        timing = acquire(y, fs_s, nfft, cell)
    else:
        timing = CellTiming(**{**timing.__dict__, "cfo_hz": 0.0, "notes": list(timing.notes)})
    tm["timing_ms"] = (time.perf_counter() - t) * 1e3
    t = time.perf_counter()
    g = Grid(y, fs_s, nfft, n_rb, timing, sfs=sfs)
    tm["grid_ms"] = (time.perf_counter() - t) * 1e3
    t = time.perf_counter()
    g.apply_cfo(g.cp_cfo())
    for _ in range(2):
        cfo, q = g.estimate_cfo()
        g.apply_cfo(cfo)
    alias, fr = g.cfo_alias()
    if alias:
        g.apply_cfo(alias)
        g.tim.notes.append(f"CFO alias resolved: {alias:+.0f} Hz (within-slot CRS residual {fr:+.0f} Hz)")
    g.tim.notes.append(f"residual CFO {g.tim.cfo_hz:+.0f} Hz (CP then CRS), CRS slot coherence {q:.2f}")
    tm["cfo_ms"] = (time.perf_counter() - t) * 1e3
    return g, tm


def front_end_raw(x, fs, fc, cell, n_rb, timing: CellTiming, sfs=(0, 5)):
    """Grid straight from the block's IQ (no Channelizer slice): only the needed subframes' symbols are
    gathered, mixed to DC and transformed (nfft = fs / 15 kHz must be an integer, e.g. 4096 at 61.44 MSps).
    timing: from the narrow-band (MIB) front end, including its residual CFO. Returns (grid, timings)."""
    tm = {}
    nfft = int(round(fs / 15e3))
    if abs(nfft * 15e3 - fs) > 1e-3:
        raise ValueError("fs is not a multiple of 15 kHz")
    t = time.perf_counter()
    tim = CellTiming(**{**timing.__dict__, "notes": list(timing.notes)})
    g = Grid(x, fs, nfft, n_rb, tim, sfs=sfs, f_shift=cell["carrier_hz"] + timing.cfo_hz - fc)
    tm["grid_ms"] = (time.perf_counter() - t) * 1e3
    t = time.perf_counter()
    for _ in range(2):
        cfo, q = g.estimate_cfo()
        g.apply_cfo(cfo)
    alias, fr = g.cfo_alias()
    if alias:
        g.apply_cfo(alias)
    g.tim.notes.append(f"full-band grid from raw IQ ({nfft}-point FFT per symbol), CRS slot coherence {q:.2f}")
    tm["cfo_ms"] = (time.perf_counter() - t) * 1e3
    return g, tm
