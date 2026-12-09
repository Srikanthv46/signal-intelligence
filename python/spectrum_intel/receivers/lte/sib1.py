"""LTE SIB1 decoder: PCFICH -> PHICH/PDCCH REGs -> DCI 1A/1C (SI-RNTI) -> PDSCH -> turbo -> SIB1 (bench code).

Implemented from 3GPP TS 36.211 (6.7 PCFICH, 6.9 PHICH mapping, 6.8 PDCCH, 6.2.3 VRB->PRB, 6.3/6.4 PDSCH),
TS 36.212 (5.3.4 CFI, 5.3.3 DCI formats 1A/1C, 5.1.3.2 turbo code + QPP interleaver, 5.1.4.1 rate matching),
TS 36.213 (7.1.6.3 resource allocation type 2, 7.1.7 TBS tables, 9.1.1 common search space),
TS 36.321 5.3.1 (SIB1 redundancy version) and TS 36.331 (SystemInformationBlockType1, UPER).
numpy/scipy only; no third-party decoder code.

Usage (see run_sib1.py):
    grid6, _ = lte_mib.front_end(ch, cell, n_rb=6);  mib = lte_mib.decode_mib(grid6)
    out = decode_sib1(ch, cell, mib, grid6)
"""
from __future__ import annotations

import math
import time

import numpy as np

from . import pbch as M
from spectrum_intel.core.seq3gpp import gold

SI_RNTI = 0xFFFF

# ============================================================== tables (copied from the specifications)
# 36.212 Table 5.1.3-3: K -> (f1, f2)
QPP = {40: (3, 10), 48: (7, 12), 56: (19, 42), 64: (7, 16), 72: (7, 18), 80: (11, 20), 88: (5, 22), 96: (11, 24),
       104: (7, 26), 112: (41, 84), 120: (103, 90), 128: (15, 32), 136: (9, 34), 144: (17, 108), 152: (9, 38),
       160: (21, 120), 168: (101, 84), 176: (21, 44), 184: (57, 46), 192: (23, 48), 200: (13, 50), 208: (27, 52),
       216: (11, 36), 224: (27, 56), 232: (85, 58), 240: (29, 60), 248: (33, 62), 256: (15, 32), 264: (17, 198),
       272: (33, 68), 280: (103, 210), 288: (19, 36), 296: (19, 74), 304: (37, 76), 312: (19, 78), 320: (21, 120),
       328: (21, 82), 336: (115, 84), 344: (193, 86), 352: (21, 44), 360: (133, 90), 368: (81, 46), 376: (45, 94),
       384: (23, 48), 392: (243, 98), 400: (151, 40), 408: (155, 102), 416: (25, 52), 424: (51, 106), 432: (47, 72),
       440: (91, 110), 448: (29, 168), 456: (29, 114), 464: (247, 58), 472: (29, 118), 480: (89, 180),
       488: (91, 122), 496: (157, 62), 504: (55, 84), 512: (31, 64), 528: (17, 66), 544: (35, 68), 560: (227, 420),
       576: (65, 96), 592: (19, 74), 608: (37, 76), 624: (41, 234), 640: (39, 80), 656: (185, 82), 672: (43, 252),
       688: (21, 86), 704: (155, 44), 720: (79, 120), 736: (139, 92), 752: (23, 94), 768: (217, 48), 784: (25, 98),
       800: (17, 80), 816: (127, 102), 832: (25, 52), 848: (239, 106), 864: (17, 48), 880: (137, 110),
       896: (215, 112), 912: (29, 114), 928: (15, 58), 944: (147, 118), 960: (29, 60), 976: (59, 122),
       992: (65, 124), 1008: (55, 84), 1024: (31, 64), 1056: (17, 66), 1088: (171, 204), 1120: (67, 140),
       1152: (35, 72), 1184: (19, 74), 1216: (39, 76), 1248: (19, 78), 1280: (199, 240), 1312: (21, 82),
       1344: (211, 252), 1376: (21, 86), 1408: (43, 88), 1440: (149, 60), 1472: (45, 92), 1504: (49, 846),
       1536: (71, 48), 1568: (13, 28), 1600: (17, 80), 1632: (25, 102), 1664: (183, 104), 1696: (55, 954),
       1728: (127, 96), 1760: (27, 110), 1792: (29, 112), 1824: (29, 114), 1856: (57, 116), 1888: (45, 354),
       1920: (31, 120), 1952: (59, 610), 1984: (185, 124), 2016: (113, 420), 2048: (31, 64), 2112: (17, 66),
       2176: (171, 136), 2240: (209, 420), 2304: (253, 216), 2368: (367, 444), 2432: (265, 456), 2496: (181, 468),
       2560: (39, 80), 2624: (27, 164), 2688: (127, 504), 2752: (143, 172), 2816: (43, 88), 2880: (29, 300),
       2944: (45, 92), 3008: (157, 188), 3072: (47, 96), 3136: (13, 28), 3200: (111, 240), 3264: (443, 204),
       3328: (51, 104), 3392: (51, 212), 3456: (451, 192), 3520: (257, 220), 3584: (57, 336), 3648: (313, 228),
       3712: (271, 232), 3776: (179, 236), 3840: (331, 120), 3904: (363, 244), 3968: (375, 248), 4032: (127, 168),
       4096: (31, 64), 4160: (33, 130), 4224: (43, 264), 4288: (33, 134), 4352: (477, 408), 4416: (35, 138),
       4480: (233, 280), 4544: (357, 142), 4608: (337, 480), 4672: (37, 146), 4736: (71, 444), 4800: (71, 120),
       4864: (37, 152), 4928: (39, 462), 4992: (127, 234), 5056: (39, 158), 5120: (39, 80), 5184: (31, 96),
       5248: (113, 902), 5312: (41, 166), 5376: (251, 336), 5440: (43, 170), 5504: (21, 86), 5568: (43, 174),
       5632: (45, 176), 5696: (45, 178), 5760: (161, 120), 5824: (89, 182), 5888: (323, 184), 5952: (47, 186),
       6016: (23, 94), 6080: (47, 190), 6144: (263, 480)}
K_LIST = sorted(QPP)

# 36.213 Table 7.1.7.2.1-1, columns N_PRB = 2 and 3 (DCI 1A with SI/P/RA-RNTI uses N_PRB^1A in {2, 3})
TBS_1A = {2: [32, 56, 72, 104, 120, 144, 176, 224, 256, 296, 328, 376, 440, 488, 552, 600, 632, 696, 776, 840, 904,
              1000, 1064, 1128, 1192, 1256, 1480],
          3: [56, 88, 144, 176, 208, 224, 256, 328, 392, 456, 504, 584, 680, 744, 840, 904, 968, 1064, 1160, 1288,
              1384, 1480, 1608, 1736, 1800, 1864, 2216]}
# 36.213 Table 7.1.7.2.3-1 (DCI 1C)
TBS_1C = [40, 56, 72, 120, 136, 144, 176, 208, 224, 256, 280, 296, 328, 336, 392, 488, 552, 600, 632, 696, 776, 840,
          904, 1000, 1064, 1128, 1224, 1288, 1384, 1480, 1608, 1736]

# 36.211 Table 6.2.3.2-1 (N_gap,1, N_gap,2)
def n_gap(n_rb, gap2=False):
    if n_rb <= 10:
        g = (math.ceil(n_rb / 2), None)
    elif n_rb == 11:
        g = (4, None)
    elif n_rb <= 19:
        g = (8, None)
    elif n_rb <= 26:
        g = (12, None)
    elif n_rb <= 44:
        g = (18, None)
    elif n_rb <= 49:
        g = (27, None)
    elif n_rb <= 63:
        g = (27, 9)
    elif n_rb <= 79:
        g = (32, 16)
    else:
        g = (48, 16)
    return g[1] if gap2 else g[0]


def rbg_size(n_rb):
    return 1 if n_rb <= 10 else 2 if n_rb <= 26 else 3 if n_rb <= 63 else 4


CFI_CW = {c: np.resize(np.array(p, np.int8), 32) for c, p in ((1, [0, 1, 1]), (2, [1, 0, 1]), (3, [1, 1, 0]))}
NG = {"1/6": 1 / 6, "1/2": 0.5, "1": 1.0, "2": 2.0}
TDD_MI_SF5 = (2, 0, 0, 0, 0, 0, 1)        # Table 6.9-1, subframe 5, UL/DL configurations 0..6


# ============================================================== control region geometry
def reg_size(l, n_ports, cp):
    """Subcarriers spanned by a REG in control symbol l (6 where CRS are present, else 4). For REG mapping a
    single-port cell is treated as two-port (36.211 6.2.4)."""
    nsym = M.symbols_per_slot(cp)
    if l == 0 or (n_ports == 4 and l == 1) or (cp == "extended" and n_ports == 4 and l == 1):
        return 6
    if cp == "extended" and l == nsym - 3:
        return 6
    return 4


def reg_res(k0, l, n_ports, cp, pci):
    """The 4 data subcarriers of the REG starting at k0 in symbol l."""
    sz = reg_size(l, n_ports, cp)
    k = np.arange(k0, k0 + sz)
    if sz == 6:
        k = k[(k - pci) % 3 != 0]
    return k


def pcfich_regs(n_rb, pci):
    kbar = 6 * (pci % (2 * n_rb))
    n_sc = 12 * n_rb
    return [(kbar + (i * n_rb // 2) * 6) % n_sc for i in range(4)]


def phich_regs(n_rb, pci, ng, duration, cp, n_ports, m_i=1):
    """(l, k0) of every PHICH REG in mapping-unit order (36.211 6.9.3, normal CP)."""
    ngroup = math.ceil(NG[ng] * n_rb / 8)
    if cp == "extended":
        ngroup *= 2
    n_units = ngroup * m_i if cp == "normal" else ngroup * m_i // 2
    pcf = set(pcfich_regs(n_rb, pci))
    nsyms = 1 if duration == "normal" else 3
    avail = {}
    for l in range(nsyms):
        sz = reg_size(l, n_ports, cp)
        avail[l] = [k for k in range(0, 12 * n_rb, sz) if not (l == 0 and k in pcf)]
    n0 = len(avail[0])
    out = []
    for mp in range(n_units):
        for i in range(3):
            li = 0 if duration == "normal" else i
            nl = len(avail[li])
            ni = (pci * nl // n0 + mp + (i * nl) // 3) % nl
            out.append((li, avail[li][ni]))
    return out


def pdcch_regs(n_rb, pci, n_sym, n_ports, cp, phich):
    """Control-region REGs available to the PDCCH, in mapping order (k first loop, l inner)."""
    used = {(0, k) for k in pcfich_regs(n_rb, pci)} | set(phich)
    sizes = [reg_size(l, n_ports, cp) for l in range(n_sym)]
    out = []
    for k in range(12 * n_rb):
        for l in range(n_sym):
            if k % sizes[l] == 0 and (l, k) not in used:
                out.append((l, k))
    return out


# ============================================================== DCI formats
def ceil_log2(n):
    return int(math.ceil(math.log2(n))) if n > 1 else 0


AMBIG = {12, 14, 16, 20, 24, 26, 32, 40, 44, 56}


def dci_sizes(n_rb, duplex):
    """Nominal (1A, 1C) payload sizes for the common search space (no carrier indicator)."""
    rba = ceil_log2(n_rb * (n_rb + 1) / 2)
    tdd = duplex == "TDD"
    f1a = 1 + 1 + rba + 5 + (4 if tdd else 3) + 1 + 2 + 2 + (2 if tdd else 0)
    f0 = 1 + 1 + rba + 5 + 1 + 2 + 3 + 1 + (2 if tdd else 0)
    s1a = max(f1a, f0)
    if s1a in AMBIG:
        s1a += 1
    nstep = 2 if n_rb < 50 else 4
    nv = 2 * min(n_gap(n_rb), n_rb - n_gap(n_rb)) // nstep
    s1c = (1 if n_rb >= 50 else 0) + ceil_log2(nv * (nv + 1) / 2) + 5
    return s1a, s1c


def riv_decode(riv, n):
    L1, s = divmod(riv, n)
    L = L1 + 1
    if s + L > n:                           # second branch of the RIV definition
        L = n - L1 + 1
        s = n - 1 - s
    return s, L


def parse_1a(a, n_rb, duplex):
    a = list(map(int, a))
    p = 0

    def take(n):
        nonlocal p
        v = M.bits_to_int(a[p:p + n]) if n else 0
        p += n
        return v
    f = {"format": "1A"}
    f["flag_1a"] = take(1)
    f["distributed"] = take(1)
    rba = ceil_log2(n_rb * (n_rb + 1) / 2)
    f["riv"] = take(rba)
    f["mcs"] = take(5)
    f["harq"] = take(4 if duplex == "TDD" else 3)
    f["ndi_or_gap"] = take(1)
    f["rv"] = take(2)
    f["tpc"] = take(2)
    if duplex == "TDD":
        f["dai"] = take(2)
    f["n_prb_1a"] = 3 if (f["tpc"] & 1) else 2
    f["gap2"] = bool(f["distributed"] and n_rb >= 50 and f["ndi_or_gap"])
    nvrb = vrb_count(n_rb, f["distributed"], f["gap2"])
    s, L = riv_decode(f["riv"], n_rb)
    f["vrb_start"], f["n_vrb"] = s, L
    f["ok"] = f["flag_1a"] == 1 and s + L <= (nvrb if f["distributed"] else n_rb) and f["mcs"] <= 26
    if f["ok"]:
        f["tbs"] = TBS_1A[f["n_prb_1a"]][f["mcs"]]
    return f


def parse_1c(a, n_rb):
    a = list(map(int, a))
    p = 0

    def take(n):
        nonlocal p
        v = M.bits_to_int(a[p:p + n]) if n else 0
        p += n
        return v
    f = {"format": "1C", "distributed": 1}
    f["gap2"] = bool(take(1)) if n_rb >= 50 else False
    nstep = 2 if n_rb < 50 else 4
    nv1 = 2 * min(n_gap(n_rb), n_rb - n_gap(n_rb)) // nstep
    f["riv"] = take(ceil_log2(nv1 * (nv1 + 1) / 2))
    f["mcs"] = take(5)
    nvrb = vrb_count(n_rb, 1, f["gap2"])
    nv = nvrb // nstep
    s, L = riv_decode(f["riv"], nv)
    f["vrb_start"], f["n_vrb"] = s * nstep, L * nstep
    f["rv"] = None
    f["ok"] = f["vrb_start"] + f["n_vrb"] <= nvrb
    f["tbs"] = TBS_1C[f["mcs"]]
    return f


def vrb_count(n_rb, distributed, gap2):
    if not distributed:
        return n_rb
    g = n_gap(n_rb, gap2)
    if not gap2:
        return 2 * min(g, n_rb - g)
    return (n_rb // (2 * g)) * 2 * g


def vrb_to_prb(vrbs, n_rb, distributed, gap2):
    """PRB of each VRB in (even slot, odd slot), 36.211 6.2.3.2."""
    vrbs = np.asarray(vrbs)
    if not distributed:
        return vrbs, vrbs
    g = n_gap(n_rb, gap2)
    nvrb = vrb_count(n_rb, 1, gap2)
    nt = nvrb if not gap2 else 2 * g
    P = rbg_size(n_rb)
    nrow = math.ceil(nt / (4 * P)) * P
    nnull = 4 * nrow - nt
    out0, out1 = [], []
    for v in vrbs.tolist():
        nv = v % nt
        base = nt * (v // nt)
        p1 = 2 * nrow * (nv % 2) + nv // 2 + base
        p2 = nrow * (nv % 4) + nv // 4 + base
        if nnull and nv >= nt - nnull and nv % 2 == 1:
            e = p1 - nrow
        elif nnull and nv >= nt - nnull and nv % 2 == 0:
            e = p1 - nrow + nnull // 2
        elif nnull and nv < nt - nnull and nv % 4 >= 2:
            e = p2 - nnull // 2
        else:
            e = p2
        o = (e - base + nt // 2) % nt + base
        res = []
        for t in (e, o):
            res.append(t if t - base < nt // 2 else t + g - nt // 2)
        out0.append(res[0])
        out1.append(res[1])
    return np.array(out0), np.array(out1)


# ============================================================== turbo code (36.212 5.1.3.2)
def qpp(K):
    f1, f2 = QPP[K]
    i = np.arange(K, dtype=np.int64)
    return (f1 * i + f2 * i * i) % K


def _rsc_tables():
    """8-state RSC g0 = 1 + D^2 + D^3 (feedback), g1 = 1 + D + D^3. State s = (s1 s2 s3) as s1*4+s2*2+s3,
    s1 the most recent register. Returns next[s, u], par[s, u]."""
    nxt = np.zeros((8, 2), np.int64)
    par = np.zeros((8, 2), np.int64)
    for s in range(8):
        s1, s2, s3 = (s >> 2) & 1, (s >> 1) & 1, s & 1
        for u in (0, 1):
            a = u ^ s2 ^ s3
            par[s, u] = a ^ s1 ^ s3
            nxt[s, u] = (a << 2) | (s1 << 1) | s2
    return nxt, par


RSC_NEXT, RSC_PAR = _rsc_tables()


def _rsc_encode(c):
    s = 0
    z = np.zeros(len(c), np.int8)
    for k, u in enumerate(np.asarray(c).tolist()):
        z[k] = RSC_PAR[s, u]
        s = RSC_NEXT[s, u]
    xt, zt = [], []
    for _ in range(3):                         # termination: input = feedback so the register empties
        s2, s3 = (s >> 1) & 1, s & 1
        u = s2 ^ s3
        xt.append(u)
        zt.append(RSC_PAR[s, u])
        s = RSC_NEXT[s, u]
    assert s == 0
    return z, xt, zt


def turbo_encode(c):
    """c: K bits (filler bits as 0). Returns d (3, K+4)."""
    K = len(c)
    c = np.asarray(c, np.int8)
    z, xt, zt = _rsc_encode(c)
    zp, xpt, zpt = _rsc_encode(c[qpp(K)])
    d = np.zeros((3, K + 4), np.int8)
    d[0, :K], d[1, :K], d[2, :K] = c, z, zp
    d[0, K:] = [xt[0], zt[1], xpt[0], zpt[1]]
    d[1, K:] = [zt[0], xt[2], zpt[0], xpt[2]]
    d[2, K:] = [xt[1], zt[2], xpt[1], zpt[2]]
    return d


# predecessor tables for the backward-looking alpha recursion
_PREV = [[(s, u) for s in range(8) for u in (0, 1) if RSC_NEXT[s, u] == t] for t in range(8)]
_PS = np.array([[p[0] for p in _PREV[t]] for t in range(8)])          # [8, 2]
_PU = np.array([[p[1] for p in _PREV[t]] for t in range(8)])
_PP = RSC_PAR[_PS, _PU]


_NEG = -1e9
_FORCED = np.full((8, 2), _NEG)
_FORCED[0, 0] = 0.0                    # padding steps that keep the encoder in state 0


def _maxlog_map(ls, lp, la, tail_s, tail_p, W=None, ov=24):
    """One constituent max-log-MAP decoder, LLR > 0 = bit 0.

    ls/lp/la: systematic, parity, a-priori LLRs (K,); tail_s/tail_p: LLRs of the 3 termination steps.
    The forward and backward recursions run window-parallel (windows of W steps, each started ov steps
    early from equiprobable states; the first/last windows start from the known zero state), so the Python
    loop has W + ov steps whatever K is. Returns the a-posteriori LLR of the K information bits."""
    K = len(ls)
    Ls = np.r_[ls + la, tail_s]
    Lp = np.r_[lp, tail_p]
    T = K + 3
    if W is None:
        W = max(16, -(-T // 32))
    su = np.array([1.0, -1.0])
    sp = 1.0 - 2 * RSC_PAR                                                          # [8, 2]
    g = 0.5 * (Ls[:, None, None] * su[None, None, :] + Lp[:, None, None] * sp[None, :, :])   # [T, 8, 2]
    nw = -(-T // W)
    span = nw * W
    gp = np.empty((ov + span + ov, 8, 2))
    gp[:ov] = _FORCED
    gp[ov:ov + T] = g
    gp[ov + T:] = _FORCED
    Gf0, Gf1 = gp[:, _PS[:, 0], _PU[:, 0]], gp[:, _PS[:, 1], _PU[:, 1]]           # [time, 8 next states]
    Gb0, Gb1 = gp[:, :, 0], gp[:, :, 1]
    ps0, ps1 = _PS[:, 0], _PS[:, 1]
    nx0, nx1 = RSC_NEXT[:, 0], RSC_NEXT[:, 1]
    starts = np.arange(nw) * W
    A = np.zeros((nw, 8))
    A[0] = _NEG
    A[0, 0] = 0.0
    alpha = np.empty((W, nw, 8))
    for j in range(ov + W):
        if j >= ov:
            alpha[j - ov] = A
        t = starts + j                                                              # padded time index
        A = np.maximum(A[:, ps0] + Gf0[t], A[:, ps1] + Gf1[t])
        A -= A[:, :1]
    ends = starts + W + ov
    B = np.zeros((nw, 8))
    B[ends >= T] = _NEG
    B[ends >= T, 0] = 0.0
    beta = np.empty((W + 1, nw, 8))
    for j in range(ov + W):
        if j == ov:
            beta[W] = B
        t = ends - 1 - j + ov
        B = np.maximum(Gb0[t] + B[:, nx0], Gb1[t] + B[:, nx1])
        B -= B[:, :1]
        if j >= ov:
            beta[W - 1 - (j - ov)] = B
    alpha = alpha.transpose(1, 0, 2).reshape(-1, 8)[:T]
    beta_next = beta[1:].transpose(1, 0, 2).reshape(-1, 8)[:T]
    m0 = alpha + g[:, :, 0] + beta_next[:, nx0]
    m1 = alpha + g[:, :, 1] + beta_next[:, nx1]
    return (m0.max(1) - m1.max(1))[:K]


def _maxlog_map_ref(ls, lp, la, tail_s, tail_p):
    """Straightforward full-length max-log-MAP (reference for the windowed one)."""
    K = len(ls)
    Ls = np.r_[ls + la, tail_s]
    Lp = np.r_[lp, tail_p]
    T = K + 3
    su = np.array([1.0, -1.0])
    sp = 1.0 - 2 * RSC_PAR
    g = 0.5 * (Ls[:, None, None] * su[None, None, :] + Lp[:, None, None] * sp[None, :, :])
    A = np.full((T + 1, 8), _NEG)
    A[0, 0] = 0.0
    for t in range(T):
        A[t + 1] = (A[t][_PS] + g[t][_PS, _PU]).max(1)
        A[t + 1] -= A[t + 1].max()
    B = np.full(8, _NEG)
    B[0] = 0.0
    out = np.zeros(K)
    for t in range(T - 1, -1, -1):
        m = A[t][:, None] + g[t] + B[RSC_NEXT]
        if t < K:
            out[t] = m[:, 0].max() - m[:, 1].max()
        B = (g[t] + B[RSC_NEXT]).max(1)
        B -= B.max()
    return out


def turbo_decode(d_llr, K, F=0, n_iter=8, crc_check=None, mapfn=None):
    """d_llr (3, K+4) channel LLRs (LLR > 0 = bit 0, 0 = punctured). F filler bits (known 0).
    crc_check(bits) -> bool stops early. Returns (bits, iterations used, crc_ok)."""
    pi = qpp(K)
    big = 1e3
    xs = d_llr[0, :K].copy()
    xs[:F] = big
    z1 = d_llr[1, :K]
    z2 = d_llr[2, :K]
    t1s = np.array([d_llr[0, K], d_llr[2, K], d_llr[1, K + 1]])
    t1p = np.array([d_llr[1, K], d_llr[0, K + 1], d_llr[2, K + 1]])
    t2s = np.array([d_llr[0, K + 2], d_llr[2, K + 2], d_llr[1, K + 3]])
    t2p = np.array([d_llr[1, K + 2], d_llr[0, K + 3], d_llr[2, K + 3]])
    la = np.zeros(K)
    bits = None
    mapfn = mapfn or _maxlog_map
    for it in range(1, n_iter + 1):
        post1 = mapfn(xs, z1, la, t1s, t1p)
        ext1 = 0.7 * (post1 - xs - la)                            # scaled extrinsic (max-log correction)
        la2 = ext1[pi]
        post2 = mapfn(xs[pi], z2, la2, t2s, t2p)
        ext2 = 0.7 * (post2 - xs[pi] - la2)
        la = np.zeros(K)
        la[pi] = ext2
        post = np.zeros(K)
        post[pi] = post2
        bits = (post < 0).astype(np.int8)
        if crc_check is not None and crc_check(bits):
            return bits, it, True
    return bits, n_iter, False


# ============================================================== turbo rate matching (36.212 5.1.4.1)
# 36.212 Table 5.1.4-1 (turbo sub-block interleaver; the convolutional one, Table 5.1.4-2, differs)
P_TC = np.array([0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
                 1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31])


def turbo_rm_index(K, E, rv, F=0, n_cb=None):
    """Flat indices into d (3*(K+4)) of the E transmitted bits for redundancy version rv."""
    D = K + 4
    C = 32
    R = -(-D // C)
    KP = R * C
    ND = KP - D
    y = np.r_[-np.ones(ND, np.int64), np.arange(D)]
    Y = y.reshape(R, C)[:, P_TC]
    v01 = Y.T.reshape(-1)
    k = np.arange(KP)
    pi2 = (P_TC[k // R] + C * (k % R) + 1) % KP
    v2 = y[pi2]
    null01 = (v01 < 0) | ((v01 >= 0) & (v01 < F))
    w = np.empty(3 * KP, np.int64)
    w[:KP] = np.where(null01, -1, v01)
    w[KP::2] = np.where(null01, -1, D + v01)
    w[KP + 1::2] = np.where(v2 < 0, -1, 2 * D + v2)
    kw = 3 * KP
    n_cb = kw if n_cb is None else min(n_cb, kw)
    k0 = R * (2 * math.ceil(n_cb / (8 * R)) * rv + 2)
    out = np.empty(E, np.int64)
    j, n = 0, 0
    while n < E:
        v = w[(k0 + j) % n_cb]
        if v >= 0:
            out[n] = v
            n += 1
        j += 1
    return out


def code_block_params(tbs):
    """Single code block only (B <= 6144): returns (K, F)."""
    B = tbs + 24
    if B > 6144:
        raise ValueError("TB needs segmentation (not implemented)")
    K = next(k for k in K_LIST if k >= B)
    return K, K - B


# ============================================================== SIB1 (36.331, UPER)
class _Bits:
    def __init__(self, bits):
        self.b = list(map(int, bits))
        self.p = 0

    def u(self, n):
        v = M.bits_to_int(self.b[self.p:self.p + n]) if n else 0
        if self.p + n > len(self.b):
            raise ValueError("SIB1 truncated")
        self.p += n
        return v


SIB_TYPES = ["sibType3", "sibType4", "sibType5", "sibType6", "sibType7", "sibType8", "sibType9", "sibType10",
             "sibType11", "sibType12", "sibType13", "sibType14", "sibType15", "sibType16", "sibType17", "sibType18"]
# extension values (36.331 Rel-15/16: ..., sibType19-v1250, sibType20-v1310, sibType21-v1430, sibType24-v1530,
# sibType25-v1530, sibType26-v1530, sibType26a-v1610); v14 lists only the first three
SIB_TYPES_EXT = ["sibType19", "sibType20", "sibType21", "sibType24", "sibType25", "sibType26", "sibType26a"]


def parse_sib1(bits):
    """BCCH-DL-SCH-Message carrying SystemInformationBlockType1 -> dict (first fields of Rel-8 SIB1)."""
    r = _Bits(bits)
    if r.u(1) != 0:
        return {"message": "messageClassExtension"}
    if r.u(1) != 1:
        return {"message": "SystemInformation (not SIB1)"}
    out = {"message": "SystemInformationBlockType1"}
    opt_pmax, opt_tdd, opt_nce = r.u(1), r.u(1), r.u(1)
    opt_csg = r.u(1)
    n_plmn = r.u(3) + 1
    plmns = []
    mcc_prev = None
    for _ in range(n_plmn):
        has_mcc = r.u(1)
        mcc = "".join(str(r.u(4)) for _ in range(3)) if has_mcc else mcc_prev
        n_mnc = 2 + r.u(1)
        mnc = "".join(str(r.u(4)) for _ in range(n_mnc))
        reserved = r.u(1) == 0
        plmns.append({"mcc": mcc, "mnc": mnc, "cellReservedForOperatorUse": reserved})
        mcc_prev = mcc
    out["plmn_identity_list"] = plmns
    tac = r.u(16)
    out["tracking_area_code"] = tac
    cid = r.u(28)
    out["cell_identity"] = cid
    out["enb_id"] = cid >> 8
    out["cell_id_in_enb"] = cid & 0xFF
    out["cell_barred"] = "barred" if r.u(1) == 0 else "notBarred"
    out["intra_freq_reselection"] = "allowed" if r.u(1) == 0 else "notAllowed"
    out["csg_indication"] = bool(r.u(1))
    if opt_csg:
        out["csg_identity"] = r.u(27)
    opt_off = r.u(1)
    out["q_rx_lev_min_dbm"] = 2 * (r.u(6) - 70)
    if opt_off:
        out["q_rx_lev_min_offset_db"] = 2 * (r.u(3) + 1)
    if opt_pmax:
        out["p_max_dbm"] = r.u(6) - 30
    out["freq_band_indicator"] = r.u(6) + 1
    n_si = r.u(5) + 1
    sched = []
    for _ in range(n_si):
        per = 8 << r.u(3)
        n_map = r.u(5)
        sibs = []
        for _ in range(n_map):
            ext = r.u(1)
            if ext:                     # extension value: normally-small non-negative whole number
                small = r.u(1)
                v = r.u(6) if small == 0 else None
                sibs.append(SIB_TYPES_EXT[v] if v is not None and v < len(SIB_TYPES_EXT) else f"sibType-ext{v}")
            else:
                sibs.append(SIB_TYPES[r.u(4)])
        sched.append({"si_periodicity_rf": per, "sibs": ["sibType2"] + sibs if not sched else sibs})
    out["scheduling_info_list"] = sched
    if opt_tdd:
        out["tdd_config"] = {"subframe_assignment": r.u(3), "special_subframe_patterns": r.u(4)}
    out["si_window_length_ms"] = (1, 2, 5, 10, 15, 20, 40)[r.u(3)]
    out["system_info_value_tag"] = r.u(5)
    out["non_critical_extension_present"] = bool(opt_nce)
    out["bits_parsed"] = r.p
    return out


def encode_sib1(f):
    """Inverse of parse_sib1 (synthetic tests): dict -> bit list."""
    b = []

    def put(v, n):
        b.extend(M.int_to_bits(v, n).tolist())
    put(0, 1)
    put(1, 1)
    put(1 if "p_max_dbm" in f else 0, 1)
    put(1 if "tdd_config" in f else 0, 1)
    put(0, 1)
    put(0, 1)
    put(len(f["plmn_identity_list"]) - 1, 3)
    for p in f["plmn_identity_list"]:
        put(1, 1)
        for ch in p["mcc"]:
            put(int(ch), 4)
        put(len(p["mnc"]) - 2, 1)
        for ch in p["mnc"]:
            put(int(ch), 4)
        put(0 if p["cellReservedForOperatorUse"] else 1, 1)
    put(f["tracking_area_code"], 16)
    put(f["cell_identity"], 28)
    put(0 if f["cell_barred"] == "barred" else 1, 1)
    put(0 if f["intra_freq_reselection"] == "allowed" else 1, 1)
    put(int(f["csg_indication"]), 1)
    put(0, 1)
    put(f["q_rx_lev_min_dbm"] // 2 + 70, 6)
    if "p_max_dbm" in f:
        put(f["p_max_dbm"] + 30, 6)
    put(f["freq_band_indicator"] - 1, 6)
    put(len(f["scheduling_info_list"]) - 1, 5)
    for i, s in enumerate(f["scheduling_info_list"]):
        put(int(math.log2(s["si_periodicity_rf"] // 8)), 3)
        sibs = s["sibs"][1:] if i == 0 else s["sibs"]
        put(len(sibs), 5)
        for t in sibs:
            put(0, 1)
            put(SIB_TYPES.index(t), 4)
    if "tdd_config" in f:
        put(f["tdd_config"]["subframe_assignment"], 3)
        put(f["tdd_config"]["special_subframe_patterns"], 4)
    put((1, 2, 5, 10, 15, 20, 40).index(f["si_window_length_ms"]), 3)
    put(f["system_info_value_tag"], 5)
    return b


# ============================================================== receiver
def _cfi(grid, fi, sf, Hs, n_ports):
    pci, n_rb, cp = grid.tim.pci, grid.n_rb, grid.cp
    regs = pcfich_regs(n_rb, pci)
    ks = np.concatenate([reg_res(k, 0, n_ports, cp, pci) for k in regs])
    r = grid.Y[fi, sf, 0, ks]
    z = M.td_combine(r, np.array([H[0, ks] for H in Hs]))
    llr = M.qpsk_llr(z)
    c = 1 - 2 * gold((sf + 1) * (2 * pci + 1) * 512 + pci, 32).astype(float)
    llr = llr * c
    scores = {cfi: float(np.dot(llr, 1 - 2 * cw.astype(float))) for cfi, cw in CFI_CW.items()}
    best = max(scores, key=scores.get)
    s = sorted(scores.values())
    return best, scores, (s[-1] - s[-2]) / (np.sum(np.abs(llr)) + 1e-30)


def _pdcch_llr(grid, fi, sf, Hs, n_ports, n_sym, phich):
    pci, n_rb, cp = grid.tim.pci, grid.n_rb, grid.cp
    regs = pdcch_regs(n_rb, pci, n_sym, n_ports, cp, phich)
    ls = np.repeat([l for l, k in regs], 4)
    ks = np.concatenate([reg_res(k, l, n_ports, cp, pci) for l, k in regs])
    r = grid.Y[fi, sf, ls, ks]
    z = M.td_combine(r, np.array([H[ls, ks] for H in Hs]))      # quadruplets stay together: pairs within a REG
    q = z.reshape(-1, 4)                                          # received quadruplets w_bar(m)
    Mq = len(q)
    # undo the cyclic shift w_bar(i) = w((i + N_ID) mod Mq) and the sub-block interleaver
    w = np.empty_like(q)
    w[(np.arange(Mq) + pci) % Mq] = q
    perm = M.subblock_perm(Mq)
    perm = perm[perm >= 0]
    zq = np.empty_like(q)
    zq[perm] = w
    llr = M.qpsk_llr(zq.reshape(-1))
    c = 1 - 2 * gold(sf * 512 + pci, len(llr)).astype(float)
    return llr * c, Mq // 9


def _search_dci(llr, n_cce, n_rb, duplex, rnti=SI_RNTI):
    """Blind decoding in the common search space (36.213 9.1.1: CCEs 0..15, 4 candidates at aggregation 4,
    2 at 8). The nominal 1A/1C sizes are tried on every candidate first, then sizes +-1/2 (format 0
    alignment and release-dependent fields), each confirmed by the RNTI-masked CRC-16."""
    s1a, s1c = dci_sizes(n_rb, duplex)
    passes = [[("1A", s1a), ("1C", s1c)],
              [("1A", s1a + d) for d in (-2, -1, 1, 2)] + [("1C", s1c + d) for d in (-1, 1)]]
    mask = M.int_to_bits(rnti, 16)
    cands = []
    for L, ncand in ((4, 4), (8, 2)):
        nc = n_cce // L
        for m in range(min(ncand, nc)):
            cands.append((L, L * (m % nc)))
    soft = {}
    for sizes in passes:
        for L, cce in cands:
            seg = llr[72 * cce:72 * (cce + L)]
            for fmt, A in sizes:
                key = (L, cce, A)
                if key not in soft:
                    soft[key] = M.cc_rate_recover(seg, A + 16)
                d3 = soft[key]
                a = M.viterbi_tb(d3)
                crc = M.crc_bits(a[:A], "16") ^ mask
                if np.array_equal(crc, a[A:]):
                    agree = float(np.mean(np.sign(d3) == 1 - 2 * M.cc_encode(a).astype(float)))
                    return [dict(fmt=fmt, size=A, cce=cce, L=L, bits=a[:A], agree=agree)]
    return []


def _pdsch_res(grid, sf, n_sym_ctrl, prb0, prb1, n_ports, sync_excl=72):
    """(l, k) of PDSCH REs in mapping order (k first over the assigned PRBs, then l)."""
    pci, n_sc = grid.tim.pci, grid.n_sc
    nsym = grid.nsym
    ns = nsym // 2
    sync_syms = set()
    if sf in (0, 5):
        if grid.tim.duplex == "FDD":
            sync_syms = {ns - 2, ns - 1}            # SSS, PSS in the last two symbols of slot 0
        else:
            sync_syms = {nsym - 1}                  # TDD: SSS in the last symbol of the subframe
    centre = (n_sc // 2 - sync_excl // 2, n_sc // 2 + sync_excl // 2)
    out = []
    for l in range(n_sym_ctrl, nsym):
        prbs = prb0 if l < ns else prb1
        k = np.concatenate([np.arange(12 * p, 12 * p + 12) for p in sorted(prbs)])
        lsl = l % ns
        has_crs = lsl == 0 or lsl == ns - 3 or (n_ports == 4 and lsl == 1)
        if has_crs:
            if n_ports == 1:
                v = 0 if lsl == 0 else 3
                k = k[(k - (v + pci) % 6) % 6 != 0]
            else:
                k = k[(k - pci) % 3 != 0]
        if l in sync_syms:
            k = k[(k < centre[0]) | (k >= centre[1])]
        out.append(np.c_[np.full(len(k), l), k])
    return np.concatenate(out)


def sib1_rv(sfn):
    k = (sfn // 2) % 4
    return math.ceil(1.5 * k) % 4


def decode_sib1(ch, cell, mib, grid6=None, timing=None, iq=None):
    """Decode SIB1 from every SIB1 occasion (subframe 5, even SFN) of the block. Returns a dict with per-stage
    results, timings and the parsed SIB1 (or the stage where it failed)."""
    tm = {}
    t0 = time.perf_counter()
    n_rb, n_ports = mib["dl_bandwidth_n_rb"], mib["n_ports"]
    if iq is not None and grid6 is not None:
        # fast path: the full-band grid straight from the IQ with the MIB front end's timing and CFO
        g, tfe = M.front_end_raw(iq[0], iq[1], iq[2], cell, n_rb, grid6.tim, sfs=(0, 5))
    else:
        g, tfe = M.front_end(ch, cell, n_rb=n_rb, timing=timing, sfs=(0, 5))
    tm.update({f"fe_{k}": round(v, 1) for k, v in tfe.items()})
    tim = g.tim
    sfn_f0 = (mib["sfn"] - (mib["frame_index"] + (grid6.f0 if grid6 is not None else g.f0))) % 1024
    res = {"n_rb": n_rb, "n_ports": n_ports, "occasions": [], "timings_ms": tm, "notes": list(tim.notes)}
    for fi, sf in g.subframes((5,)):
        sfn = (sfn_f0 + g.f0 + fi) % 1024
        if sfn % 2:
            continue
        occ = {"sfn": sfn, "frame_index": fi}
        res["occasions"].append(occ)
        t = time.perf_counter()
        Hs = [g.channel(fi, sf, p) for p in range(n_ports)]
        occ["crs_snr_db"] = round(g.crs_snr_db(fi, sf), 1)
        occ["chest_ms"] = round((time.perf_counter() - t) * 1e3, 1)
        t = time.perf_counter()
        cfi, scores, margin = _cfi(g, fi, sf, Hs, n_ports)
        occ["cfi"], occ["cfi_margin"] = cfi, round(margin, 3)
        occ["pcfich_ms"] = round((time.perf_counter() - t) * 1e3, 1)
        n_sym = cfi + (1 if n_rb <= 10 else 0)
        # PHICH resources (TDD: m_i of subframe 5 depends on the UL/DL configuration, unknown before SIB1)
        mis = (1,) if tim.duplex == "FDD" else (0, 1, 2)
        t = time.perf_counter()
        dci = None
        for mi in mis:
            ph = phich_regs(n_rb, tim.pci, mib["phich_resource"], mib["phich_duration"], tim.cp, n_ports, mi) \
                if mi else []
            llr, n_cce = _pdcch_llr(g, fi, sf, Hs, n_ports, n_sym, ph)
            found = _search_dci(llr, n_cce, n_rb, tim.duplex)
            if found:
                dci = found[0]
                occ["phich_mi"] = mi
                occ["n_cce"] = n_cce
                break
        occ["pdcch_ms"] = round((time.perf_counter() - t) * 1e3, 1)
        if dci is None:
            occ["fail"] = "PDCCH: no DCI with SI-RNTI CRC in the common search space"
            continue
        f = parse_1a(dci["bits"], n_rb, tim.duplex) if dci["fmt"] == "1A" else parse_1c(dci["bits"], n_rb)
        f.update(cce=dci["cce"], aggregation=dci["L"], size=dci["size"], dci_agreement=round(dci["agree"], 3))
        occ["dci"] = {k: v for k, v in f.items() if k != "bits"}
        if not f["ok"]:
            occ["fail"] = "DCI: fields inconsistent"
            continue
        vr = np.arange(f["vrb_start"], f["vrb_start"] + f["n_vrb"])
        p0, p1 = vrb_to_prb(vr, n_rb, f["distributed"], f["gap2"])
        occ["prb_slot0"], occ["prb_slot1"] = p0.tolist(), p1.tolist()
        tbs = f["tbs"]
        rv = f["rv"] if f["rv"] is not None else sib1_rv(sfn)
        occ["tbs"], occ["rv"] = tbs, rv
        K, F = code_block_params(tbs)
        t = time.perf_counter()
        centre = set(range(n_rb // 2 - 3 - (n_rb % 2), n_rb // 2 + 4))
        overlap = bool(centre & (set(p0.tolist()) | set(p1.tolist())))
        # channel-estimate variants tried in turn on a CRC failure: default (5-pilot smoothing, subframe
        # average), no frequency smoothing (dispersive channel), 9-pilot smoothing (low SNR); with an
        # allocation over the central PRBs also the 62-subcarrier sync exclusion
        variants = [(72, None), (72, (0, True)), (72, (4, True))] + ([(62, None)] if overlap else [])
        for excl, est in variants:
            Hv = Hs if est is None else [g.channel(fi, sf, p, smooth=est[0], time_avg=est[1])
                                         for p in range(n_ports)]
            re = _pdsch_res(g, sf, n_sym, p0, p1, n_ports, excl)
            r = g.Y[fi, sf, re[:, 0], re[:, 1]]
            Hm = np.array([H[re[:, 0], re[:, 1]] for H in Hv])
            if n_ports > 1 and len(r) % (2 if n_ports == 2 else 4):
                pad = (2 if n_ports == 2 else 4) - len(r) % (2 if n_ports == 2 else 4)
                r = np.r_[r, np.zeros(pad)]
                Hm = np.c_[Hm, np.ones((n_ports, pad))]
            z = M.td_combine(r, Hm)[:len(re)]
            llr = M.qpsk_llr(z)
            G = len(llr)
            cinit = (SI_RNTI << 14) + (sf << 9) + tim.pci            # floor(ns/2) = subframe number
            llr = llr * (1 - 2 * gold(cinit, G).astype(float))
            llr /= np.mean(np.abs(llr)) + 1e-30
            idx = turbo_rm_index(K, G, rv, F)
            acc = np.zeros(3 * (K + 4))
            np.add.at(acc, idx, llr)
            d = acc.reshape(3, K + 4)
            occ.setdefault("soft", []).append(d)
            # repetition check: bits one circular buffer apart must agree (diagnostic of SNR / mapping)
            nb = 3 * K + 12 - 2 * F
            if G > nb:
                pr = llr[:-nb] * llr[nb:]
                occ["repeat_corr"] = round(float(np.sum(pr) / (np.sum(np.abs(pr)) + 1e-30)), 3)

            def crc_ok(bits):
                return np.array_equal(M.crc_bits(bits[F:F + tbs], "24A"), bits[F + tbs:F + tbs + 24])
            bits, iters, ok = turbo_decode(d * 2.0, K, F, n_iter=8, crc_check=crc_ok)
            if ok:
                occ["estimator"] = "default" if est is None else f"smooth {est[0]}"
                break
        occ["pdsch_ms"] = round((time.perf_counter() - t) * 1e3, 1)
        occ["G_bits"], occ["K"], occ["F"], occ["turbo_iterations"], occ["sync_excl"] = G, K, F, iters, excl
        occ["crc24a_ok"] = ok
        if ok:
            payload = bits[F:F + tbs]
            occ["payload_hex"] = "%0*x" % ((tbs + 3) // 4, M.bits_to_int(payload))
            t = time.perf_counter()
            try:
                occ["sib1"] = parse_sib1(payload)
            except Exception as e:                      # noqa: BLE001
                occ["sib1_error"] = str(e)
            occ["parse_ms"] = round((time.perf_counter() - t) * 1e3, 2)
        else:
            occ["fail"] = "PDSCH: turbo/CRC-24A failed"
    # soft combining across occasions with the same DCI allocation (different RVs) when none decoded alone
    ok_occ = [o for o in res["occasions"] if o.get("crc24a_ok")]
    if not ok_occ:
        cand = [o for o in res["occasions"] if "soft" in o and o.get("tbs")]
        if len(cand) >= 2 and len({o["tbs"] for o in cand}) == 1:
            K, F = code_block_params(cand[0]["tbs"])
            tbs = cand[0]["tbs"]
            d = sum(o["soft"][0] for o in cand)

            def crc_ok(bits):
                return np.array_equal(M.crc_bits(bits[F:F + tbs], "24A"), bits[F + tbs:F + tbs + 24])
            bits, iters, ok = turbo_decode(d * 2.0, K, F, crc_check=crc_ok)
            res["combined"] = {"n": len(cand), "crc24a_ok": ok, "iterations": iters}
            if ok:
                res["combined"]["sib1"] = parse_sib1(bits[F:F + tbs])
    for o in res["occasions"]:
        o.pop("soft", None)
    res["total_ms"] = round((time.perf_counter() - t0) * 1e3, 1)
    best = next((o for o in res["occasions"] if o.get("sib1")), None)
    res["sib1"] = best["sib1"] if best else (res.get("combined", {}).get("sib1"))
    return res
