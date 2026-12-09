"""LTE PBCH / MIB and SIB1 (receivers/lte pbch.py, sib1.py), synthetic validation (bench 2026-11-27).

Unit checks (CRC against py3gpp as a test oracle only, codes round trips, interleavers, UPER) and end-to-end:
a known MIB + SIB1 -> LTE downlink waveform (PSS/SSS/CRS/PBCH/PCFICH/PDCCH DCI 1A SI-RNTI/PDSCH, other REs
loaded with random QPSK) -> multipath per antenna port, CFO, sample-clock error, AWGN -> the repo's cell
search -> decode_mib -> decode_sib1 -> compare.

Real captures: test_real_captures_mib_sib1 (LIVE_LTE_B40_2344MHz, LIVE_868MHz) through the plugin.
"""
from __future__ import annotations

import time
from types import SimpleNamespace

import numpy as np

import pytest

from spectrum_intel.core.seq3gpp import gold, lte_pss_freq, lte_sss_freq
from spectrum_intel.receivers.lte import pbch as M, sib1 as S

RNG = np.random.default_rng(7)


# ============================================================== unit checks
def test_crc_vs_py3gpp():
    from py3gpp import nrCRCEncode
    for name in ("16", "24A", "24B"):
        for n in (1, 24, 40, 333):
            a = RNG.integers(0, 2, n)
            ref = nrCRCEncode(a.copy(), name)[n:, 0]
            assert np.array_equal(M.crc_bits(a, name), ref), name


def test_gold_vs_py3gpp():
    from py3gpp import nrPRBS
    for ci in (0, 101, 0xFFFF << 14 | 5 << 9 | 169):
        assert np.array_equal(gold(ci, 500), np.asarray(nrPRBS(ci, 500)).astype(np.int8))


def test_tbcc():
    for K in (40, 43, 57):
        a = RNG.integers(0, 2, K).astype(np.int8)
        d = M.cc_encode(a)
        for E in (120, 288, 576, 72):
            e = M.cc_rate_match(d, E)
            llr = (1 - 2 * e.astype(float)) + RNG.normal(0, 0.5, E)
            dec = M.viterbi_tb(M.cc_rate_recover(llr, K))
            if E >= 3 * K:
                assert np.array_equal(dec, a), (K, E)


def test_turbo():
    for K in (40, 232, 1056, 6144):
        assert len(set(S.qpp(K).tolist())) == K
    for tbs in (144, 208, 1000):
        K, F = S.code_block_params(tbs)
        a = RNG.integers(0, 2, tbs).astype(np.int8)
        c = np.r_[np.zeros(F, np.int8), a, M.crc_bits(a, "24A")]
        d = S.turbo_encode(c)
        for rv in range(4):
            E = 2 * (3 * K)
            idx = S.turbo_rm_index(K, E, rv, F)
            e = d.reshape(-1)[idx]
            llr = 2 * ((1 - 2 * e.astype(float)) + RNG.normal(0, 0.9, E)) / 0.81
            acc = np.zeros(3 * (K + 4))
            np.add.at(acc, idx, llr)
            bits, it, ok = S.turbo_decode(acc.reshape(3, -1), K, F, crc_check=lambda x: np.array_equal(
                M.crc_bits(x[F:F + tbs], "24A"), x[F + tbs:F + tbs + 24]))
            assert ok and np.array_equal(bits[F:F + tbs], a), (tbs, rv)


def test_ra():
    for n in (6, 15, 25, 50, 75, 100):
        for gap2 in ((False, True) if n >= 50 else (False,)):
            nv = S.vrb_count(n, 1, gap2)
            p0, p1 = S.vrb_to_prb(np.arange(nv), n, 1, gap2)
            assert len(set(p0.tolist())) == nv and len(set(p1.tolist())) == nv and p0.max() < n and p1.max() < n
        for L in range(1, n + 1):
            for s in range(0, n - L + 1):
                riv = n * (L - 1) + s if L - 1 <= n // 2 else n * (n - L + 1) + (n - 1 - s)
                assert S.riv_decode(riv, n) == (s, L)


SIB1 = {"plmn_identity_list": [{"mcc": "404", "mnc": "45", "cellReservedForOperatorUse": False}],
        "tracking_area_code": 4242, "cell_identity": 0x1234567, "cell_barred": "notBarred",
        "intra_freq_reselection": "allowed", "csg_indication": False, "q_rx_lev_min_dbm": -124, "p_max_dbm": 23,
        "freq_band_indicator": 3,
        "scheduling_info_list": [{"si_periodicity_rf": 16, "sibs": ["sibType2", "sibType3"]},
                                 {"si_periodicity_rf": 64, "sibs": ["sibType5"]}],
        "si_window_length_ms": 20, "system_info_value_tag": 11}


def test_uper():
    b = S.encode_sib1(SIB1)
    p = S.parse_sib1(b)
    for k, v in SIB1.items():
        assert p[k] == v, (k, p[k], v)
    # real payloads decoded from testdata (CRC-24A passed): regression of the parser
    real = {"4850170a9006f034c2318184190208204502c6881524a8080300": ("405", "854", 111, 3457585, 5),
            "5850170e500a3038b31b81a7190208204502c4ee302a495010060000": ("405", "872", 163, 3715867, 40)}
    for hx, (mcc, mnc, tac, cid, band) in real.items():
        bits = M.int_to_bits(int(hx, 16), 4 * len(hx))
        p = S.parse_sib1(bits)
        assert (p["plmn_identity_list"][0]["mcc"], p["plmn_identity_list"][0]["mnc"], p["tracking_area_code"],
                p["cell_identity"], p["freq_band_indicator"]) == (mcc, mnc, tac, cid, band)


# ============================================================== transmitter
def td_precode(x, P):
    """Transmit diversity (36.211 6.3.4.3) -> (P, M) per-port symbols."""
    M_ = len(x)
    y = np.zeros((P, M_), complex)
    if P == 1:
        y[0] = x
        return y
    s = 1 / np.sqrt(2)
    if P == 2:
        x0, x1 = x[0::2], x[1::2]
        y[0, 0::2], y[0, 1::2] = x0 * s, x1 * s
        y[1, 0::2], y[1, 1::2] = -np.conj(x1) * s, np.conj(x0) * s
        return y
    for off, (pa, pb) in ((0, (0, 2)), (2, (1, 3))):
        i0 = np.arange(off, M_, 4)
        x0, x1 = x[i0], x[i0 + 1]
        y[pa, i0], y[pa, i0 + 1] = x0 * s, x1 * s
        y[pb, i0], y[pb, i0 + 1] = -np.conj(x1) * s, np.conj(x0) * s
    return y


def qpsk_mod(bits):
    b = np.asarray(bits).reshape(-1, 2)
    return ((1 - 2 * b[:, 0]) + 1j * (1 - 2 * b[:, 1])) / np.sqrt(2)


def build_dci_1a(n_rb, duplex, vrb_start, n_vrb, mcs, rv, npr3):
    rba = S.ceil_log2(n_rb * (n_rb + 1) / 2)
    L = n_vrb
    riv = n_rb * (L - 1) + vrb_start if L - 1 <= n_rb // 2 else n_rb * (n_rb - L + 1) + (n_rb - 1 - vrb_start)
    b = [1, 0] + M.int_to_bits(riv, rba).tolist() + M.int_to_bits(mcs, 5).tolist() + \
        [0] * (4 if duplex == "TDD" else 3) + [0] + M.int_to_bits(rv, 2).tolist() + [0, 1 if npr3 else 0] + \
        ([0, 0] if duplex == "TDD" else [])
    size = S.dci_sizes(n_rb, duplex)[0]
    return np.array(b + [0] * (size - len(b)), np.int8)


def build_dci_1c(n_rb, vrb_start, n_vrb, itbs):
    nstep = 2 if n_rb < 50 else 4
    nv = S.vrb_count(n_rb, 1, False) // nstep
    Lp, Sp = n_vrb // nstep, vrb_start // nstep
    riv = nv * (Lp - 1) + Sp if Lp - 1 <= nv // 2 else nv * (nv - Lp + 1) + (nv - 1 - Sp)
    b = ([0] if n_rb >= 50 else []) + M.int_to_bits(riv, S.ceil_log2(nv * (nv + 1) / 2)).tolist() + \
        M.int_to_bits(itbs, 5).tolist()
    assert len(b) == S.dci_sizes(n_rb, "FDD")[1]
    return np.array(b, np.int8)


def synth(n_rb=50, dci_fmt="1A", P=2, pci=101, duplex="FDD", sfn0=100, n_frames=4, snr_db=10.0, cfo_hz=700.0, ppm=-9.0,
          fs=30.72e6, f_off=3.0e6, multipath=True, cfi=2, ng="1", sib1=SIB1, dci_vrb=(2, 8), mcs=6, seed=1):
    """Returns (x, fs, fc, truth). Carrier at fc + f_off (+ cfo), frames start ~1.3 ms into the block."""
    rng = np.random.default_rng(seed)
    cp = "normal"
    nfft = int(fs / 15e3)
    n_sc = 12 * n_rb
    nsym = 14
    tdd_cfg = 2
    dl_sf = set(range(10)) if duplex == "FDD" else {0, 1, 3, 4, 5, 6, 8, 9}     # config 2 (1, 6 special)
    Y = np.zeros((n_frames, 10, nsym, P, n_sc), complex)
    used = np.zeros((n_frames, 10, nsym, n_sc), bool)
    nid1, nid2 = divmod(pci, 3)
    c72 = n_sc // 2 - 36
    sc62 = np.r_[np.arange(-31, 0), np.arange(1, 32)]
    k62 = np.where(sc62 < 0, sc62 + n_sc // 2, sc62 + n_sc // 2 - 1)
    mib_bw = M.BW_N_RB.index(n_rb)
    sib_bits = S.encode_sib1(sib1)
    K_tbs = S.TBS_1A[3][mcs] if dci_fmt == "1A" else S.TBS_1C[mcs]
    pay = np.array(sib_bits + [0] * (K_tbs - len(sib_bits)), np.int8)
    for f in range(n_frames):
        sfn = sfn0 + f
        for sf in range(10):
            if sf not in dl_sf:
                continue
            nsym_dl = nsym if sf not in (1, 6) or duplex == "FDD" else 10      # DwPTS (ssp7: 10 symbols)
            # CRS
            for p in range(P):
                for l in M.crs_symbols(p, cp):
                    if l >= nsym_dl:
                        continue
                    k, r = M.crs_pos(p, l, sf, pci, n_rb, cp)
                    Y[f, sf, l, p, k] = r
                    used[f, sf, l, k] = True
            for l in range(nsym_dl):
                used[f, sf, l] |= M.crs_mask(P if P > 1 else 2, l, n_sc, pci, cp) if l < 3 else \
                    M.crs_mask(P, l, n_sc, pci, cp)
            # sync
            if duplex == "FDD" and sf in (0, 5):
                Y[f, sf, 6, 0, k62] = lte_pss_freq(M.PSS_ROOTS[nid2])
                Y[f, sf, 5, 0, k62] = lte_sss_freq(nid1, nid2, 0 if sf == 0 else 5)
                used[f, sf, 5, c72:c72 + 72] = used[f, sf, 6, c72:c72 + 72] = True
            if duplex == "TDD":
                if sf in (0, 5):
                    Y[f, sf, 13, 0, k62] = lte_sss_freq(nid1, nid2, 0 if sf == 0 else 5)
                    used[f, sf, 13, c72:c72 + 72] = True
                if sf in (1, 6):
                    Y[f, sf, 2, 0, k62] = lte_pss_freq(M.PSS_ROOTS[nid2])
                    used[f, sf, 2, c72:c72 + 72] = True
            # PBCH
            if sf == 0:
                mib = np.r_[M.int_to_bits(mib_bw, 3), [0], M.int_to_bits(list(S.NG).index(ng), 2),
                            M.int_to_bits(sfn >> 2, 8), np.zeros(10, np.int8)].astype(np.int8)
                e = M.pbch_encode(mib, P, pci, cp)[sfn % 4]
                y = td_precode(qpsk_mod(e), P)
                re = M.pbch_re(cp, pci)
                for p in range(P):
                    Y[f, sf, re[:, 0], p, re[:, 1] + c72] = y[p]
                used[f, sf, re[:, 0], re[:, 1] + c72] = True
            # control region: PCFICH, PHICH (random), PDCCH
            n_ctrl = cfi + (1 if n_rb <= 10 else 0)
            cw = S.CFI_CW[cfi]
            cc = gold((sf + 1) * (2 * pci + 1) * 512 + pci, 32)
            y = td_precode(qpsk_mod(cw ^ cc), P)
            ks = np.concatenate([S.reg_res(k, 0, P, cp, pci) for k in S.pcfich_regs(n_rb, pci)])
            for p in range(P):
                Y[f, sf, 0, p, ks] = y[p]
            mi = 1 if duplex == "FDD" else S.TDD_MI_SF5[tdd_cfg] if sf == 5 else 1
            ph = S.phich_regs(n_rb, pci, ng, "normal", cp, P, mi) if mi else []
            for l, k in ph:
                kk = S.reg_res(k, l, P, cp, pci)
                y = td_precode(qpsk_mod(rng.integers(0, 2, 8)), P)
                for p in range(P):
                    Y[f, sf, l, p, kk] = 0.5 * y[p]
            regs = S.pdcch_regs(n_rb, pci, n_ctrl, P, cp, ph)
            Mq = len(regs)
            nbits = 8 * Mq
            b = np.zeros(nbits, np.int8)
            nil = np.ones(nbits // 2, bool)
            if sf == 5 and sfn % 2 == 0:
                rv = S.sib1_rv(sfn)
                dci = build_dci_1a(n_rb, duplex, dci_vrb[0], dci_vrb[1], mcs, rv, True) if dci_fmt == "1A" else \
                    build_dci_1c(n_rb, dci_vrb[0], dci_vrb[1], mcs)
                crc = M.crc_bits(dci, "16") ^ M.int_to_bits(S.SI_RNTI, 16)
                e = M.cc_rate_match(M.cc_encode(np.r_[dci, crc]), 288)
                b[:288] = e
                nil[:144] = False
            c = gold(sf * 512 + pci, nbits)
            d = qpsk_mod(b ^ c)
            d[nil] = 0
            y = td_precode(d, P)                                  # (P, 4 Mq)
            zq = y.reshape(P, Mq, 4)
            perm = M.subblock_perm(Mq)
            perm = perm[perm >= 0]
            w = zq[:, perm]                                       # w(k) = z(perm[k])
            wb = w[:, (np.arange(Mq) + pci) % Mq]                 # w_bar(i) = w((i + N_ID) mod Mq)
            for m, (l, k) in enumerate(regs):
                kk = S.reg_res(k, l, P, cp, pci)
                for p in range(P):
                    Y[f, sf, l, p, kk] = wb[p, m]
            for l in range(n_ctrl):
                used[f, sf, l] = True
            # PDSCH SIB1
            if sf == 5 and sfn % 2 == 0:
                tbs = K_tbs
                K, F = S.code_block_params(tbs)
                cblk = np.r_[np.zeros(F, np.int8), pay, M.crc_bits(pay, "24A")]
                dd = S.turbo_encode(cblk)
                vr = np.arange(dci_vrb[0], dci_vrb[0] + dci_vrb[1])
                pr0, pr1 = (vr, vr) if dci_fmt == "1A" else S.vrb_to_prb(vr, n_rb, 1, False)
                re = S._pdsch_res(SimpleNamespace(cp=cp, tim=SimpleNamespace(pci=pci, duplex=duplex), n_sc=n_sc,
                                                  nsym=nsym), sf, n_ctrl, pr0, pr1, P)
                G = 2 * len(re)
                idx = S.turbo_rm_index(K, G, S.sib1_rv(sfn), F)
                e = dd.reshape(-1)[idx] ^ gold((S.SI_RNTI << 14) + (sf << 9) + pci, G)
                y = td_precode(qpsk_mod(e), P)
                for p in range(P):
                    Y[f, sf, re[:, 0], p, re[:, 1]] = y[p]
                used[f, sf, re[:, 0], re[:, 1]] = True
            # load: random QPSK on the remaining REs (one port, as an unrelated PDSCH)
            for l in range(n_ctrl, nsym_dl):
                free = ~used[f, sf, l]
                Y[f, sf, l, 0, free] = qpsk_mod(rng.integers(0, 2, 2 * free.sum()))
    # channel per port: up to 3 taps within 1 us, fixed over the block
    kk = np.where(np.arange(n_sc) < n_sc // 2, np.arange(n_sc) - n_sc // 2, np.arange(n_sc) - n_sc // 2 + 1)
    H = np.ones((P, n_sc), complex)
    if multipath:
        for p in range(P):
            taps = rng.normal(size=3) + 1j * rng.normal(size=3)
            taps *= np.array([1, 0.5, 0.25])
            dl = np.array([0, 0.3e-6, 0.9e-6]) + rng.uniform(0, 0.2e-6)
            H[p] = (taps[None, :] * np.exp(-2j * np.pi * kk[:, None] * 15e3 * dl[None, :])).sum(1)
            H[p] /= np.sqrt(np.mean(np.abs(H[p]) ** 2))
    # OFDM modulation (normal CP) with sample-clock drift as a per-symbol fractional delay
    offs = M.symbol_useful_offsets_ref(cp) * fs / M.F_REF
    cps = np.array([160] + [144] * 6 + [160] + [144] * 6) * fs / M.F_REF
    lead = int(1.3e-3 * fs)
    total = lead + n_frames * int(10e-3 * fs) + int(1e-3 * fs)
    x = np.zeros(total, complex)
    bins = M.k_to_bin(np.arange(n_sc), n_sc, nfft)
    eps = ppm * 1e-6
    for f in range(n_frames):
        for sf in range(10):
            for l in range(nsym):
                X = (Y[f, sf, l] * H).sum(0)
                if not np.any(X):
                    continue
                start = lead + (f * 307200 + sf * 30720) * fs / M.F_REF + offs[l]
                tau = eps * start                                   # drift (samples)
                Xf = np.zeros(nfft, complex)
                Xf[bins] = X * np.exp(-2j * np.pi * kk * tau / nfft)
                s = np.fft.ifft(Xf) * np.sqrt(nfft)
                cpn = int(round(cps[l]))
                i0 = int(round(start)) - cpn
                x[i0:i0 + cpn + nfft] += np.r_[s[-cpn:], s]
    t = np.arange(total) / fs
    x *= np.exp(2j * np.pi * (f_off + cfo_hz) * t)
    sig_p = np.mean(np.abs(x[lead:lead + 10000]) ** 2) * nfft / n_sc       # per-subcarrier power -> SNR per RE
    noise = np.sqrt(sig_p / 10 ** (snr_db / 10) * n_sc / nfft / 2)
    x += noise * (rng.normal(size=total) + 1j * rng.normal(size=total))
    fc = 1840e6
    truth = dict(pci=pci, n_rb=n_rb, P=P, sfn0=sfn0, carrier=fc + f_off, duplex=duplex, cfi=cfi)
    return x.astype(np.complex64), fs, fc, truth


def run_e2e(name, raw=True, **kw):
    from spectrum_intel.core.dsp import IQContext
    from spectrum_intel.receivers.lte import cellsearch as CS
    x, fs, fc, tr = synth(**kw)
    ctx = IQContext(x, fs, fc)
    car = tr["carrier"]
    ppm_rx = kw.get("cfo_hz", 700.0) / car * 1e6
    t = time.perf_counter()
    sig = SimpleNamespace(f0=car - 0.6e6, f1=car + 0.6e6, fc=car)
    cells = CS.search_cells(ctx, sig, ppm_rx, ppm_known=True, require_sss=True)
    t_cs = (time.perf_counter() - t) * 1e3
    cell = next(c for c in cells if 3 * c["sss"]["nid1"] + c["nid2"] == tr["pci"])
    t = time.perf_counter()
    g6, _ = M.front_end(ctx.ch, cell)
    mib = M.decode_mib(g6)
    t_mib = (time.perf_counter() - t) * 1e3
    assert mib is not None, name + ": MIB failed"
    assert mib["dl_bandwidth_n_rb"] == tr["n_rb"] and mib["n_ports"] == tr["P"], (name, mib)
    t = time.perf_counter()
    r = S.decode_sib1(ctx.ch, cell, mib, g6, iq=(x, fs, fc) if raw else None)
    t_sib = (time.perf_counter() - t) * 1e3
    ok = r["sib1"] is not None and all(r["sib1"][k] == v for k, v in SIB1.items())
    occ = [(o["sfn"], o.get("cfi"), o.get("dci", {}).get("tbs"), o.get("crc24a_ok"), o.get("fail", ""))
           for o in r["occasions"]]
    print(f"{name}: cellsearch {t_cs:.0f} ms, MIB n_rb {mib['dl_bandwidth_n_rb']} ports {mib['n_ports']} "
          f"SFN {mib['sfn']} ({t_mib:.0f} ms) | SIB1 {'OK' if ok else 'FAIL'} ({t_sib:.0f} ms) {occ} "
          f"| {g6.tim.notes[-1]}")
    assert all(o.get("cfi") == tr["cfi"] for o in r["occasions"]), "CFI"
    assert ok, name
    return r


E2E = [
    ("FDD 10 MHz 2 ports (Channelizer slice path)", dict(raw=False, n_rb=50, P=2, pci=101, duplex="FDD", snr_db=8)),
    ("FDD 5 MHz 1 port", dict(n_rb=25, P=1, pci=351, duplex="FDD", snr_db=6, dci_vrb=(10, 6), mcs=4, fs=15.36e6,
                              f_off=1.0e6)),
    ("TDD 20 MHz 4 ports", dict(n_rb=100, P=4, pci=152, duplex="TDD", snr_db=8, cfo_hz=-800, dci_vrb=(46, 8))),
    ("FDD 10 MHz 2 ports DCI 1C distributed", dict(n_rb=50, P=2, pci=110, duplex="FDD", snr_db=8, dci_fmt="1C", mcs=7,
                                                   dci_vrb=(0, 8))),
    ("FDD 10 MHz 2 ports low SNR", dict(n_rb=50, P=2, pci=110, duplex="FDD", snr_db=0, mcs=4, dci_vrb=(0, 18))),
]


@pytest.mark.parametrize("name,kw", E2E, ids=[e[0] for e in E2E])
def test_end_to_end(name, kw):
    run_e2e(name, **kw)


def test_real_captures_mib_sib1():
    """The LTE plugin on real blocks: MIB + SIB1 CRC-valid, operators from the PLMN (bench 2026-11-27)."""
    import glob
    import os
    from spectrum_intel.api import Engine, IQBlock
    from spectrum_intel.core.emission import load_capture
    data = os.path.join(os.path.dirname(__file__), "..", "..", "..", "testdata", "live")
    eng = Engine(enable=["lte"])
    want = {"LIVE_LTE_B40_2344MHz": {(152, 38948): ("405", "872", 163, 3715867),
                                     (440, 39294): ("404", "10", 2361, 168706583)},
            "LIVE_868MHz": {(169, 2450): ("405", "854", 111, 3457585)}}
    for name, cells in want.items():
        x, fs, fc, _ = load_capture(glob.glob(os.path.join(data, name, "*.sigmf-meta"))[0])
        r = eng.analyze(IQBlock(x, fs, fc, fs))
        got = {(s["identifiers"].get("pci"), s["identifiers"].get("earfcn")): s for s in r["signals"]
               if s["technology"] and "lte" in s["technology"].lower()}
        for key, (mcc, mnc, tac, cid) in cells.items():
            s = got[key]
            f = s["decode"]["fields"]
            assert s["decode"]["status"] == "success", (name, key, s["decode"]["reason"])
            assert (f["mcc"], f["mnc"], f["tac"], f["cell_identity"]) == (mcc, mnc, tac, cid), (name, key)
            assert all(c["result"] == "ok" for c in f["network_checks"]), f["network_checks"]
            assert "lte_network_anomaly" not in s["flags"]


def test_undecodable_cell_gets_a_note_not_an_exception(monkeypatch):
    """Extended CP, a front end that cannot build a grid (no complete subframe 0 / 5, no PSS timing) or a SIB1
    needing segmentation: a note for that cell; the block keeps its other cells (C++ test_rx_lte_sib1 mirrors)."""
    from types import SimpleNamespace as NS
    from spectrum_intel.receivers.lte.plugin import LteDecoder
    ctx = NS(ch=None, cap=NS(fs=30.72e6, fc=0.0, iq=None))
    ext = dict(carrier_hz=0.0, nid2=0, inst=[], sss=dict(nid1=1, duplex="FDD", cp="extended", parity=0))
    assert LteDecoder._system_info(ctx, ext) == (None, None, "PBCH: extended cyclic prefix not supported")

    def boom(*a, **k):
        raise ValueError("no complete subframe in the block")
    monkeypatch.setattr(M, "front_end", boom)
    cell = dict(ext, sss=dict(ext["sss"], cp="normal"))
    assert LteDecoder._system_info(ctx, cell) == (None, None, "PBCH front end: no complete subframe in the block")
    monkeypatch.setattr(M, "front_end", lambda *a, **k: (None, {}))
    monkeypatch.setattr(M, "decode_mib", lambda g: {"dl_bandwidth_n_rb": None})
    assert LteDecoder._system_info(ctx, cell)[2] == "MIB: reserved dl-Bandwidth code"
    monkeypatch.setattr(M, "decode_mib", lambda g: {"dl_bandwidth_n_rb": 50})

    def seg(*a, **k):
        raise ValueError("TB needs segmentation (not implemented)")
    monkeypatch.setattr(S, "decode_sib1", seg)
    mib, r, note = LteDecoder._system_info(ctx, cell)
    assert mib and r is None and note == "SIB1: TB needs segmentation (not implemented)"
