"""Synthetic NR n78 TDD carrier for tests (30 kHz SCS, 51 RB loaded QPSK) with a Case C SSB burst (L_max 8) every 20 ms;
py3gpp nrBCH is the test oracle for the BCH codeword (bench 2026-12-23)."""
import numpy as np
from py3gpp.nrBCH import nrBCH
from spectrum_intel.receivers.nr import ssb as S

def qpsk(b):
    b = np.asarray(b).reshape(-1, 2)
    return ((1 - 2 * b[:, 0]) + 1j * (1 - 2 * b[:, 1])) / np.sqrt(2)

def make(snr_db, pci=355, seed=0, dur=34e-3, n_beams=8, t_burst=3.1e-3, cfo=1500.0, beam_gain=None, sfn=517):
    rng = np.random.default_rng(seed)
    fs, nfft, scs = 30.72e6, 1024, 30e3
    f_ss = 3000e6 + 340 * 1.44e6
    fc = f_ss - 2.0e6
    nsc = 612
    nsym_tot = int(dur / 0.5e-3 + 2) * 14
    G = np.zeros((nsym_tot, nsc), complex)
    G[:] = qpsk(rng.integers(0, 2, 2 * nsym_tot * nsc)).reshape(nsym_tot, nsc)
    k0 = nsc // 2 - 120                       # SSB k=0 -> carrier subcarrier
    trblk = rng.integers(0, 2, 24)
    # Case C: SSB i starts at symbol {2, 8} + 14 n within the half-frame
    starts = [2, 8, 16, 22, 30, 36, 44, 50]
    lead_sym = int(t_burst / 0.5e-3) * 14
    k13, k2 = S._dmrs_k(pci); d13, d2 = S._pbch_k(pci)
    for hf in range(0, 10):
        base = lead_sym + hf * 40 * 14         # every 20 ms (40 slots)
        if base + 60 > nsym_tot:
            break
        for i in range(n_beams):
            l0 = base + starts[i]
            g = 1.0 if beam_gain is None else beam_gain[i]
            cw = nrBCH(trblk, sfn + 2 * hf, 0, 8, 0, pci)
            c = S._pbch_prbs(pci, i, 864)
            sy = qpsk(np.asarray(cw).ravel() ^ c)
            dm = S._pbch_dmrs(pci, i)
            blk = np.zeros((4, 240), complex)
            blk[0, 56:183] = S._pss_seq(pci % 3)
            blk[2, 56:183] = S._sss_seq(pci)
            blk[1, k13] = dm[:60]; blk[2, k2] = dm[60:84]; blk[3, k13] = dm[84:]
            n1 = len(d13); n2 = len(d2)
            blk[1, d13] = sy[:n1]; blk[2, d2] = sy[n1:n1 + n2]; blk[3, d13] = sy[n1 + n2:]
            G[l0:l0 + 4, k0:k0 + 240] = g * blk
    kk = np.arange(nsc) - nsc // 2
    x = []
    for l in range(nsym_tot):
        X = np.zeros(nfft, complex); X[kk % nfft] = G[l]
        s = np.fft.ifft(X) * np.sqrt(nfft)
        cp = 72 + (16 if l % 14 == 0 else 0)
        x.append(np.r_[s[-cp:], s])
    x = np.concatenate(x)[: int(dur * fs)]
    x = x * np.exp(2j * np.pi * ((f_ss - 120 * 0 - fc) + cfo) * np.arange(len(x)) / fs)   # carrier centre = f_ss
    p = np.mean(np.abs(x) ** 2) * nfft / nsc
    nv = p / 10 ** (snr_db / 10)                       # in-band (per subcarrier) SNR
    x = x + np.sqrt(nv / 2 * nsc / nfft) * (rng.standard_normal(len(x)) + 1j * rng.standard_normal(len(x)))
    return x.astype(np.complex64), fs, fc, dict(pci=pci, f_ss=f_ss)
