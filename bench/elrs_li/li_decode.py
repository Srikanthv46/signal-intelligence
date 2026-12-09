"""SX1280 long-interleaving (CR_LI) payload decoder hypothesis (bench 2026-12-08, from captures only).
Coded bits are numbered g over the whole frame, symbol by symbol, LSB first (first 8 symbols: SF-2 bits from
gray(((s-1) mod N) >> 2), then SF bits from gray((s-1) mod N)); codeword c = g mod n_cw, codeword bit k = g // n_cw."""
import numpy as np
from spectrum_intel.receivers.rc_link import lora_phy as P


def coded_bits(vals, sf, n_red=8, lsb_first=True):
    N = 1 << sf
    out = []
    for i, s in enumerate(vals):
        v = (int(s) - 1) % N
        w = sf - 2 if i < n_red else sf
        if i < n_red:
            v >>= 2
        g = v ^ (v >> 1)
        bits = [(g >> j) & 1 for j in range(w)]          # LSB first
        out += bits if lsb_first else bits[::-1]
    return out


def decode(vals, sf, n_bytes, cr_len, lsb_first=True, nib_lo_first=True, n_red=8):
    """-> (payload bytes (de-whitened), n_corrected, n_bad) or None if too few symbols."""
    n_cw = 2 * n_bytes
    need = n_cw * cr_len
    b = coded_bits(vals, sf, n_red, lsb_first)
    if len(b) < need:
        return None
    nib, corr, bad = [], 0, 0
    for c in range(n_cw):
        cw = [b[k * n_cw + c] for k in range(cr_len)]
        n, cc, bb = P._hamming(cw, cr_len)
        nib.append(n); corr += cc; bad += bb
    if nib_lo_first:
        raw = [(nib[2 * i + 1] << 4) | nib[2 * i] for i in range(n_bytes)]
    else:
        raw = [(nib[2 * i] << 4) | nib[2 * i + 1] for i in range(n_bytes)]
    pay = np.array(raw, np.uint8) ^ P.whitening_sequence(n_bytes)
    return bytes(pay), corr, bad
