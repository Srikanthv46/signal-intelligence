"""ExpressLRS 2.4 GHz FSK (LR1121 'K' modes) payload: 14 bytes on air = Hamming(7,4) of the 8-byte OTA4 packet,
bit-interleaved (facts from ExpressLRS src/lib/FEC, re-implemented: codeword = data nibble in bits 0-3, parity bits
4,5,6 = d0^d2^d3, d0^d1^d3, d0^d1^d2; nibble 2i = low nibble of byte i, 2i+1 = high nibble; air byte 2r bit j = bit r
of codeword j, air byte 2r+1 bit j = bit r of codeword j+8, r = 0..6)."""
import numpy as np

def cw_encode(n):
    d = [(n >> i) & 1 for i in range(4)]
    p4, p5, p6 = d[0] ^ d[2] ^ d[3], d[0] ^ d[1] ^ d[3], d[0] ^ d[1] ^ d[2]
    return n | (p4 << 4) | (p5 << 5) | (p6 << 6)

CODES = np.array([cw_encode(n) for n in range(16)])
POP = np.array([bin(i).count("1") for i in range(128)])

def encode(pkt8):
    cw = []
    for b in pkt8:
        cw += [cw_encode(b & 15), cw_encode(b >> 4)]
    out = bytearray(14)
    for r in range(7):
        for j in range(8):
            out[2 * r] |= ((cw[j] >> r) & 1) << j
            out[2 * r + 1] |= ((cw[j + 8] >> r) & 1) << j
    return bytes(out)

def codewords(air14):
    cw = [0] * 16
    for r in range(7):
        for j in range(8):
            cw[j] |= ((air14[2 * r] >> j) & 1) << r
            cw[j + 8] |= ((air14[2 * r + 1] >> j) & 1) << r
    return cw

def decode(air14):
    """-> (8 bytes, corrected codewords) by minimum distance (distance-3 code: 1 error corrected per codeword)."""
    nib, corr = [], 0
    for c in codewords(air14):
        d = POP[CODES ^ c]
        k = int(np.argmin(d))
        corr += int(d[k] > 0)
        nib.append(k)
    return bytes(nib[2 * i] | (nib[2 * i + 1] << 4) for i in range(8)), corr

def decode_soft(llr112):
    """Soft decision: llr per air bit (positive = 1) in air order (byte 0 MSB first ...) -> 8 bytes, metric margin."""
    L = np.asarray(llr112, float).reshape(14, 8)[:, ::-1]        # [byte][bit j], bit j = LSB-first index
    cwl = np.zeros((16, 7))
    for r in range(7):
        cwl[0:8, r] = L[2 * r]
        cwl[8:16, r] = L[2 * r + 1]
    bits = ((CODES[:, None] >> np.arange(7)) & 1) * 2 - 1          # 16 x 7 (+-1)
    sc = cwl @ bits.T                                               # 16 codewords x 16 candidates
    k = sc.argmax(1)
    s = np.sort(sc, 1)
    nib = k.tolist()
    return bytes(nib[2 * i] | (nib[2 * i + 1] << 4) for i in range(8)), float((s[:, -1] - s[:, -2]).min())


def whitening(n):
    """LR11xx GFSK whitening bits in air order (measured 2026-12-23: x^9 + x^5 + 1; state 0x100, output bit 0, then
    feedback bit0 ^ bit5 shifted in at bit 8). XOR onto the air bits (MSB-first bytes)."""
    st, out = 0x100, []
    for _ in range(n):
        out.append(st & 1)
        fb = (st ^ (st >> 5)) & 1
        st = (st >> 1) | (fb << 8)
    return np.array(out, np.uint8)
