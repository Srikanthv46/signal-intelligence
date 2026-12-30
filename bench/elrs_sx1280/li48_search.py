"""SX1280 long-interleaving at CR 4/8 (ExpressLRS 2.4 GHz 150 Hz, SF7, OTA4 8 bytes): search the symbol -> bit ->
codeword mapping on one clean packet (2026-12-21, capture 20261221_180215_753). Score = codewords that are valid
Hamming(8,4) words (no correction, no detected error): a wrong mapping scores ~1 of 16 by chance."""
import itertools, sys, json
import numpy as np
from spectrum_intel.receivers.rc_link import lora_phy as P

SF, N, LEN, CW = 7, 128, 8, 8
VALS = [17, 101, 121, 77, 121, 85, 49, 37, 104, 66, 55, 39, 25, 93, 54, 39, 8, 88, 109, 66, 62, 94]
if len(sys.argv) > 1:
    VALS = json.loads(sys.argv[1])

def inv_gray(v):
    m = v >> 1
    while m:
        v ^= m; m >>= 1
    return v

def bits_of(vals, off, gmode, red, redmode, msb, flip):
    out = []
    for i, s in enumerate(vals):
        v = (s - off) % N
        if flip: v = (N - v) % N
        w = SF
        if i < red:
            w = SF - 2
            v = (v >> 2) if redmode == 0 else (v & ((1 << w) - 1)) if redmode == 1 else ((v + 2) >> 2) % (1 << w)
        g = v ^ (v >> 1) if gmode == 0 else inv_gray(v) if gmode == 1 else v
        bb = [(g >> j) & 1 for j in range(w)]
        out += bb[::-1] if msb else bb
    return out

def score(bits, imode, nbits_skip=0):
    n_cw = 2 * LEN
    b = bits[nbits_skip:]
    if len(b) < n_cw * CW: return -1, None
    ok = 0; cws = []
    for c in range(n_cw):
        if imode == 0: cw = [b[k * n_cw + c] for k in range(CW)]
        elif imode == 1: cw = [b[c * CW + k] for k in range(CW)]
        elif imode == 2: cw = [b[k * n_cw + c] for k in range(CW)][::-1]
        else: cw = [b[c * CW + k] for k in range(CW)][::-1]
        n, cc, bb = P._hamming(cw, CW)
        ok += (not cc and not bb); cws.append(n)
    return ok, cws

res = []
for off, gmode, red, redmode, msb, flip, imode, skip in itertools.product((1, 0, -1, 2), (0, 1, 2), (8, 0), (0, 1, 2), (0, 1), (0, 1), (0, 1, 2, 3), (0, 1, 2, 3, 4, 5, 6, 7, 8)):
    if red == 0 and redmode: continue
    s, cws = score(bits_of(VALS, off, gmode, red, redmode, msb, flip), imode, skip)
    res.append((s, dict(off=off, gray=gmode, red=red, redmode=redmode, msb=msb, flip=flip, imode=imode, skip=skip), cws))
res.sort(key=lambda r: -r[0])
for r in res[:12]: print(r[0], r[1])
print('baseline (library rule):', score(bits_of(VALS, 1, 0, 8, 0, 0, 0), 0)[0])
