"""Back end (bench, own code): 64-QAM max-log LLRs, WiMAX n=2304 r=1/2 LDPC (alist, MIT) normalised min-sum with an
affine parity target, scrambler, record parsing. Layout facts per mh1412 docs, to be re-measured."""
import numpy as np
from scipy.sparse import csr_matrix

LV = np.array([-7, -5, -3, -1, 1, 3, 5, 7])/np.sqrt(42)
GRAY = np.arange(8) ^ (np.arange(8) >> 1)
LAB = ((GRAY[:, None] >> np.array([2, 1, 0])) & 1).astype(np.uint8)   # MSB first

def llr64(z, noise_var):
    """z (...,) complex -> (..., 6) LLRs, I bits then Q bits, MSB first; positive = bit 0."""
    out = []
    for a in (z.real, z.imag):
        d = (a[..., None] - LV)**2
        for i in range(3):
            out.append((d[..., LAB[:, i] == 1].min(-1) - d[..., LAB[:, i] == 0].min(-1)) / noise_var)
    return np.stack(out, -1)

class LDPC:
    def __init__(self, alist):
        lines = open(alist).read().splitlines()
        n, m = map(int, lines[0].split())
        rows = [[int(v)-1 for v in ln.split() if int(v)] for ln in lines[4+n:4+n+m]]
        assert len(rows) == m, (len(rows), m)
        self.n, self.m = n, m
        self.rows = rows
        self.edges = np.concatenate(rows)
        self.chk = np.repeat(np.arange(m), [len(r) for r in rows])
        self.starts = np.r_[0, np.cumsum([len(r) for r in rows])[:-1]]
        self.H = csr_matrix((np.ones(len(self.edges), np.uint8), (self.chk, self.edges)), shape=(m, n))
        self.target = (np.arange(m)//96 == 5).astype(np.uint8)    # [mh] affine target, block row 5

    def syndrome_ok(self, hard):
        return not np.any(((self.H @ hard) % 2) ^ self.target)

    def decode(self, llr, iters=30, alpha=0.8):
        e, st, ck = self.edges, self.starts, self.chk
        msg = np.zeros(len(e)); tot = llr.astype(float).copy()
        hard = (tot < 0).astype(np.uint8)
        for it in range(iters):
            if self.syndrome_ok(hard): return hard, it, True
            ext = tot[e] - msg
            neg = ext < 0
            par = np.bitwise_xor.reduceat(neg, st)[ck] ^ self.target[ck] ^ neg
            mag = np.abs(ext)
            m1 = np.minimum.reduceat(mag, st)
            ismin = mag == m1[ck]
            m2 = np.minimum.reduceat(np.where(ismin, np.inf, mag), st)
            uniq = np.add.reduceat(ismin.astype(int), st) == 1
            mm = np.where(ismin & uniq[ck], m2[ck], m1[ck])
            msg = alpha*np.where(par, -mm, mm)
            tot = llr + np.bincount(e, weights=msg, minlength=self.n)
            hard = (tot < 0).astype(np.uint8)
        return hard, iters, self.syndrome_ok(hard)

def scrambler(n=32767):
    b = [1]*15
    for i in range(15, n): b.append(b[i-14] ^ b[i-15])
    return np.array(b, np.uint8)
