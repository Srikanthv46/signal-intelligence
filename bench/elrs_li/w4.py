"""Brute-force affine relations of weight <= 4 holding in >= frac of packets (robust to a few bad packets)."""
import numpy as np

_POP = np.array([bin(i).count("1") for i in range(256)], np.uint8)


def popcount_rows(X):
    return _POP[X].sum(-1, dtype=np.int32)


def relations(M, frac=0.9, max_w=4):
    P, B = M.shape
    C = np.packbits(M.T, axis=1)                     # B x ceil(P/8)
    out = []
    lo, hi = int((1 - frac) * P), int(np.ceil(frac * P))
    def chk(cnt):
        return (cnt <= lo) | (cnt >= hi)
    c1 = popcount_rows(C)
    for j in np.nonzero(chk(c1))[0]:
        out.append(((int(j),), int(c1[j] >= hi), float(max(c1[j], P - c1[j]) / P)))
    iu = np.triu_indices(B, 1)
    PX = C[iu[0]] ^ C[iu[1]]
    cnt = popcount_rows(PX)
    for k in np.nonzero(chk(cnt))[0]:
        out.append(((int(iu[0][k]), int(iu[1][k])), int(cnt[k] >= hi), float(max(cnt[k], P - cnt[k]) / P)))
    if max_w >= 3:
        for c in range(B):
            X = PX ^ C[c]
            cnt = popcount_rows(X)
            for k in np.nonzero(chk(cnt))[0]:
                a, b = int(iu[0][k]), int(iu[1][k])
                if c > b:
                    out.append(((a, b, c), int(cnt[k] >= hi), float(max(cnt[k], P - cnt[k]) / P)))
    if max_w >= 4:
        n = len(PX)
        for k in range(n):
            a, b = int(iu[0][k]), int(iu[1][k])
            sel = np.nonzero(iu[0][k + 1:] > b)[0] + k + 1     # pairs (c, d) with c > b
            if len(sel) == 0:
                continue
            X = PX[sel] ^ PX[k]
            cnt = popcount_rows(X)
            for s in sel[np.nonzero(chk(cnt))[0]]:
                kk = int(s)
                out.append(((a, b, int(iu[0][kk]), int(iu[1][kk])), int(popcount_rows(PX[kk] ^ PX[k]) >= hi),
                            float(max(popcount_rows(PX[kk] ^ PX[k]), P - popcount_rows(PX[kk] ^ PX[k])) / P)))
    return out
