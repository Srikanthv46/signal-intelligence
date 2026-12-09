"""Sparse vectors of the null space (affine bit relations) by random information sets."""
import numpy as np


def rref_null(M):
    """Null-space basis (rows) of M (P x B, 0/1) over GF(2)."""
    A = (M % 2).astype(np.uint8).copy()
    n_r, n_c = A.shape
    piv, r = [], 0
    for c in range(n_c):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        p = r + nz[0]
        if p != r:
            A[[r, p]] = A[[p, r]]
        rows = np.nonzero(A[:, c])[0]
        rows = rows[rows != r]
        A[rows] ^= A[r]
        piv.append(c); r += 1
        if r == n_r:
            break
    free = [c for c in range(n_c) if c not in set(piv)]
    N = np.zeros((len(free), n_c), np.uint8)
    for k, f in enumerate(free):
        N[k, f] = 1
        for i, c in enumerate(piv):
            if A[i, f]:
                N[k, c] = 1
    return N


def sparse_relations(N, iters=3000, rng=None, max_w=12):
    """Random column orders; systematic form of the null basis N; collect rows (and pair sums) of low weight."""
    rng = rng or np.random.default_rng(0)
    k, n = N.shape
    found = {}
    for _ in range(iters):
        perm = rng.permutation(n)
        A = N[:, perm].copy()
        r = 0
        for c in range(n):
            nz = np.nonzero(A[r:, c])[0]
            if len(nz) == 0:
                continue
            p = r + nz[0]
            if p != r:
                A[[r, p]] = A[[p, r]]
            rows = np.nonzero(A[:, c])[0]
            rows = rows[rows != r]
            A[rows] ^= A[r]
            r += 1
            if r == k:
                break
        B = np.zeros_like(A)
        B[:, perm] = A
        cand = list(B)
        w = B.sum(1)
        idx = np.argsort(w)[:12]
        for i in idx:
            for j in idx:
                if i < j:
                    cand.append(B[i] ^ B[j])
        for v in cand:
            wt = int(v.sum())
            if 0 < wt <= max_w:
                found[v.tobytes()] = v
    return list(found.values())
