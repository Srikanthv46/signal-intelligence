"""GF(2) tools for blind code recognition of SX1280 long-interleaved LoRa payloads (bench 2026-12-08).

Each packet's payload symbols -> bits (a candidate symbol->bit map). A linear block code with any fixed bit permutation
and a fixed whitening XOR leaves affine relations among bit positions that hold for every packet: the rank of
[bits | 1] over many packets drops well below the bit count, and low-weight relations (Hamming parity checks) show
which positions form one codeword."""
import json
from collections import defaultdict

import numpy as np


def load(path, sf, n_sym, skip=0, min_snr=None, min_pay=None):
    """Unique packets (vals[skip:skip+n_sym]) of spreading factor sf. Image / ghost copies of one packet in a file
    are merged by their symbol values; the best-SNR copy is kept."""
    best = {}
    for line in open(path):
        d = json.loads(line)
        if d["sf"] != sf or len(d["vals"]) < skip + n_sym:
            continue
        if min_pay is not None and d["n_pay"] < min_pay:
            continue
        if min_snr is not None and d["snr"] < min_snr:
            continue
        v = tuple(d["vals"][skip:skip + n_sym])
        k = (d["file"], round(d["t_us"] / 200), v)
        if k not in best or d["snr"] > best[k]["snr"]:
            best[k] = d
    # the same packet can be walked twice in one file (image + ghost): keep one per (file, symbols)
    seen, out = set(), []
    for k, d in sorted(best.items(), key=lambda kv: -kv[1]["snr"]):
        kk = (k[0], k[2])
        if kk in seen:
            continue
        seen.add(kk)
        out.append(d)
    return out


def sym_bits(vals, sf, mapping):
    """symbols -> bit matrix (n_sym x sf), MSB first. mapping: (offset, gray) with offset subtracted mod N and gray
    'none' | 'dec' (v ^ v>>1, LoRa's demap) | 'inv' (inverse Gray)."""
    off, gray = mapping
    N = 1 << sf
    v = (np.asarray(vals, np.int64) - off) % N
    if gray == "dec":
        v = v ^ (v >> 1)
    elif gray == "inv":
        g = v.copy()
        s = v >> 1
        while s.any():
            g ^= s
            s >>= 1
        v = g
    return ((v[:, None] >> np.arange(sf - 1, -1, -1)[None, :]) & 1).astype(np.uint8)


def matrix(pkts, sf, n_sym, skip, mapping):
    return np.array([sym_bits(p["vals"][skip:skip + n_sym], sf, mapping).ravel() for p in pkts], np.uint8)


def rank(M):
    """GF(2) rank of a 0/1 matrix (rows = packets)."""
    rows = [int("".join(map(str, r)), 2) for r in M]
    r, basis = 0, {}
    for x in rows:
        while x:
            h = x.bit_length() - 1
            if h in basis:
                x ^= basis[h]
            else:
                basis[h] = x
                r += 1
                break
    return r


def nullspace(M):
    """Basis of {c : M c = 0} over GF(2) (columns of M), as 0/1 arrays."""
    A = M.copy() % 2
    n_r, n_c = A.shape
    piv, r = [], 0
    for c in range(n_c):
        p = next((i for i in range(r, n_r) if A[i, c]), None)
        if p is None:
            continue
        A[[r, p]] = A[[p, r]]
        for i in range(n_r):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        piv.append(c)
        r += 1
        if r == n_r:
            break
    free = [c for c in range(n_c) if c not in piv]
    out = []
    for f in free:
        v = np.zeros(n_c, np.uint8)
        v[f] = 1
        for i, c in enumerate(piv):
            if A[i, f]:
                v[c] = 1
        out.append(v)
    return np.array(out, np.uint8)


def low_weight_relations(M, max_w=4, min_frac=0.97):
    """Affine relations sum(bits[S]) = const holding for >= min_frac of packets, |S| <= max_w (2..4), found by hashing
    column XORs. Returns [(positions tuple, const, fraction)]."""
    P, B = M.shape
    cols = [np.packbits(M[:, j]).tobytes() for j in range(B)]
    ones = np.packbits(np.ones(P, np.uint8)).tobytes()
    ci = [int.from_bytes(c, "big") for c in cols]
    allone = int.from_bytes(ones, "big")
    need = int(np.ceil(min_frac * P))

    def frac_ok(x):
        z = P - bin(x).count("1")                      # rows where the XOR is 0
        if z >= need:
            return 0, z / P
        if P - z >= need:
            return 1, (P - z) / P
        return None

    out = []
    for j in range(B):
        r = frac_ok(ci[j])
        if r:
            out.append(((j,), r[0], r[1]))            # constant bit
    pair = defaultdict(list)
    for i in range(B):
        for j in range(i + 1, B):
            x = ci[i] ^ ci[j]
            r = frac_ok(x)
            if r:
                out.append(((i, j), r[0], r[1]))
            pair[x].append((i, j))
            pair[x ^ allone].append((i, j))
    if max_w >= 4:
        seen = set()
        for x, lst in pair.items():
            if len(lst) < 2:
                continue
            for a in range(len(lst)):
                for b in range(a + 1, len(lst)):
                    s = set(lst[a]) ^ set(lst[b])
                    if len(s) == 4:
                        t = tuple(sorted(s))
                        if t not in seen:
                            seen.add(t)
                            y = 0
                            for q in t:
                                y ^= ci[q]
                            r = frac_ok(y)
                            if r:
                                out.append((t, r[0], r[1]))
    if max_w >= 3:
        # weight 3: a pair XOR equal to a single column (or its complement)
        single = defaultdict(list)
        for k in range(B):
            single[ci[k]].append(k)
            single[ci[k] ^ allone].append(k)
        seen3 = set()
        for x, lst in pair.items():
            for k in single.get(x, []):
                for (i, j) in lst:
                    if k not in (i, j):
                        t = tuple(sorted((i, j, k)))
                        if t not in seen3:
                            seen3.add(t)
                            r = frac_ok(ci[i] ^ ci[j] ^ ci[k])
                            if r:
                                out.append((t, r[0], r[1]))
    return out


def gray(v, kind):
    v = np.asarray(v, np.int64)
    if kind == "dec":
        return v ^ (v >> 1)
    if kind == "inv":
        g = v.copy(); s = v >> 1
        while s.any():
            g ^= s; s >>= 1
        return g
    return v


def lora_bits(vals, sf, n_sym, kind, n_red=8, red=2):
    """Legacy-like domain: (s-1) mod N; the first n_red symbols carry sf-red bits (low bits dropped), then Gray."""
    N = 1 << sf
    v = (np.asarray(vals[:n_sym], np.int64) - 1) % N
    out = []
    for i, x in enumerate(v):
        w = sf - red if i < n_red else sf
        y = int(gray(np.array([x >> (sf - w)]) if False else np.array([x >> red if i < n_red else x]), kind)[0])
        out += [(y >> (w - 1 - k)) & 1 for k in range(w)]
    return np.array(out, np.uint8)
