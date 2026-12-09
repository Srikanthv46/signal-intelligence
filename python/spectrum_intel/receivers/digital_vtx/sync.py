"""
sync.py -- the sync / reference sequences of a blind CP-OFDM link (vendor independent, research).

A protocol's fixed symbols are its fingerprint: data never repeats, sync and reference symbols do. Most drone
links (every DJI generation, LTE-derived links, DroneID) build them from Zadoff-Chu sequences. A ZC of root u and
length L, x[n] = exp(-j pi u n (n+1) / L), has a constant second difference on its subcarriers:

    X[n+2] X*[n+1]^2 X[n] = exp(-j 2 pi u / L)    whatever the symbol timing (a linear phase) and the channel phase

so the coherence |mean(second difference)| tests "is this symbol a ZC" on each symbol by itself, and its angle
gives u / L. Measured on (bench 2026-10-31, labelled captures):
  DJI O4+ (Mini 5 Pro)   15 kHz: ZC-1201 root 232 once per burst (80 us before it), and odd-subcarrier
                         ZC-601 root 136 references twice per 13-symbol block
  DJI O4 (Mini 4 Pro, 2026-10 firmware)  30 kHz: ZC-601 root 155 at every 2.5 ms frame start
  DJI O4 (Mini 4 Pro, older firmware)    30 kHz: ZC-601 root 291 at the frame start (link SNR ~5 dB; 2026-11-01)
  DJI O2 (Mini 2 SE)     15 kHz: ZC-601 root 365 at the start of every 0.5 ms slot (the root is chosen at pairing, not per unit)

Steps, on the link's slice (centred, Tu an integer number of samples, from blind_links):
  1. symbols: per burst, the symbol grid folded from the CP metric, plus the strongest CP peak in the two symbol
     periods before the burst (a burst-start sync can stand off the grid: O4+ leads by 272 samples at 30.72 MSps);
     fractional CFO from the CP phase; FFT of each symbol from mid-CP.
  2. per symbol, three branches of the band's subcarriers: contiguous (the DC bin a gap in the index, DJI mapping),
     even and odd (comb-2). The ZC coherence of each branch, on the subcarriers above 5 % of the symbol's median
     power; a symbol is a ZC symbol when a branch exceeds max(ZC_COH, ZC_K / sqrt(pairs)). A contiguous ZC is also
     a chirp on each comb branch, so a comb is only reported when the contiguous branch is not coherent; even and
     odd both coherent with different angles = a dual comb.
  2b. burst-start symbols (position 0 / -1) the test misses at low SNR: the first difference A[n+1] A*[n] of a ZC is
     a tone at -u / L (noise squared instead of cubed, ~6 dB more sensitive): peak coherence > D1_K / sqrt(pairs).
  3. ZC symbols are clustered by (branch, angle). Per cluster: u / L from the circular mean angle; length L =
     the prime closest above the cluster's occupied index span (full coverage: DJI uses used + 1 = 601 / 1201),
     else (band cut by the capture) a standard length 601 / 1201 above the span; root u = round(L u/L) +- 1 by
     exact correlation over the cluster's symbols (max over the linear phase), accepted at >= ROOT_MIN.
  4. cadence: symbols per TDD frame, phase in the frame, spacing in symbols, position in the burst. With >= 4
     symbols the frame is refined from the sequence's own times (most symbols within FRAME_TOL_S of the grid).

fingerprint(y, ofs, tu, ts, bw, runs, frame_s) -> dict(sequences=[...], n_symbols=...).
"""
from __future__ import annotations

import numpy as np

ZC_COH = 0.35            # per-symbol branch coherence (noise ~ 1/sqrt(pairs): 0.04 at 600 tones)
ZC_K = 6.0               # and > ZC_K / sqrt(pairs)
MIN_TONES = 48           # tones per branch
POW_MIN = 0.05           # a tone is used when its power > POW_MIN x the symbol's median band power
CLUSTER_RAD = 0.04       # same sequence: angles within this (u / L within 0.0064)
ROOT_MIN = 0.45          # exact-root correlation (noise ~ 3 / sqrt(tones))
STD_LENGTHS = (601, 1201)
MAX_SYMBOLS = 1200       # per link (latency)
SCAN_SYMS = 4            # symbols per candidate root in the scan (the best one is confirmed on up to 16)
OCC_REL = 0.25           # a sequence tone: power > OCC_REL x the branch's median live power (mean over its symbols)
OCC_RUN = 9              # ... by a majority of OCC_RUN neighbouring tones
FLAT_UL = 0.02           # an unresolved cluster with u / L this close to 0 / 1 is near-flat phase (a tone), not a ZC
MIN_UNRESOLVED = 3       # an unresolved cluster needs this many symbols (1-2 noise symbols are not a sequence)
D1_K = 5.0               # burst-start first-difference peak coherence > D1_K / sqrt(pairs) (noise median ~2.8)
FRAME_REFINE_MIN = 4     # symbols of a sequence to refine the TDD frame from its times (periodogram)
FRAME_REFINE_STEP = 5e-4  # ... over the link's frame estimate x (1 +- FRAME_REFINE_N x FRAME_REFINE_STEP)
FRAME_REFINE_N = 100
FRAME_TOL_S = 50e-6      # a symbol on the frame grid: within this of it
FRAME_ANCHORS = 64       # symbols tried as the grid anchor (latency)
MAX_SEQ = 4


def _movsum(v, k):
    c = np.concatenate(([0], np.cumsum(v)))
    return c[k:] - c[:-k]


def _isprime(n):
    return n > 2 and n % 2 == 1 and all(n % d for d in range(3, int(n ** 0.5) + 1, 2))


def _symbols(y, N, ncp, Lf, runs, ofs):
    """[(sample index of the symbol start, run index, position in run)] on each run's folded grid, plus a
    burst-start symbol off the grid (position -1)."""
    c = y[:-N] * np.conj(y[N:])
    e = (np.abs(y[:-N]) ** 2 + np.abs(y[N:]) ** 2) / 2
    cs, es = _movsum(c, ncp), _movsum(e, ncp)
    m = np.abs(cs) / (es + 1e-30)
    out = []
    for ri, (t0, t1, _) in enumerate(runs):
        a, b = max(0, int(t0 * ofs)), min(len(m) - 1, int(t1 * ofs))
        n_sym = int((b - a) // Lf)
        if n_sym < 3:
            continue
        i = np.arange(n_sym)
        G = np.minimum(np.round(a + np.arange(int(np.ceil(Lf)))[:, None] + i[None, :] * Lf).astype(int), len(m) - 1)
        st = G[int(np.argmax(m[G].sum(1)))]
        st = st[st + ncp + N <= len(y)]
        out += [(int(s), ri, k) for k, s in enumerate(st)]
        if len(st):                                       # off-grid lead: best CP peak in the two periods before
            lo_ = max(0, int(st[0] - 2 * Lf)); hi_ = int(st[0] - 0.5 * Lf)
            if hi_ > lo_:
                j = lo_ + int(np.argmax(m[lo_:hi_]))
                if m[j] > 0.5 and abs(j - (st[0] - Lf)) > ncp // 4:
                    out.append((j, ri, -1))
    out.sort()
    return out[:MAX_SYMBOLS], cs


def _branch_dd(n, A):
    """Mean second difference over consecutive indices of one branch: (complex mean, pairs)."""
    ok1 = np.diff(n) == 1
    D = A[1:] * np.conj(A[:-1])
    ok2 = ok1[1:] & ok1[:-1]
    DD = (D[1:] * np.conj(D[:-1]))[ok2]
    return (DD.mean() if len(DD) else 0j), int(len(DD))


def _branches(k):
    """index arrays of the three branches over subcarriers k (DC excluded): name -> (mask, sequence index)."""
    nz = k != 0
    out = {"contiguous": (nz, k - k.min())}
    for name, par in (("comb2_even", 0), ("comb2_odd", 1)):
        msk = nz & (k % 2 == par)
        kk = k[msk]
        out[name] = (msk, np.zeros(len(k), int) if not len(kk) else (k - kk.min()) // 2)
    return out


def _exact(Vs, n, L, u):
    """Mean over symbols of max_t |sum A exp(+j pi u n (n+1) / L) e^(j t n)| / tones (A = unit phasors)."""
    z = np.exp(1j * np.pi * u * n * (n + 1.0) / L)
    nf = 1 << int(np.ceil(np.log2(2 * (n.max() + 1))))
    acc = 0.0
    for A in Vs:
        g = np.zeros(nf, complex)
        g[n] = A * z
        acc += np.abs(np.fft.fft(g)).max() / len(A)
    return acc / len(Vs)


def fingerprint(y, ofs, tu, ts, bw, runs, frame_s=None):
    """y: the link's slice (centred, `ofs` samples/s, Tu ~ an integer number of samples); runs: [(t0_s, t1_s, n)]."""
    out = dict(sequences=[], n_symbols=0)
    if y is None or not runs:
        return out
    N = int(round(tu * ofs))
    ncp = int(round((ts - tu) * ofs))
    Lf = ts * ofs
    if ncp < 2 or len(y) < 4 * N:
        return out
    syms, cs = _symbols(y, N, ncp, Lf, runs, ofs)
    if not syms:
        return out
    st = np.array([s for s, _, _ in syms])
    good = st[st + ncp <= len(cs)]
    eps = np.angle(np.sum(cs[good])) / (2 * np.pi * N) if len(good) else 0.0     # cycles / sample
    off = ncp // 2
    W = st[:, None] + off + np.arange(N)[None, :]
    X = np.fft.fftshift(np.fft.fft(y[W] * np.exp(2j * np.pi * eps * W), axis=1), axes=1)
    K = int(np.floor(bw / 2 * tu)) + 2
    k = np.arange(-K, K + 1)
    Xb = X[:, k + N // 2]
    P = np.abs(Xb) ** 2
    br = _branches(k)
    out["n_symbols"] = int(len(st))
    # 2. per-symbol branch coherence
    rec = []                                   # (symbol, branch, coherence, angle)
    for i in range(len(st)):
        live = P[i] > POW_MIN * np.median(P[i])
        res = {}
        for name, (msk, idx) in br.items():
            sel = msk & live
            if sel.sum() < MIN_TONES:
                continue
            A = Xb[i, sel] / (np.abs(Xb[i, sel]) + 1e-30)
            d, npair = _branch_dd(idx[sel], A)
            if npair < MIN_TONES:
                continue
            coh = abs(d)
            if coh > max(ZC_COH, ZC_K / np.sqrt(npair)):
                res[name] = (coh, float(np.angle(d)))
        if "contiguous" in res:
            rec.append((i, "contiguous") + res["contiguous"])
        elif "comb2_even" in res and "comb2_odd" in res and \
                abs(np.angle(np.exp(1j * (res["comb2_even"][1] - res["comb2_odd"][1])))) > CLUSTER_RAD:
            rec.append((i, "comb2_dual_even") + res["comb2_even"])
            rec.append((i, "comb2_dual_odd") + res["comb2_odd"])
        else:
            rec += [(i, n_) + res[n_] for n_ in ("comb2_even", "comb2_odd") if n_ in res]
    # 2b. burst-start symbols the coherence test missed (low SNR): the first difference A[n+1] A*[n] of a ZC is
    # a tone at -u / L (noise squared, not cubed); its peak coherence > D1_K / sqrt(pairs)
    have = {r[0] for r in rec if r[1] == "contiguous"}
    msk, idx = br["contiguous"]
    for i in range(len(st)):
        if syms[i][2] > 0 or i in have:
            continue
        sel = msk & (P[i] > POW_MIN * np.median(P[i]))
        n = idx[sel]
        A = Xb[i, sel] / (np.abs(Xb[i, sel]) + 1e-30)
        ok = np.diff(n) == 1
        npair = int(ok.sum())
        if npair < MIN_TONES:
            continue
        nf = 1 << int(np.ceil(np.log2(4 * (n.max() + 1))))
        g = np.zeros(nf, complex)
        g[n[:-1][ok]] = (A[1:] * np.conj(A[:-1]))[ok]
        F = np.abs(np.fft.fft(g))
        j = int(np.argmax(F))
        coh = float(F[j]) / npair
        if coh > D1_K / np.sqrt(npair):
            rec.append((i, "contiguous", coh, float(np.angle(np.exp(2j * np.pi * j / nf)))))
    # 3. clusters by (branch, angle)
    cl = []
    for r in sorted(rec, key=lambda q: -q[2]):
        for c in cl:
            if c["branch"] == r[1] and abs(np.angle(np.exp(1j * (r[3] - c["angle"])))) < CLUSTER_RAD:
                c["members"].append(r)
                break
        else:
            cl.append(dict(branch=r[1], angle=r[3], members=[r]))
    t = st / ofs

    def resolve(c):
        """(L, root, corr, basis, ratio, occ) of a cluster: L from the primes near its occupied index span (DJI:
        used + 1) or, when the band is cut, the standard lengths above it; root by exact correlation in a window
        around L u/L (the per-symbol angle scatters ~1 % of L at ~0.5 coherence)."""
        mem = c["members"]
        idx = sorted(m[0] for m in mem)
        ang = float(np.angle(np.mean([np.exp(1j * m[3]) for m in mem])))
        ratio = (-ang / (2 * np.pi)) % 1.0
        msk, sidx = br[c["bname"]]
        pm = P[idx].mean(0)
        # occupied core of the branch: tones > OCC_REL x the median live power, by a majority over OCC_RUN
        # neighbours (noise tones beside the sequence must not widen the span)
        bi = np.flatnonzero(msk)
        on = (pm[bi] > OCC_REL * np.median(pm[bi][pm[bi] > POW_MIN * np.median(pm[bi])])).astype(float)
        core = np.convolve(on, np.ones(OCC_RUN) / OCC_RUN, "same") > 0.5
        occ = np.zeros(len(msk), bool)
        if core.any():
            j0, j1 = np.flatnonzero(core)[[0, -1]]
            occ[bi[j0:j1 + 1]] = True
        n_occ = sidx[occ]
        span = int(n_occ.max() - n_occ.min() + 1) if len(n_occ) else 0
        if span < MIN_TONES:
            return None, None, 0.0, None, ratio, occ
        nn = n_occ - n_occ.min()
        Vs = [Xb[i, occ] / (np.abs(Xb[i, occ]) + 1e-30) for i in idx[:16]]
        Ls = [(p, "span") for p in range(int(0.98 * span), span + 3) if _isprime(p)]
        Ls += [(s, "span" if abs(s - span) <= 2 else "standard length (band cut)") for s in STD_LENGTHS
               if 0.75 * s <= span <= 1.05 * s and all(s != p for p, _ in Ls)]
        best = (0.0, None, None, None)
        for L, basis in Ls:                                # scan on 4 symbols, confirm the best on up to 16
            u0, w = int(round(L * ratio)), max(1, int(np.ceil(0.012 * L)))
            for u in range(u0 - w, u0 + w + 1):
                if 0 < u < L:
                    q = _exact(Vs[:SCAN_SYMS], nn, L, u)
                    if q > best[0]:
                        best = (q, L, u, basis)
        _, L, root, basis = best
        corr = _exact(Vs, nn, L, root) if root is not None else 0.0
        if corr < ROOT_MIN:
            return None, None, corr, None, ratio, occ
        return L, root, corr, basis, ratio, occ

    for c in cl:
        c["bname"] = "comb2_even" if c["branch"].endswith("even") else "comb2_odd" if c["branch"].endswith("odd") \
            else "contiguous"
        c["L"], c["root"], c["corr"], c["basis"], c["ratio"], c["occ"] = resolve(c)
    # clusters that resolve to the same sequence are one (a noisy angle can split it); unresolved near-flat phase
    # (u / L ~ 0: a tone, an empty symbol) is not a ZC
    merged = []
    for c in sorted(cl, key=lambda c: -len(c["members"])):
        if c["root"] is None and (min(c["ratio"], 1 - c["ratio"]) < FLAT_UL or len(c["members"]) < MIN_UNRESOLVED):
            continue
        h = next((m for m in merged if c["root"] is not None and (m["branch"], m["L"], m["root"]) ==
                  (c["branch"], c["L"], c["root"])), None)
        if h is not None:
            h["members"] += c["members"]
            h["corr"] = max(h["corr"], c["corr"])
        else:
            merged.append(c)
    seqs = []
    for c in merged:
        mem = sorted(c["members"])
        idx = [m[0] for m in mem]
        L, root, corr, basis, ratio, occ = c["L"], c["root"], c["corr"], c["basis"], c["ratio"], c["occ"]
        bname = c["bname"]
        tt = t[idx]
        pos = [syms[i][2] for i in idx]
        sp = np.diff(tt) / ts
        sp = np.round(sp[(sp > 0.5) & (sp < 60)]).astype(int)
        spv, spn = np.unique(sp, return_counts=True)
        seq = dict(kind="zadoff_chu", mapping=c["branch"].replace("_even", "").replace("_odd", "")
                   if c["branch"].startswith("comb2_dual") else c["branch"],
                   branch=bname, length=L, root=root, length_basis=basis,
                   u_over_l=round(root / L, 4) if root else round(ratio, 4),
                   root_corr=round(float(corr), 2), coherence=round(float(np.median([m[2] for m in mem])), 2),
                   n_symbols=len(idx), tones=int(occ.sum()),
                   spacing_symbols=[int(v) for v in spv[np.argsort(-spn, kind="stable")][:3]],
                   burst_position=int(np.bincount(np.array(pos) + 1).argmax()) - 1)
        if frame_s:
            fr, inl = frame_s, np.ones(len(tt), bool)
            if len(idx) >= FRAME_REFINE_MIN:
                # the sequence times give the frame better than jittery low-SNR bursts: the period (and anchor
                # symbol) that puts the most symbols within FRAME_TOL_S of the grid, then the least deviation; a
                # frame-timing jump in the capture leaves the minority out
                best = (-1, 0.0)
                anc = tt[:FRAME_ANCHORS]
                for P in frame_s * (1 + FRAME_REFINE_STEP * np.arange(-FRAME_REFINE_N, FRAME_REFINE_N + 1)):
                    d = np.abs(np.mod(tt[None, :] - anc[:, None] + P / 2, P) - P / 2)
                    ok = d < FRAME_TOL_S
                    cnt = ok.sum(1)
                    dev = np.where(ok, d, 0.0).sum(1)
                    a = int(np.argmin(np.where(cnt == cnt.max(), dev, np.inf)))
                    if cnt[a] > best[0] or (cnt[a] == best[0] and dev[a] < best[1]):
                        best = (int(cnt[a]), float(dev[a]), float(P), ok[a])
                fr, inl = best[2], best[3]
            ph = (tt % fr) / fr * 2 * np.pi
            mph = float(np.angle(np.mean(np.exp(1j * ph[inl]))) % (2 * np.pi))
            spread = float(np.median(np.abs(np.angle(np.exp(1j * (ph - mph)))))) / (2 * np.pi) * fr
            n_fr = sum(max(1.0, (b - a) / fr) for a, b, _ in runs)
            seq.update(frame_us=round(fr * 1e6, 1), frame_phase_us=round(mph / (2 * np.pi) * fr * 1e6, 1),
                       frame_phase_spread_us=round(spread * 1e6, 1),
                       per_frame=round(len(idx) / max(1.0, n_fr), 2))
        seqs.append(seq)
    seqs.sort(key=lambda s: (-(s["root"] is not None), -s["n_symbols"]))
    out["sequences"] = seqs[:MAX_SEQ]
    return out
