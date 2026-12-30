"""Ground truth, independent of the library's detector (bench 2026-12-23): every ExpressLRS 2.4 GHz LoRa packet in a
capture, by brute-force dechirping on the ELRS channel raster.

    python gt.py --out gt.jsonl <sigmf-data> [...]

1. Channelise once: FFT of the (zero-padded) block, the +-812.5 kHz around each in-band ELRS channel (2400.4 + k MHz)
   -> 1.625 MSps (2 samples per chip at BW 812.5 kHz).
2. Per channel, SF 5..8, both IQ polarities (inverted = the conjugate signal): dechirp windows of one symbol at a
   quarter-symbol hop, folded 2N-point spectrum (bins k, k+N) -> N bins.
3. Preamble = >= 4 consecutive symbol windows whose peak sits in the same bin (+-1) with peak/mean > R.
4. SFD: two down-chirp windows whose tone bin p_d gives with the preamble bin p_u the CFO (p_u + p_d)/2 and the
   timing (p_u - p_d)/2; both half-symbol readings are tried; the one whose 2 SFD windows and payload windows read
   the sharpest peaks wins.
5. Payload symbol values on the aligned grid (value = peak - CFO bin), up to 40 symbols; the payload end by energy.
Decoding of the values (oracle, separately): lora_phy.decode_li + elrs.parse / crc_init (bench-verified layout).
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

FS, BW, OS = 61.44e6, 812.5e3, 2
FOUT = BW * OS
NB = 82 * 24576                     # 2,015,232: NB * FOUT / FS = 53300 exactly
M = NB * 1625 // 61440
CH0, CHSP, NCH = 2400.4e6, 1e6, 80


def load(path):
    if os.path.isdir(path):
        path = glob.glob(os.path.join(path, "*.sigmf-data"))[0]
    raw = np.fromfile(path, np.int16).astype(np.float32)
    meta = json.load(open(path.replace(".sigmf-data", ".sigmf-meta")))
    fc = meta["captures"][0]["core:frequency"]
    return (raw[0::2] + 1j * raw[1::2]).astype(np.complex64) / 2048.0, path, fc


def channelise(x, fc, chans=None):
    n = len(x)
    X = np.fft.fft(np.r_[x, np.zeros(NB - n, np.complex64)])
    df = FS / NB
    out = {}
    for k in (range(NCH) if chans is None else chans):
        f = CH0 + k * CHSP
        if abs(f - fc) > FS / 2 - 1.0e6:
            continue
        c = int(round((f - fc) / df))
        idx = (c + np.arange(-M // 2, M // 2)) % NB
        Y = np.fft.ifftshift(X[idx])
        y = np.fft.ifft(Y).astype(np.complex64) * (M / NB)
        out[k] = y[: int(n * FOUT / FS)]
    return out


def upchirp(N):
    n = np.arange(OS * N)
    return np.exp(2j * np.pi * (n * n / (2 * OS * OS * N) - n / (2 * OS))).astype(np.complex64)


def spectra(y, sf, starts):
    """Folded dechirped power (len(starts) x N) of up-chirp windows starting at the given sample indices."""
    N = 1 << sf
    L = OS * N
    ref = np.conj(upchirp(N))
    starts = np.asarray(starts)
    ok = (starts >= 0) & (starts + L <= len(y))
    P = np.zeros((len(starts), N), np.float32)
    if ok.any():
        idx = starts[ok, None] + np.arange(L)[None, :]
        S = np.fft.fft(y[idx] * ref[None, :], axis=1)
        A = np.abs(S) ** 2
        P[ok] = A[:, :N] + A[:, N:]
    return P


def find_preambles(y, sf, R=8.0, min_run=4):
    N = 1 << sf
    hop = OS * N // 4
    starts = np.arange(0, len(y) - OS * N, hop)
    P = spectra(y, sf, starts)
    mu = P.mean(1) + 1e-20
    pk = P.argmax(1)
    r = P[np.arange(len(P)), pk] / mu
    cands = []
    for ph in range(4):
        w = np.arange(ph, len(P), 4)
        run = []
        for j in w:
            good = r[j] > R
            if good and run and min((pk[j] - pk[run[-1]]) % N, (pk[run[-1]] - pk[j]) % N) <= 1:
                run.append(j)
                continue
            if len(run) >= min_run:
                cands.append((run[0], run[-1], int(np.median(pk[run])), float(np.mean(r[run]))))
            run = [j] if good else []
        if len(run) >= min_run:
            cands.append((run[0], run[-1], int(np.median(pk[run])), float(np.mean(r[run]))))
    # one candidate per preamble: overlapping runs (other hop phases) -> keep the strongest
    cands.sort(key=lambda c: -c[3])
    kept = []
    for c in cands:
        if all(c[1] < k[0] - 1 or c[0] > k[1] + 1 for k in kept):
            kept.append(c)
    return [(starts[a], starts[b], p, rr) for a, b, p, rr in kept], hop


def frac_peak(p):
    """Peak bin of a circular spectrum with parabolic (log) interpolation."""
    N = len(p)
    k = int(np.argmax(p))
    a, b, c = np.log(p[(k - 1) % N] + 1e-20), np.log(p[k] + 1e-20), np.log(p[(k + 1) % N] + 1e-20)
    d = a - 2 * b + c
    return k + (0.5 * (a - c) / d if d < 0 else 0.0)


def find_preambles_sum(y, sf, T=37.0, K=8):
    """Weak preambles: per bin, the sum of K symbol windows' normalised power (one hop phase, a symbol apart) above T
    (noise: Gamma(K, 1); T 37 = about 0.01 false peaks per capture and SF over 61 channels). The run is extended
    while each further window keeps the bin (+-1) with power > 2."""
    N = 1 << sf
    hop = OS * N // 4
    starts = np.arange(0, len(y) - OS * N, hop)
    P = spectra(y, sf, starts)
    P /= P.mean(1, keepdims=True) + 1e-20
    n = len(P)
    if n < 4 * K:
        return [], hop
    S = np.zeros((n - 4 * (K - 1), N), np.float32)
    for j in range(K):
        S += P[4 * j: 4 * j + len(S)]
    best = S.max(1)
    cands = []
    w = int(np.argmax(best))
    used = np.zeros(len(S), bool)
    order = np.argsort(-best)
    for w in order:
        if best[w] < T:
            break
        if used[max(0, w - 4 * K): w + 4 * K].any():
            continue
        used[w] = True
        b = int(np.argmax(S[w]))
        a, e = w, w + 4 * (K - 1)
        while a - 4 >= 0 and P[a - 4, [(b - 1) % N, b, (b + 1) % N]].max() > 2:
            a -= 4
        while e + 4 < n and P[e + 4, [(b - 1) % N, b, (b + 1) % N]].max() > 2:
            e += 4
        cands.append((starts[a], starts[e], b, float(best[w] / K)))
    return cands, hop


def walk(y, sf, pre0, pre1, p_u, max_pay=48, sfd_min=4.0):
    """Align on the SFD after a preamble run [pre0 .. pre1] (window starts, samples) with tone bin p_u.
    Returns dict or None."""
    N = 1 << sf
    L = OS * N
    yc = np.conj(y)                       # down-chirps of y = up-chirps of conj(y), bins negated
    best = None
    # SFD start lies 2 (sync) symbols after the preamble end; the run may miss a few symbols at either end
    for m in range(1, 12):
        s = pre1 + (m + 1) * L            # candidate first SFD window (preamble grid)
        Pd = spectra(yc, sf, [s, s + L])
        if Pd[1].sum() == 0:
            break
        rd = Pd.max(1) / (Pd.mean(1) + 1e-20)
        if rd.min() < sfd_min:
            continue
        p_d = (-frac_peak(Pd[0] + Pd[1])) % N             # bin in y's frame
        sc = rd.sum()
        if best is None or sc > best[0]:
            best = (sc, s, p_d, rd.tolist())
    if best is None:
        return None
    _, s_sfd, p_d, rd = best
    out = None
    # timing: an up-chirp window late by t chips reads bin +t, a down-chirp one -t: p_u - p_d = 2 t (mod N)
    Pu = spectra(y, sf, np.arange(pre0, pre1 + 1, L)).sum(0)
    p_u = frac_peak(Pu)
    t2 = (p_u - p_d) % N
    for t in (t2 / 2, t2 / 2 + N / 2):
        t = ((t + N / 2) % N) - N / 2            # chips, signed
        cfo = ((p_u - t + N / 2) % N) - N / 2    # bins
        sfd0 = s_sfd - int(round(OS * t))        # aligned SFD start (samples)
        pre_al = sfd0 - 2 * L
        # sync symbols, preamble count
        Pp = spectra(y, sf, pre_al - L * np.arange(1, 41))
        rp = Pp[:, int(round(cfo)) % N] / (Pp.mean(1) + 1e-20)
        n_pre = 0
        for v in rp:
            if v < 3.0:
                break
            n_pre += 1
        Ps = spectra(y, sf, [pre_al, pre_al + L])
        sync = [int(round(frac_peak(p) - frac_peak(Pp[:max(n_pre, 1)].sum(0))) % N) for p in Ps]
        p0 = sfd0 + int(round(2.25 * L))
        # zero-value bin on the aligned grid: the preamble tone read on aligned windows (CFO + residual timing)
        b0 = frac_peak(Pp[:max(n_pre, 1)].sum(0))
        Pq = spectra(y, sf, p0 + L * np.arange(max_pay))
        mu = Pq.mean(1) + 1e-20
        pk = Pq.argmax(1)
        rq = Pq[np.arange(len(Pq)), pk] / mu
        pf = np.array([frac_peak(p) if p.any() else 0.0 for p in Pq])
        vals = (np.round(pf - b0).astype(int) % N).tolist()
        # payload / sync values: the fractional CFO rounds to the nearest bin
        score = float(np.mean(rq[:8]))
        if out is None or score > out["score"]:
            out = dict(sfd_start=int(sfd0), pay_start=int(p0), start=int(pre_al - n_pre * L), n_pre=n_pre,
                       cfo_bins=float(cfo), sync=sync, vals=vals, r=[round(float(v), 1) for v in rq], score=score,
                       sfd_r=rd, pre_r=round(float(np.median(rp[:max(n_pre, 1)])), 1))
    return out


def pay_len(r, N, pre_r):
    """Payload symbols: up to the first 2 consecutive symbols whose peak ratio falls below a level between the noise
    (ln N + 2) and the preamble's."""
    c = np.log(N) + 2.0
    th = c + 0.35 * max(min(pre_r, N) - c, 0.5)
    r = np.asarray(r)
    for i in range(len(r) - 1):
        if r[i] < th and r[i + 1] < th:
            return i
    return len(r)


def analyse(x, fc, sfs=(5, 6, 7, 8), R=8.0, T=37.0):
    chans = channelise(x, fc)
    pk = []
    for k, y in chans.items():
        for pol, yy in ((1, y), (-1, np.conj(y))):
            for sf in sfs:
                N = 1 << sf
                cands, hop = find_preambles(yy, sf, R)
                weak, _ = find_preambles_sum(yy, sf, T)
                cands = cands + [c + ("weak",) for c in weak
                                 if all(abs(c[0] - d[0]) > OS * N * 4 for d in cands)]
                for c in cands:
                    s0, s1, p_u, rr = c[:4]
                    w = walk(yy, sf, s0, s1, p_u, sfd_min=(2.5 if len(c) > 4 else 4.0))
                    if w is None:
                        continue
                    n_pay = pay_len(w["r"], N, w["pre_r"])
                    f_car = CH0 + k * CHSP + pol * w["cfo_bins"] * BW / N
                    pk.append(dict(ch=k, sf=sf, iq_inv=(pol < 0), t0_us=round(w["start"] / FOUT * 1e6, 2),
                                   sfd_us=round(w["sfd_start"] / FOUT * 1e6, 3), n_pre=w["n_pre"], n_pay=n_pay,
                                   f_hz=round(f_car), ppm=round((f_car - (CH0 + k * CHSP)) / (CH0 + k * CHSP) * 1e6, 2),
                                   pre_r=w["pre_r"], sfd_r=[round(v, 1) for v in w["sfd_r"]], sync=w["sync"],
                                   vals=w["vals"], r=w["r"], stage=("weak" if len(c) > 4 else "strong")))
    return pk


def dedup(pk):
    """Same packet found at several SFs / hop phases, or leaking into the neighbour channel's slice: keep the one with
    the strongest preamble per (carrier +-1.3 MHz, time)."""
    # |offset| > 40 ppm (~100 kHz): a neighbour channel's packet aliased into this slice (bins fold modulo BW)
    pk = sorted([p for p in pk if p["n_pre"] >= 4 and abs(p["ppm"]) < 40], key=lambda p: -p["pre_r"])
    kept = []
    for p in pk:
        if any(abs(q["f_hz"] - p["f_hz"]) < 1.3e6 and abs(q["sfd_us"] - p["sfd_us"]) < 100 for q in kept):
            continue
        kept.append(p)
    return sorted(kept, key=lambda p: p["sfd_us"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--R", type=float, default=8.0)
    ap.add_argument("paths", nargs="+")
    a = ap.parse_args()
    with open(a.out, "a") as fo:
        for p in a.paths:
            x, path, fc = load(p)
            pk = dedup(analyse(x, fc, R=a.R))
            cap = os.path.basename(os.path.dirname(path))
            for q in pk:
                q["capture"] = cap
                fo.write(json.dumps(q) + "\n")
            fo.flush()
            print(cap, len(pk), file=sys.stderr, flush=True)
