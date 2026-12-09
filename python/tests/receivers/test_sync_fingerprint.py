"""digital_vtx sync fingerprint (sync.py + catalog.sync_match) on synthetic links built like the measured ones
(bench 2026-10-31, 2026-11-01): DJI O4 (30 kHz, ZC-601 root 155 at each 2.5 ms frame start; at 0 dB; through a
frame-timing jump with a wrong frame estimate), O2 (15 kHz, ZC-601 at every
0.5 ms slot), O4+ (15 kHz, ZC-1201 root 232 ahead of the burst off the symbol grid, dual-comb ZC-601 references
odd 136 / even 116 twice per 13 symbols), an O4 link cut by the capture edge, and plain OFDM (no sequence).

Run: cd python/tests/receivers && ../../../.venv/bin/python test_sync_fingerprint.py   (or pytest)"""
import numpy as np

from spectrum_intel.receivers.digital_vtx import catalog as CAT, sync as SY


def zc(root, L):
    n = np.arange(L)
    return np.exp(-1j * np.pi * root * n * (n + 1) / L)


def dji_map(root, L):
    """DJI mapping: L values, the middle one dropped, the rest on k = -(L//2)..-1, 1..L//2 (empty DC)."""
    z = zc(root, L)
    h = L // 2
    return dict(zip(list(range(-h, 0)) + list(range(1, h + 1)), np.r_[z[:h], z[h + 1:]]))


def qpsk(rng, ks):
    v = (rng.choice([-1, 1], len(ks)) + 1j * rng.choice([-1, 1], len(ks))) / np.sqrt(2)
    return dict(zip(ks, v))


def ofdm_symbol(tones, N, cp):
    S = np.zeros(N, complex)
    for k, v in tones.items():
        S[k % N] = v
    s = np.fft.ifft(S) * N / np.sqrt(max(1, len(tones)))     # unit power per sample
    return np.r_[s[-cp:], s]


def noise(rng, n, snr_db):
    return (rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2) * 10 ** (-snr_db / 20)


def o4(seed=1, snr_db=10.0, cut_below=None, frames=2, late=(), frame_est=None):
    """30 kHz at 19.2 MSps (N 640, CP 45): 2.5 ms frames, 48-symbol bursts, symbol 0 = ZC-601 root 155.
    late: frames whose burst starts 1.8 ms later (a frame-timing jump); frame_est: the link's frame estimate."""
    rng = np.random.default_rng(seed)
    fs, N, cp, frame = 19.2e6, 640, 45, 48000
    data_k = [k for k in range(-300, 301) if k]
    x = np.zeros(frames * frame + 36000, complex)
    runs = []
    for f in range(frames):
        a = 1000 + f * frame + (34560 if f in late else 0)
        pos = a
        for i in range(48):
            tones = dji_map(155, 601) if i == 0 else qpsk(rng, data_k)
            if cut_below is not None:
                tones = {k: v for k, v in tones.items() if k >= cut_below}
            s = ofdm_symbol(tones, N, cp)
            x[pos:pos + len(s)] += s
            pos += len(s)
        runs.append((a / fs, pos / fs, 48))
    x += noise(rng, len(x), snr_db)
    bw = (301 - (cut_below if cut_below is not None else -300)) * 30e3
    return x, fs, N / fs, (N + cp) / fs, bw, runs, frame_est or frame / fs


def o2(seed=2, snr_db=12.0):
    """15 kHz at 9.6 MSps (N 640, CP 45): two 28-symbol bursts, a ZC-601 root 365 at every slot (7 symbols)."""
    rng = np.random.default_rng(seed)
    fs, N, cp = 9.6e6, 640, 45
    data_k = [k for k in range(-300, 301) if k]
    x = np.zeros(40000, complex)
    runs = []
    for a in (500, 20500):
        pos = a
        for i in range(28):
            s = ofdm_symbol(dji_map(365, 601) if i % 7 == 0 else qpsk(rng, data_k), N, cp)
            x[pos:pos + len(s)] += s
            pos += len(s)
        runs.append((a / fs, pos / fs, 28))
    x += noise(rng, len(x), snr_db)
    return x, fs, N / fs, (N + cp) / fs, 600 * 15e3, runs, None


def o4plus(seed=3, snr_db=12.0):
    """15 kHz at 19.2 MSps (N 1280, CP 90): a ZC-1201 root 232 symbol 170 samples (P + 170) ahead of a 26-symbol
    burst; dual-comb references (odd ZC-601 root 136, even root 116 at -7.7 dB) at rel 3 / 10 / 16 / 23."""
    rng = np.random.default_rng(seed)
    fs, N, cp = 19.2e6, 1280, 90
    data_k = [k for k in range(-620, 621) if k]
    odd = [k for k in range(-599, 600, 2)]
    even = [k for k in range(-600, 601, 2) if k]
    ref = dict(zip(odd, zc(136, 601)[:600]))
    ze = zc(116, 601)
    ref.update(dict(zip(even, 10 ** (-7.7 / 20) * np.r_[ze[:300], ze[301:]])))   # the DC slot's value dropped
    x = np.zeros(80000, complex)
    runs = []
    for a in (2000, 42000):
        s = ofdm_symbol(dji_map(232, 1201), N, cp)
        x[a:a + len(s)] += s
        pos = a + len(s) + 170
        g0 = pos
        for rel in range(1, 27):
            s = ofdm_symbol(ref if rel in (3, 10, 16, 23) else qpsk(rng, data_k), N, cp)
            x[pos:pos + len(s)] += s
            pos += len(s)
        runs.append((g0 / fs, pos / fs, 26))
    x += noise(rng, len(x), snr_db)
    return x, fs, N / fs, (N + cp) / fs, 1241 * 15e3, runs, None


def plain(seed=4, snr_db=12.0):
    """Plain 30 kHz OFDM (QPSK on every symbol, no sync sequence)."""
    x, fs, tu, ts, bw, runs, frame = o4(seed, snr_db)
    rng = np.random.default_rng(seed + 10)
    y = np.zeros_like(x)
    N, cp = 640, 45
    data_k = [k for k in range(-300, 301) if k]
    for t0, _, n in runs:
        pos = int(round(t0 * fs))
        for _ in range(n):
            s = ofdm_symbol(qpsk(rng, data_k), N, cp)
            y[pos:pos + len(s)] += s
            pos += len(s)
    return y + noise(rng, len(y), snr_db), fs, tu, ts, bw, runs, frame


CASES = dict(o4=o4, o2=o2, o4plus=o4plus, o4_cut=lambda: o4(5, 10.0, cut_below=-240), plain=plain,
             o4_low=lambda: o4(6, 0.0),
             o4_jump=lambda: o4(7, 6.0, frames=5, late=(0,), frame_est=2.406e-3))


def run(name):
    x, fs, tu, ts, bw, runs, frame = CASES[name]()
    fp = SY.fingerprint(x, fs, tu, ts, bw, runs, frame)
    return fp, CAT.sync_match(fp["sequences"], 1e-3 / tu)


def test_o4_frame_start_root():
    fp, sid = run("o4")
    q = fp["sequences"][0]
    assert (q["mapping"], q["length"], q["root"], q["burst_position"]) == ("contiguous", 601, 155, 0)
    assert q["frame_phase_spread_us"] < 5
    assert sid["system"] == "DJI O4" and sid["model"]["model"] == "Mini 4 Pro-like"


def test_o4_band_cut_standard_length():
    fp, sid = run("o4_cut")
    q = fp["sequences"][0]
    assert (q["length"], q["root"], q["length_basis"]) == (601, 155, "standard length (band cut)")
    assert sid["system"] == "DJI O4"


def test_o4_low_snr_first_difference():
    """0 dB: the second-difference test misses the frame-start ZC, the first difference (2b) finds it."""
    fp, sid = run("o4_low")
    q = fp["sequences"][0]
    assert (q["length"], q["root"], q["burst_position"]) == (601, 155, 0)
    assert sid["system"] == "DJI O4"


def test_o4_frame_refined_through_timing_jump():
    """bursts jittered into a wrong 2.406 ms frame estimate, one burst 1.8 ms late: the sync times give 2.5 ms."""
    fp, sid = run("o4_jump")
    q = fp["sequences"][0]
    assert abs(q["frame_us"] - 2500) < 3 and q["frame_phase_spread_us"] < 5
    assert sid["system"] == "DJI O4" and sid["model"]["model"] == "Mini 4 Pro-like"


def test_o2_every_slot_model_unresolved():
    fp, sid = run("o2")
    q = fp["sequences"][0]
    assert (q["mapping"], q["length"], q["root"]) == ("contiguous", 601, 365)
    assert 7 in q["spacing_symbols"] and q["n_symbols"] == 8
    assert sid["system"] == "DJI OcuSync 2 (O2)" and sid["model"]["model"] is None


def test_o4plus_lead_and_dual_comb():
    fp, sid = run("o4plus")
    by = {(q["mapping"], q["branch"]): q for q in fp["sequences"]}
    lead = by[("contiguous", "contiguous")]
    assert (lead["length"], lead["root"], lead["burst_position"]) == (1201, 232, -1)
    assert by[("comb2_dual", "comb2_odd")]["root"] == 136 and by[("comb2_dual", "comb2_even")]["root"] == 116
    assert {6, 7} <= set(by[("comb2_dual", "comb2_odd")]["spacing_symbols"])
    assert sid["system"] == "DJI O4+" and sid["model"]["model"] == "Mini 5 Pro-like"


def seq(length, root, pos, spacing, n=6):
    return dict(kind="zadoff_chu", mapping="contiguous", branch="contiguous", length=length, root=root,
                length_basis="span", u_over_l=round(root / length, 4), root_corr=0.71, coherence=0.55, n_symbols=n,
                tones=length + 1, spacing_symbols=spacing, burst_position=pos)


CATALOG_CASES = dict(
    # DJI Mini 2 testdata (O2, 20 MHz, link 2.4 dB): 6 of 49 slot ZCs found -> spacings 6 / 8 slots, not 7
    o2_weak_slots=([seq(1201, 820, 0, [42, 56])], 15.0),
    # O4+ lead: the off-grid symbol ahead of the burst
    o4plus_lead=([seq(1201, 232, -1, [], n=2)], 15.0),
    # a 15 kHz ZC-1201 on the burst grid with no slot cadence is neither
    zc1201_no_cadence=([seq(1201, 500, 3, [11])], 15.0),
)


def test_catalog_cadence_o2_weak_vs_o4plus_lead():
    sid = {k: CAT.sync_match(*v) for k, v in CATALOG_CASES.items()}
    assert sid["o2_weak_slots"]["system"] == "DJI OcuSync 2 (O2)"
    assert sid["o4plus_lead"]["system"] == "DJI O4+" and sid["o4plus_lead"]["model"]["model"] == "Mini 5 Pro-like"
    assert sid["zc1201_no_cadence"]["system"] == "DJI OcuSync family (generation unresolved)"


def test_plain_ofdm_has_no_sequence():
    fp, sid = run("plain")
    assert fp["sequences"] == [] and sid is None


if __name__ == "__main__":
    import time
    for name in CASES:
        t = time.perf_counter()
        fp, sid = run(name)
        print(f"{name:8s} {(time.perf_counter() - t) * 1e3:6.1f} ms  {sid and sid['system']}  "
              f"{[(q['mapping'], q['branch'], q['length'], q['root'], q['burst_position'], q['spacing_symbols']) for q in fp['sequences']]}")
    for f in [v for k, v in dict(globals()).items() if k.startswith("test_")]:
        f()
    print("OVERALL PASS")
