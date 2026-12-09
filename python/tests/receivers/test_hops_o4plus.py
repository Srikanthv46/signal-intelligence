"""Blind hop search (digital_vtx blind_hops) with a wide link of the SAME numerology beside the hops: the DJI O4+
case (bench 2026-11-27, LIVE_DJI_O4PLUS_MINI5PRO_5770MHz: 15 kHz video + 15 kHz 4.39 MHz x 0.8 ms uplink hops on the
video's 5 ms frame). Three faults hid the hops: the scan threshold statistics included the video (a third of the
grid), refine_hop's band window widened only once (a 4.4 MHz hop needs three passes at the 1.1 MHz 15 kHz slice),
and of two refinements of one burst the first, not the stronger, was kept.

Synthetic capture (also c++/tests/vectors/digital_vtx/gen_hops.py): 16 ms at 30.72 MSps, LTE-like 15 kHz CP-OFDM
(2048-point, CP 144): a strong 600-subcarrier (9 MHz) link at -8 MHz in 3.5 ms bursts every 5 ms (a third of the
scan grid), and three 293-subcarrier (4.4 MHz) hops, 11 symbols (0.79 ms) every 5 ms in the link's gaps, at
+3.5 / +8 / +12.5 MHz (one channel would form a bursty link of its own in blind_links)."""
import numpy as np

from spectrum_intel.core import common as C
from spectrum_intel.receivers.digital_vtx import blind as BL, catalog as CAT, detector as D

FS, FC = 30.72e6, 5.77e9
N, CP = 2048, 144
L = int(0.016 * FS)
VIDEO_OFF, VIDEO_SC, VIDEO_SYMS, VIDEO_AMP = -8.0e6, 600, 49, 1.0
HOP_SC, HOP_SYMS, HOP_AMP = 293, 11, 0.09                 # the old scan finds none of these (<= 0.12)
HOP_T0 = [3.7e-3 + k * 5e-3 for k in range(3)]
HOP_OFF = [3.5e6, 8.0e6, 12.5e6]


def _ofdm(rng, nsym, nsc, amp):
    k = np.r_[1:nsc // 2 + 1, N - (nsc - nsc // 2):N]              # empty DC, nsc used subcarriers
    out = []
    for _ in range(nsym):
        S = np.zeros(N, complex)
        S[k] = (rng.choice([-1, 1], k.size) + 1j * rng.choice([-1, 1], k.size)) / np.sqrt(2)
        s = np.fft.ifft(S) * np.sqrt(N * N / nsc) * amp
        out.append(np.r_[s[-CP:], s])
    return np.concatenate(out)


def synth(seed=5):
    rng = np.random.default_rng(seed)
    n = np.arange(L)
    x = (rng.standard_normal(L) + 1j * rng.standard_normal(L)) * 0.05
    for k in range(4):                                              # video bursts at 0, 5, 10, 15 ms
        b = _ofdm(rng, VIDEO_SYMS, VIDEO_SC, VIDEO_AMP)
        a = int(k * 5e-3 * FS)
        m = n[a:a + len(b)]
        x[a:a + len(m)] += b[:len(m)] * np.exp(2j * np.pi * VIDEO_OFF * m / FS)
    for t, f in zip(HOP_T0, HOP_OFF):                               # uplink hops in the video gaps
        b = _ofdm(rng, HOP_SYMS, HOP_SC, HOP_AMP)
        a = int(t * FS)
        m = n[a:a + len(b)]
        x[a:a + len(m)] += b[:len(m)] * np.exp(2j * np.pi * f * m / FS)
    return x.astype(np.complex64)


def run_hops(x):
    X = np.fft.fft(x.astype(np.complex128))
    sl = lambda f, h, r: D._slice(X, FS, f, h, r)
    usable = FS / 2
    noise = float(C.noise_floor_psd(x)["floor_power_per_sample"])
    links = BL.blind_links(sl, FS, FC, usable, noise)
    return links, BL.blind_hops(sl, FS, FC, usable, links)


def test_hops_beside_same_numerology_link():
    links, hl = run_hops(synth())
    assert any(abs(lk["tu"] - 66.667e-6) < 1e-6 and lk["lo"] < VIDEO_OFF < lk["hi"] for lk in links)  # the video
    fam = [h for h in hl if abs(h["tu"] - 66.667e-6) < 1e-6]
    assert len(fam) == 1
    hops = sorted(fam[0]["hops"], key=lambda h: h["t0"])
    got = [h["t0"] for h in hops]
    assert all(any(abs(g - t) < 60e-6 for g in got) for t in HOP_T0) and len(got) == len(HOP_T0), got
    for h in hops:
        assert min(abs((h["lo"] + h["hi"]) / 2 - f) for f in HOP_OFF) < 0.2e6
        assert abs((h["hi"] - h["lo"]) - HOP_SC * 15e3) < 0.5e6, (h["lo"], h["hi"])        # the whole 4.4 MHz
        assert abs((h["t1"] - h["t0"]) - HOP_SYMS * (N + CP) / FS) < 60e-6
    assert fam[0]["frame_s"] and abs(fam[0]["frame_s"] - 5e-3) < 0.05e-3


def test_scan_stats_exclude():
    """The exclusion changes only the statistics: same grid, lower threshold, a superset of the hits."""
    from spectrum_intel.core import ofdm15k as O15
    x = synth()
    X = np.fft.fft(x.astype(np.complex128))
    ch = BL._Ch(lambda f, h, r: D._slice(X, FS, f, h, r))
    W = BL.hop_width(66.667e-6)
    ofs, n = BL.rate_for(66.667e-6, W, 4.688e-6)
    prof = [("hop", ofs, n, max(1, int(round(n * 0.0703))), W, W / 2)]
    h0, s0 = O15.ofdm15k_scan(ch, FC, prof, win_s=BL.HOP_WIN_S, k_sigma=BL.HOP_K, usable_half=FS / 2)
    h1, s1 = O15.ofdm15k_scan(ch, FC, prof, win_s=BL.HOP_WIN_S, k_sigma=BL.HOP_K, usable_half=FS / 2,
                              stats_exclude=[(VIDEO_OFF - 4.5e6, VIDEO_OFF + 4.5e6)])
    assert s1["hop"]["median"] + BL.HOP_K * s1["hop"]["sigma"] < s0["hop"]["median"] + BL.HOP_K * s0["hop"]["sigma"]
    assert any(min(abs(h["f_off"] - f) for f in HOP_OFF) < 2.5e6 for h in h1)
    # too little left outside the excluded bands: the whole grid is used (same as no exclusion)
    h2, s2 = O15.ofdm15k_scan(ch, FC, prof, win_s=BL.HOP_WIN_S, k_sigma=BL.HOP_K, usable_half=FS / 2,
                              stats_exclude=[(-FS, FS)])
    assert s2 == s0 and len(h2) == len(h0)


def test_mini5pro_hop_model():
    m = CAT.hop_model(4.39, 826.0, 5.02)
    assert m["candidates"] == ["DJI Mini 5 Pro (O4+)"] and m["model"] == "DJI Mini 5 Pro (O4+)-like"
    assert CAT.hop_model(4.39, 826.0, None) is None                # the interval is part of the signature
    assert "DJI Mini 5 Pro (O4+)" not in (CAT.hop_model(4.4, 410.0, 2.5) or {}).get("candidates", [])   # O4 hops
