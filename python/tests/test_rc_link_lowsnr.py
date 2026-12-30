"""rc_link LoRa at low SNR (bench/lowsnr 2026-12-23): weak packets the blind LoRa search walks only with the low-SNR
refinements (per-symbol peaks searched near the predicted bin, sync symbols judged only when read confidently, an
8-symbol payload-end mean at low SNR), and nothing on noise. Same captures as the C++ vector
(c++/tests/vectors/rc_link_lowsnr/gen_rc_link_lowsnr.py)."""
import numpy as np

from spectrum_intel.receivers.rc_link import detector as D
from spectrum_intel.receivers.rc_link import synth as S

FS, N = 7.68e6, 1 << 17


def _cap(fc, pk, seed):
    rng = np.random.default_rng(seed)
    x = S.noise_capture(N, rng)
    bs = []
    for sf, bw, snr, df, t0, inv in pk:
        iq, _ = S.lora_packet(sf, bw, 12, n_payload=20, cfo_hz=7e3, clock_ppm=8, rng=rng, iq_invert=inv, fs=FS)
        bs.append(dict(iq=iq, f_hz=fc + df, t0_us=t0, bw_hz=bw))
    y, _ = S.embed(x, FS, fc, bs, [p[2] for p in pk])
    return y.astype(np.complex64)


def _lora(em):
    return [e for e in em if e.features.get("modulation") == "lora" and e.features.get("sfd_found") is not False]


def test_weak_lora_packets_walked():
    # SF7 / 812.5 kHz at -11 dB (2.4 GHz), SF6 / 500 kHz at -9 dB and SF7 / 500 kHz at -11 dB (915 MHz): before
    # 2026-12-23 none of the three was walked (per-symbol argmax on noise bins, sync read on noise)
    y = _cap(2440e6, [(7, 812.5e3, -11.0, -1.9e6, 1500.0, False)], 300)
    em = _lora(D.detect(y, FS, 2440e6))
    assert [(e.features["sf"], e.features["preamble_syms"], e.features["payload_syms"]) for e in em] == [(7, 12, 20)]
    assert abs(em[0].center_mhz - 2438.107) < 0.01
    y = _cap(915e6, [(6, 500e3, -9.0, -1.2e6, 1200.0, False), (7, 500e3, -11.0, 1.5e6, 7000.0, True)], 301)
    em = _lora(D.detect(y, FS, 915e6))
    assert sorted((e.features["sf"], e.features["preamble_syms"]) for e in em) == [(6, 12), (7, 12)]
    # a weak sync symbol is not read as a sync word
    for e in em:
        assert (e.decoded or {}).get("sync_word") in (None, "0x12")


def test_noise_only_no_lora():
    for k, fc in enumerate((2440e6, 915e6, 2440e6, 915e6)):
        x = S.noise_capture(N, np.random.default_rng(900 + k))
        assert not [e for e in D.detect(x, FS, fc) if e.features.get("modulation") == "lora"]


def _af_window(lev, seed):
    import scipy.fft as sfft
    from spectrum_intel.receivers.rc_link import afhds2a as A
    rng = np.random.default_rng(seed)
    x = S.noise_capture(1 << 17, rng)
    pay = bytes([0x58, 1, 2, 3, 4, 5, 6, 7, 8]) + bytes(rng.integers(0, 256, 29).tolist())
    iq = S.afhds2a_burst(pay, cfo_hz=8e3, rng=rng)[0]
    y, _ = S.embed(x, S.FS, 2440e6, [dict(t0_us=300, f_hz=2441e6, iq=iq, bw_hz=1.2e6)], lev)
    ya, oa, _ = D._slice(sfft.fft(y), S.FS, 1e6 + 8e3, A.SOFT_HALF_BW, 8 * A.RATE)
    return ya[int(150e-6 * oa):int(1.9e-3 * oa)], oa, pay


def test_afhds2a_soft():
    """AFHDS 2A at low SNR: CRC-verified soft decode at 3 dB in-band (1.2 MHz), ID code by soft correlation at 0 dB;
    nothing on noise windows (ID-only threshold above every noise window measured)."""
    from spectrum_intel.receivers.rc_link import afhds2a as A
    y, oa, pay = _af_window(3.0, 400)
    d = A.try_identify_soft(y, oa)
    assert d["crc_ok"] and d["packet_hex"] == pay.hex() and d["demod"] == "soft" and d["role"] == "control"
    y, oa, _ = _af_window(0.0, 402)
    d = A.try_identify_soft(y, oa)
    assert d and d["protocol"].startswith("FlySky AFHDS 2A") and d["id_ncorr"] >= A.SOFT_ID_ONLY_NCORR
    for k in range(40):
        rng = np.random.default_rng(500 + k)
        n = (rng.standard_normal(7000) + 1j * rng.standard_normal(7000)).astype(np.complex64)
        Y = np.fft.fft(n)
        Y[np.abs(np.fft.fftfreq(len(n), 1 / 4e6)) > A.SOFT_HALF_BW] = 0
        assert A.try_identify_soft(np.fft.ifft(Y), 4e6) is None


def _lem(f_mhz, t0, t1, ratio, sf, bw, snr):
    from spectrum_intel.core.emission import Emission
    return Emission(family="lora", label="lora", start_us=t0, end_us=t1, f_lo_mhz=f_mhz - bw / 2e6,
                    f_hi_mhz=f_mhz + bw / 2e6, center_mhz=f_mhz, snr_db=snr,
                    features=dict(modulation="lora", sf=sf, bw_hz=bw, preamble_ratio=ratio))


def test_leak_and_nonlinear_copies_dropped():
    # LIVE_ELRS_DUAL150_915MHz: a z-12 copy 1.23 BW from an SF6 packet 300x stronger (slice leakage)
    ems = [_lem(917.3062, 9056, 14208, 960, 6, 500e3, 11.8), _lem(917.9232, 9957, 12421, 6.6, 6, 500e3, -10.6)]
    assert [e.center_mhz for e in D._dedup(ems)] == [917.3062]
    # LIVE_ELRS_2G4_2440MHz: 'SF8 1625k' copies (squared chirp) of an SF7 812.5k packet at the same instant, 28 dB weaker
    ems = [_lem(2429.4245, 13074, 20000, 2000, 7, 812.5e3, 14.3), _lem(2418.8491, 13074, 19000, 12, 8, 1625e3, -14.5)]
    assert [e.center_mhz for e in D._dedup(ems)] == [2429.4245]
    # kept: a 16x weaker neighbour 1.23 BW away, a same-duration packet only 10 dB weaker, one starting later
    ems = [_lem(917.3062, 9056, 14208, 960, 6, 500e3, 11.8), _lem(917.9232, 9957, 12421, 60, 6, 500e3, 0.0),
           _lem(2429.4245, 13074, 20000, 2000, 7, 812.5e3, 14.3), _lem(2418.85, 13074, 19000, 12, 8, 1625e3, 4.3),
           _lem(2451.69, 14000, 19000, 12, 8, 1625e3, -14.5)]
    assert len(D._dedup(ems)) == 5


def test_sf_alias_rejected():
    # SF6 812.5k at -6 dB walked as SF8 1625k (same chirp slope) has a twin tone N/2 away: only the SF6 packet is kept;
    # a real SF8 1625k packet has none
    y = _cap(2440e6, [(6, 812.5e3, -6.0, 1.3e6, 1500.0, False)], 11)
    assert [(e.features["sf"], e.features["bw_hz"]) for e in _lora(D.detect(y, FS, 2440e6))] == [(6, 812.5e3)]
    y = _cap(2440e6, [(8, 1625e3, -12.0, 1.3e6, 1500.0, False)], 11)
    assert [(e.features["sf"], e.features["bw_hz"]) for e in _lora(D.detect(y, FS, 2440e6))] == [(8, 1625e3)]
