"""SX1280 / LR1121 long interleaving (CR_LI): lora_phy.decode_li, measured from ExpressLRS 2.4 GHz captures (bench
2026-12-08, bench/elrs_li/; every decoded packet re-encodes to the captured symbols), and the 2.4 GHz side of the
ExpressLRS dual-band 150 Hz link verified and given roles like the 900 MHz side."""
import numpy as np
import pytest

from spectrum_intel.receivers.rc_link import detector as D, elrs as E, lora_phy as P, synth as S

# signal-vault capture 2440MHz_TELEMTRY_AND_CONTROL .../193158_879 (Pluto, 61.44 MSps): raw payload symbols -> bytes
BENCH = [([53, 5, 25, 73, 121, 33, 105, 105, 46, 41, 13, 112, 80, 117, 11, 96], "6800a238368085b7"),
         ([69, 105, 5, 81, 45, 61, 85, 9, 74, 21, 34, 114, 33, 91, 75, 113], "1000c9c3e42c00a3"),
         ([73, 105, 125, 77, 45, 61, 69, 9, 74, 17, 34, 126, 96, 75, 75, 49], "ac00c9c3e42d008a")]
UID = bytes([0x9A, 0x01, 0x5C, 0x7E, 0x27 ^ 4, 0xC4])


def test_bench_packets_decode_and_share_the_link_seed():
    for vals, want in BENCH:
        d = P.decode_li(vals, 7, 6, 8)
        assert d["payload"].hex() == want and d["fec_detected_errors"] == 0 and d["cr"] == "4/6 LI"
        assert S.lora_li_symbols(d["payload"], 7, 6) == vals               # the model re-creates the air symbols
    assert {E.crc_init(bytes.fromhex(h))[0] >> 8 for _, h in BENCH} == {0x27}


@pytest.mark.parametrize("sf,cw,n,syms", [(7, 6, 8, 16), (5, 6, 8, 22), (5, 8, 13, 44), (8, 8, 8, 18), (6, 8, 8, 24),
                                          (7, 8, 8, 21), (7, 8, 13, 32)])
def test_symbol_counts_and_round_trip(sf, cw, n, syms):
    assert P.n_symbols_li(sf, n, cw) == syms
    rng = np.random.default_rng(sf * 10 + cw)
    for _ in range(10):
        p = bytes(rng.integers(0, 256, n).tolist())
        s = S.lora_li_symbols(p, sf, cw)
        assert len(s) == syms and P.decode_li(s, sf, cw, n)["payload"] == p
    assert P.decode_li(s[:-1], sf, cw, n) is None


def test_single_symbol_error_is_detected_or_corrected():
    vals = list(BENCH[0][0])
    vals[11] = (vals[11] + 1) % 128
    d = P.decode_li(vals, 7, 6, 8)
    assert d["fec_detected_errors"] > 0 or d["fec_corrected"] > 0


def test_dual_band_2g4_link_roles_in_a_capture():
    # three packets of the dual-band 150 Hz 2.4 GHz side: handset RC data, receiver link stats, handset RC data
    band, sf, bw, cw, pre, pl, hop, ival = D.ELRS_LORA["dual_150hz_2g4"]
    rng = np.random.default_rng(3)
    fs, fc = 7.68e6, 2440e6
    x = S.noise_capture(1 << 18, rng)
    n0 = 40                                                          # TLM 1:2: the receiver sends when N % 2 == 0
    pk = [(E.build_packet(bytes([0x00, 0xA2, 0x38, 0x36, 0x80, 0x85]), 0, UID, n0 + 1), 4.8, 2441.4e6),
          (E.build_packet(bytes([0x00, 0xC9, 0xC3, 0xE4, 0x2C, 0x00]), 0, UID, n0 + 2), 4.4, 2438.4e6),
          (E.build_packet(bytes([0x00, 0xA2, 0x38, 0x36, 0x80, 0x85]), 0, UID, n0 + 3), 4.8, 2442.4e6)]
    bursts = []
    for k, (p, ppm, f) in enumerate(pk):
        iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=S.lora_li_symbols(p, sf, cw), sync_word=0x12,
                              iq_invert=True, cfo_hz=ppm * 1e-6 * f, fs=fs, rng=rng)
        bursts.append(dict(t0_us=1000 + k * ival, f_hz=f, iq=iq, bw_hz=bw))
    y, _ = S.embed(x, fs, fc, bursts, 15)
    em = [e for e in D.detect(y, fs, fc) if (e.decoded or {}).get("crc_basis") == "link"]
    assert len(em) == 3, [(e.label, e.decoded) for e in D.detect(y, fs, fc)]
    assert [e.decoded["role"] for e in em] == ["control", "telemetry", "control"]
    assert all(e.decoded["air_mode"] == "dual_150hz_2g4" and e.label.startswith("elrs_lora") for e in em)
    assert em[1].decoded["fields"]["kind"] == "link statistics" and em[0].decoded["fields"]["kind"] == "RC data"


# ---- single packets (research file 24): slot parity from the CRC seed + UID5 bit 0 from the IQ polarity, then content
LS = bytes([0x00, 0xCA, 0xD2, 0xE4, 0x23, 0x00])          # link statistics (bench 191958_257): -74 / -82 dBm, LQ 100
RC = bytes([0x00, 0xA2, 0x38, 0x36, 0x80, 0x85])          # RC data (bench 193158_879)
DT = bytes([0x01, 0x50, 0x7F, 0x83, 0x0D, 0x00])          # data chunk (bench)


def test_uid5_bit0_sign_measured_for_2g4_lora_only():
    # LR1121 2.4 GHz side (bench 2026-12-08) and SX1280 (bench 2026-12-21): inverted <=> UID5 bit 0 = 0
    assert E.uid5_bit0("dual_150hz_2g4", True) == 0 and E.uid5_bit0("dual_150hz_2g4", False) == 1
    assert E.uid5_bit0("2g4_100hz_8ch", True) == 0 and E.uid5_bit0("2g4_500hz", False) == 1
    assert E.uid5_bit0("900_100hz", True) is None and E.uid5_bit0("dual_150hz_2g4", None) is None


@pytest.mark.parametrize("body,nonce,role", [(RC, 41, "control"), (LS, 41, "control"), (DT, 41, "control"),
                                             (LS, 42, "telemetry"), (DT, 42, "telemetry"), (RC, 42, "control")])
def test_single_role(body, nonce, role):
    p = E.build_packet(body, body is DT, UID, nonce)
    init, _ = E.crc_init(p)
    assert E.single_role(p, init, UID[5] & 1)[0] == role
    if nonce % 2 == 0:                                               # wrong polarity bit: the slot reads odd
        assert E.single_role(p, init, 1 - (UID[5] & 1))[0] == "control"


def test_link_stats_shape():
    assert E.link_stats_shaped(bytes([0]) + LS + bytes([0])) and not E.link_stats_shaped(bytes([0]) + RC + bytes([0]))


def test_osc_groups_never_reads_one_oscillator_from_a_small_spread():
    assert D._osc_groups([4.73, 4.50, 4.52]) == [None] * 3             # receiver follows the handset: 0.23 ppm
    assert D._osc_groups([4.85, 4.50, 4.42]) == [1, 0, 0]
    assert D._osc_groups([4.95, 4.65, 4.30]) == [None] * 3             # gap not > twice the spread inside


def test_slot_roles_with_uid5_bit0():
    lo = [0x4F, 0x30, 0x32]                                           # bench LIVE_ELRS_DUAL150_2G4 seeds, offsets 0 1 3
    roles, _ = E.slot_roles(lo, [0, 1, 3], [None] * 3, 0)
    assert roles[0] == "control"


def test_single_packets_in_a_capture_get_roles():
    band, sf, bw, cw, pre, pl, hop, ival = D.ELRS_LORA["dual_150hz_2g4"]
    rng = np.random.default_rng(5)
    fs, fc = 7.68e6, 2440e6
    x = S.noise_capture(1 << 18, rng)
    pk = [(E.build_packet(LS, 0, UID, 42), 4.4, 2438.4e6), (E.build_packet(RC, 0, UID, 45), 4.8, 2442.4e6)]
    bursts = []
    for k, (p, ppm, f) in enumerate(pk):
        iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=S.lora_li_symbols(p, sf, cw), sync_word=0x12,
                              iq_invert=True, cfo_hz=ppm * 1e-6 * f, fs=fs, rng=rng)
        bursts.append(dict(t0_us=1000 + 3 * k * ival, f_hz=f, iq=iq, bw_hz=bw))
    y, _ = S.embed(x, fs, fc, bursts, 15)
    em = [e for e in D.detect(y, fs, fc) if (e.decoded or {}).get("crc_basis") == "single"]
    assert [(e.decoded["role"], e.decoded["role_certainty"], e.decoded["fields"]["kind"]) for e in em] == [
        ("telemetry", "high", "link statistics"), ("control", "high", "RC data")]
    assert all(e.decoded["crc_ok"] is None for e in em)
