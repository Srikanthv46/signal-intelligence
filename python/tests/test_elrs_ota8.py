"""ExpressLRS 2.4 GHz full-resolution packets (OTA8, 13 bytes, SX1280 100 Hz 8ch: SF7 / 812.5 kHz, CR_LI 4/8, 32
symbols) and packets cut short by the end of the capture (bench 2026-12-21, bench/elrs_sx1280, 2420 MHz captures):
- a single OTA8 packet is decoded and given its role from its slot parity (CRC seed ^ UID5 bit 0, the IQ polarity
  sign now measured on the SX1280) and its type; a type-0 packet in an even slot stays "unknown";
- a long-interleaved packet whose last symbols are missing is read from its first symbols (all data bits come first)
  and checked by the parity bits that arrived (lora_phy.decode_li_partial)."""
import numpy as np
import pytest

from spectrum_intel.receivers.rc_link import detector as D, elrs as E, lora_phy as P, synth as S

# user capture 20261221_180215_753 (Pluto 2420 MHz, 61.44 MSps): one packet at 26.08 ms, 2440.418 MHz, SNR 5.5 dB, the
# capture ends after 22 of its 32 payload symbols
CUT = [17, 101, 121, 77, 121, 85, 49, 37, 104, 66, 55, 39, 25, 93, 54, 39, 8, 88, 109, 66, 62, 94]
# capture TELEMETRY_20261221_180222_270: two whole packets on 2403.418 MHz, 10 ms apart (RC data, both halves)
RC_HI = [85, 45, 53, 1, 9, 73, 73, 69, 0, 49, 70, 67, 66, 15, 85, 63, 31, 86, 70, 12, 88, 65, 83, 79, 44, 33, 121, 36,
         10, 55, 117, 29]
RC_LO = [117, 21, 21, 113, 5, 53, 81, 57, 19, 80, 103, 30, 46, 54, 90, 30, 105, 3, 63, 59, 116, 94, 78, 20, 38, 16,
         104, 38, 121, 59, 52, 109]
UID = bytes([0x11, 0x22, 0x33, 0x44, 0x27 ^ 4, 0x9C])        # UID5 bit 0 = 0, like the bench binding (seed 0x27xx)


def test_bench_ota8_packets_decode():
    a, b = P.decode_li(RC_HI, 7, 8, 13), P.decode_li(RC_LO, 7, 8, 13)
    assert a["payload"].hex() == "e0895b011f7cf0c1071f7c122e" and a["fec_detected_errors"] == 0
    assert b["payload"].hex() == "a0f0c1c71e7c89276e45e21662" and b["fec_detected_errors"] == 0
    assert E.crc_init(a["payload"]) == (0x27BD, 16) and E.crc_init(b["payload"]) == (0x27BE, 16)
    f = E.ota8_fields(a["payload"], True)
    assert f["kind"] == "RC data" and f["armed"] and f["is_high_aux"] and f["uplink_power_level"] == 5
    assert f["channels_us_low"] == [2011, 988, 1500, 1500] and f["channels_us_high"] == [1500] * 4
    g = E.ota8_fields(b["payload"], True)
    assert not g["is_high_aux"] and g["channels_10bit_low"] == [496, 496, 492, 496]


def test_bench_cut_packet_reads_from_its_first_symbols():
    assert P.decode_li(CUT, 7, 8, 13) is None                       # 22 of 32 symbols
    d = P.decode_li_partial(CUT, 7, 8, 13)
    assert d["payload"].hex() == "09510000000000000000005ea9" and d["fec_detected_errors"] == 0
    assert d["parity_checked"] == 34 and (d["symbols_present"], d["symbols_needed"]) == (22, 32) and d["truncated"]
    assert d["data_bits_unchecked"] == 18                           # bit 3 of codewords 8-25: parity row 5 cut off
    assert d["codewords_partly_checked"] == 26                      # parity row 6 missing everywhere
    assert E.crc_init(d["payload"])[0] >> 8 == 0x27                 # the bench binding's seed byte
    assert E.ota8_fields(d["payload"], False) == dict(kind="data", package_index=1, stubborn_ack=0,
                                                      payload_hex="51000000000000000000")
    assert P.decode_li_partial(CUT[:P.li_partial_need(7, 13) - 1], 7, 8, 13) is None


@pytest.mark.parametrize("sf,cw,n", [(7, 8, 13), (7, 8, 8), (7, 6, 8), (5, 8, 13), (8, 8, 8)])
def test_partial_round_trip_and_parity_count(sf, cw, n):
    rng = np.random.default_rng(sf * 100 + cw * 10 + n)
    full = P.n_symbols_li(sf, n, cw)
    for _ in range(5):
        p = bytes(rng.integers(0, 256, n).tolist())
        s = S.lora_li_symbols(p, sf, cw)
        last = 0
        for k in range(P.li_partial_need(sf, n), full + 1):
            d = P.decode_li_partial(s[:k], sf, cw, n)
            assert d["payload"] == p and d["fec_detected_errors"] == 0
            assert d["parity_checked"] >= last
            last = d["parity_checked"]


def test_partial_on_noise_needs_enough_parity():
    rng = np.random.default_rng(7)
    passed = 0
    for _ in range(3000):
        d = P.decode_li_partial(rng.integers(0, 128, 22).tolist(), 7, 8, 13)
        passed += d["fec_detected_errors"] == 0 and d["parity_checked"] >= D.LI_PARTIAL_MIN_CHECKS
    assert passed == 0


def test_single_data_bit_errors_seen_unless_counted_unchecked():
    rng = np.random.default_rng(11)
    p = bytes(rng.integers(0, 256, 13).tolist())
    s = S.lora_li_symbols(p, 7, 8)
    assert P.decode_li_partial(s[:28], 7, 8, 13)["codewords_partly_checked"] > 0
    assert P.decode_li_partial(s[:29], 7, 8, 13)["codewords_partly_checked"] == 0      # rows 4-6 complete
    for k, unchecked in ((22, 18), (25, 0), (32, 0)):
        assert P.decode_li_partial(s[:k], 7, 8, 13)["data_bits_unchecked"] == unchecked
        missed = 0
        for i in range(18):                                         # every symbol holding data bits
            v = list(s[:k])
            v[i] = (v[i] + 1) % 128 if i >= 8 else (v[i] + 4) % 128  # one Gray step = one coded bit
            d = P.decode_li_partial(v, 7, 8, 13)
            missed += d["fec_detected_errors"] == 0 and d["payload"] != p
        assert missed == 0 if unchecked == 0 else missed <= 18


@pytest.mark.parametrize("typ,nonce,role", [(0, 41, "control"), (1, 41, "control"), (1, 42, "telemetry"),
                                            (0, 42, "unknown")])
def test_single_role_ota8(typ, nonce, role):
    p = E.build_packet8(bytes(10), typ, UID, nonce)
    init, bits = E.crc_init(p)
    assert bits == 16 and init == ((UID[4] << 8 | UID[5]) ^ (4 << 8) ^ nonce)
    assert E.single_role(p, init, 0)[0] == role


def _capture(packets, n=1 << 18, fs=7.68e6, fc=2440e6, snr=8, seed=5):
    """packets: [(bytes, t0_us, f_hz)] of the 100 Hz 8ch mode, IQ inverted (UID5 bit 0 = 0)."""
    band, sf, bw, cw, pre, pl, hop, ival = D.ELRS_LORA["2g4_100hz_8ch"]
    rng = np.random.default_rng(seed)
    x = S.noise_capture(n, rng)
    bursts = []
    for p, t0, f in packets:
        iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=S.lora_li_symbols(p, sf, cw), sync_word=0x12, iq_invert=True,
                              cfo_hz=7e-6 * f, fs=fs, rng=rng)
        bursts.append(dict(t0_us=t0, f_hz=f, iq=iq, bw_hz=bw))
    y, _ = S.embed(x, fs, fc, bursts, snr)
    return y, fs, fc


RCB = bytes.fromhex("895b011f7cf0c1071f7c")                       # bench RC body (bytes 1-10)


def test_single_ota8_packets_in_a_capture():
    pk = [(E.build_packet8(RCB, 0, UID, 41, byte0_high=0x38), 2000, 2441.4e6),       # odd slot: control
          (E.build_packet8(bytes([0x51]) + bytes(9), 1, UID, 44, byte0_high=0x02), 20000, 2425.4e6)]  # data, even
    y, fs, fc = _capture(pk)
    em = sorted((e for e in D.detect(y, fs, fc) if (e.decoded or {}).get("protocol") == "ExpressLRS"),
                key=lambda e: e.start_us)
    assert len(em) == 2, [(e.label, e.decoded) for e in D.detect(y, fs, fc)]
    a, b = em[0].decoded, em[1].decoded
    assert a["ota"] == "OTA8" and a["crc_basis"] == "single" and a["role"] == "control" and a["fields"]["armed"]
    assert a["air_mode"] == "2g4_100hz_8ch" and a["payload_hex"] == pk[0][0].hex()
    assert b["role"] == "telemetry" and b["fields"] == dict(kind="data", package_index=1, stubborn_ack=0,
                                                            payload_hex="51" + "00" * 9) and b["fields"]["package_index"] == 1
    assert em[0].label.startswith("elrs_lora")


def test_packet_cut_by_the_capture_end_is_decoded_and_marked():
    n, fs = 1 << 18, 7.68e6
    end_us = n / fs * 1e6
    sym_us = 128 / 812.5e3 * 1e6
    t0 = end_us - (12 + 4.25 + 24) * sym_us                          # the capture ends after ~24 of 32 symbols
    pk = [(E.build_packet8(bytes([0x51]) + bytes(9), 1, UID, 44, byte0_high=0x02), t0, 2425.4e6)]
    y, fs, fc = _capture(pk, n=n, fs=fs)
    em = [e for e in D.detect(y, fs, fc) if (e.decoded or {}).get("protocol") == "ExpressLRS"]
    assert len(em) == 1
    d, f = em[0].decoded, em[0].features
    assert f["cut_by_capture_end"] and d["truncated"] and d["symbols_needed"] == 32 and d["symbols_present"] < 32
    assert d["payload_hex"] == pk[0][0].hex() and d["role"] == "telemetry" and d["parity_checked"] >= 20


def test_three_ota8_packets_verify_a_link():
    # TLM 1:4 with UID5 bits 1:0 = 00 (as on the bench): nonce 44 is the receiver's, 45 / 46 the handset's
    pk = [(E.build_packet8(bytes([0x51]) + bytes(9), 1, UID, 44, byte0_high=0x02), 2000, 2425.4e6),
          (E.build_packet8(RCB, 0, UID, 45, byte0_high=0x38), 12000, 2441.4e6),
          (E.build_packet8(RCB, 0, UID, 46, byte0_high=0x28), 22000, 2410.4e6)]
    y, fs, fc = _capture(pk)
    em = sorted((e for e in D.detect(y, fs, fc) if (e.decoded or {}).get("crc_basis") == "link"),
                key=lambda e: e.start_us)
    assert len(em) == 3
    assert [e.decoded["role"] for e in em][1] == "control" and em[0].decoded["link"]["ota"] == "OTA8"
    assert em[0].decoded["crc_ok"] is True and em[0].decoded["link"]["crc_seed_uid4_xor_version"] == "0x27"
    assert em[1].decoded["fields"]["kind"] == "RC data"
