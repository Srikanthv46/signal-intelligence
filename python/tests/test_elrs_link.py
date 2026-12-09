"""ExpressLRS link-level CRC check of non-SYNC packets (bench 2026-12-08, testdata/live/LIVE_ELRS_DUAL150_915MHz):
the CRC init that makes a packet pass is unique (GF(2) inverse), and >= 3 packets of one link share the UID byte and
walk their nonces with the slot count. Dual-band 150 Hz air mode (900 MHz side: SF6, CR 4/8, preamble 12, OTA4).
Control vs telemetry from the slot schedule (research/drone_transmitters/23_control_vs_telemetry.md Part A): the
receiver transmits only in slots N % TlmDenom == 0."""
import numpy as np
import pytest

from spectrum_intel.receivers.rc_link import detector as D, elrs as E, synth as S

UID = bytes([0x9A, 0x01, 0x5C, 0x7E, 0x33, 0xC4])
# the bench packets (915 MHz capture 2026-12-08 11:51:39), slots n..n+2: RX link statistics, TX RC data, RX data
# (TLM ratio 1:2; oscillators +6.79 / +7.39 / +6.79 ppm)
BENCH = [(9056.4, "4000c2c2e42400fa"), (16743.4, "540002f83f807881"), (22453.6, "3901c8050927121f")]


@pytest.mark.parametrize("seed", range(20))
def test_crc_init_unique_roundtrip(seed):
    rng = np.random.default_rng(seed)
    uid, nonce = bytes(rng.integers(0, 256, 6).tolist()), int(rng.integers(0, 256))
    p = E.build_packet(bytes(rng.integers(0, 256, 6).tolist()), int(rng.integers(0, 2)), uid, nonce, ver=4)
    init, bits = E.crc_init(p)
    assert bits == 14 and init == (((uid[4] << 8) | uid[5]) ^ (4 << 8) ^ nonce) & 0x3FFF
    assert E.crc(bytes([p[0] & 3]) + p[1:7], init, 14) == ((p[0] >> 2) << 8) | p[7]


def test_crc_init_ota8_invertible():
    assert E._inverse(11, 16) is not None and E._inverse(7, 14) is not None


def test_bench_packets_verify_as_one_link():
    pk = [(t, *E.crc_init(bytes.fromhex(h))) for t, h in BENCH]
    assert [hex(p[1]) for p in pk] == ["0x27f2", "0x27f3", "0x27f4"]
    r = E.link_check(pk, D.ELRS_LORA["dual_150hz"][7])
    assert r and r["members"] == [0, 1, 2] and r["nonce_offsets"] == [0, 1, 2] and r["high"] == 0x27


def test_bench_roles_from_slot_schedule():
    """Only one UID5 / TlmDenom hypothesis fits the bench packets with one role per oscillator: TLM 1:2, the two
    +6.79 ppm packets from the receiver, the +7.39 ppm one from the handset."""
    lo = [E.crc_init(bytes.fromhex(h))[0] & 0xFF for _, h in BENCH]
    assert E.slot_roles(lo, [0, 1, 2], [0, 1, 0]) == (["telemetry", "control", "telemetry"], [2])
    # without oscillators the odd slot is still certain: a receiver slot is never odd (TlmDenom >= 2)
    assert E.slot_roles(lo, [0, 1, 2], [None] * 3)[0] == ["unknown", "control", "unknown"]
    # one oscillator, adjacent slots: both from the handset (receiver slots are never adjacent)
    assert E.slot_roles(lo[:2], [0, 1], [0, 0])[0] == ["control", "control"]


@pytest.mark.parametrize("den", [2, 4, 8])
def test_slot_roles_synthetic(den):
    """Handset in every slot but the receiver's; receiver in slots N % den == 0: roles certain from >= 2 receiver
    packets on another oscillator."""
    uid5, n0 = 0xC4, 37
    slots = [n0 + k for k in range(2 * den + 1) if (n0 + k) % den == 0 or k % 3 == 0]
    lo = [(n & 0xFF) ^ uid5 for n in slots]
    groups = [1 if n % den == 0 else 0 for n in slots]
    roles, dens = E.slot_roles(lo, [n - slots[0] for n in slots], groups)
    assert roles == ["telemetry" if n % den == 0 else "control" for n in slots] and den in dens


def test_tlm_denom():
    assert [E.tlm_denom(c) for c in range(8)] == [1, 128, 64, 32, 16, 8, 4, 2]


def test_bench_fields():
    ls = E.ota4_fields(bytes.fromhex(BENCH[0][1]), uplink=False)
    assert ls["kind"] == "link statistics" and ls["uplink_rssi1_dbm"] == -66 and ls["uplink_lq"] == 100
    rc = E.ota4_fields(bytes.fromhex(BENCH[1][1]), uplink=True)
    assert rc["kind"] == "RC data" and rc["channels_us"] == [1500, 1500, 2012, 1500] and rc["armed"] is False
    dt = E.ota4_fields(bytes.fromhex(BENCH[2][1]), uplink=False)
    assert dt["kind"] == "data" and dt["package_index"] == 1 and dt["payload_hex"] == "c805092712"


def test_random_packets_never_form_a_link():
    rng = np.random.default_rng(7)
    passes = 0
    for _ in range(3000):
        pk = []
        for j in range(3):
            p = bytes(rng.integers(0, 256, 8).tolist())
            pk.append((j * 6666.0 + rng.uniform(-300, 300), *E.crc_init(p)))
        passes += E.link_check(pk, 6666) is not None
    assert passes == 0


def test_two_packets_are_not_enough():
    pk = [(t, *E.crc_init(bytes.fromhex(h))) for t, h in BENCH[:2]]
    assert E.link_check(pk, 6666) is None


def test_copies_of_one_packet_do_not_verify_a_link():
    # survey 2026-12-08: one packet seen on several carriers at once is one transmission, not three
    t, h = BENCH[0]
    assert E.link_check([(t + dt, *E.crc_init(bytes.fromhex(h))) for dt in (0.0, 30.0, 44.0)], 6666) is None
    pk = [(t, *E.crc_init(bytes.fromhex(h))) for t, h in BENCH] + [(BENCH[1][0] + 40.0,
                                                                   *E.crc_init(bytes.fromhex(BENCH[1][1])))]
    r = E.link_check(pk, 6666)
    assert r is not None and sorted(r["members"]) == [0, 1, 2, 3] and sorted(r["nonce_offsets"]) == [0, 1, 1, 2]


def _capture(pk, rng, fs=15.36e6, fc=913e6, snr=15):
    band, sf, bw, cr_den, pre, pl, hop, ival = D.ELRS_LORA["dual_150hz"]
    x = S.noise_capture(1 << 19, rng)
    bursts = []
    for p, ppm, f, slot, rx in pk:
        iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=S.lora_implicit_symbols(p, sf, cr_den - 4), sync_word=0x12,
                              cfo_hz=ppm * 1e-6 * f, fs=fs, rng=rng)
        bursts.append(dict(t0_us=1000 + slot * ival + (900 if rx else 0), f_hz=f, iq=iq, bw_hz=bw))
    y, _ = S.embed(x, fs, fc, bursts, snr)
    em = D.detect(y, fs, fc)
    return em, sorted([e for e in em if (e.decoded or {}).get("crc_basis") == "link"], key=lambda e: e.start_us)


def test_dual150_link_in_capture():
    """TX RC data (slot 41), RX link statistics (slot 42, another crystal), TX data (slot 43) in noise, TLM 1:2 ->
    every one link-verified, roles certain from the slot schedule, RC channels and link statistics parsed."""
    rng = np.random.default_rng(3)
    n0 = 41
    pk = [(E.build_packet(bytes([0x00, 0xC2, 0xC2, 0xE4, 0x24, 0x00]), 0, UID, n0), 3.0, 917.3e6, 0, False),
          (E.build_packet(bytes([0x00, 0xC2, 0xC2, 0xE4, 0x24, 0x00]), 0, UID, n0 + 1), 9.5, 917.3e6, 1, True),
          (E.build_packet(bytes([0x01, 0xC8, 0x05, 0x09, 0x27, 0x12]), 1, UID, n0 + 2), 3.0, 908.3e6, 2, False)]
    em_all, em = _capture(pk, rng)
    assert len(em) == 3, [(e.label, e.decoded) for e in em_all]
    assert [e.decoded["nonce_offset"] for e in em] == [0, 1, 2]
    assert [e.decoded["role"] for e in em] == ["control", "telemetry", "control"]
    assert all(e.decoded["role_certainty"] == "certain" for e in em)
    assert em[0].decoded["link"]["tlm_ratio"] == ["1:2"]
    assert em[0].decoded["fields"]["channels_10bit"] == [512, 176, 588, 147]
    assert em[1].decoded["fields"]["kind"] == "link statistics" and em[1].decoded["fields"]["uplink_lq"] == 100
    assert em[2].decoded["fields"]["kind"] == "data"
    assert all(e.label == "elrs_lora_sf6_bw500k" and e.features["elrs_modes"] == ["dual_150hz"] for e in em)
    # the handset's DATA chunk starts a baro frame: the frame type says aircraft data, against the slot role
    st = {s["role"]: s for s in em[0].decoded["link"]["streams"]}
    assert st["telemetry"]["messages"] == []                       # link statistics index 0 = idle
    fr = st["control"]["messages"][0]["crsf_frames"][0]
    assert fr["type"] == "0x09" and fr["fields"] == {"altitude_m": 0.2} and fr["agrees_with_slot_role"] is False


def test_sync_packet_verifies_single_packets():
    """With a SYNC packet (slot 40, TLM 1:4) only two other packets are in the block, too few for the link check:
    the SYNC's UID and slot nonce verify each one, and the ratio gives the roles (slot 41 handset, 44 receiver)."""
    rng = np.random.default_rng(5)
    ns = 40
    sync = E.build_sync(5, ns, 3, 6, UID)                          # tlm code 6 -> TlmDenom 4
    pk = [(sync, 3.0, 917.3e6, 0, False),
          (E.build_packet(bytes([0x00, 0xC2, 0xC2, 0xE4, 0x24, 0x00]), 0, UID, ns + 1), 3.0, 917.3e6, 1, False),
          (E.build_packet(bytes([0x00, 0x05, 0xF0, 0x50, 0x0A, 0x00]), 0, UID, ns + 4), 9.5, 908.3e6, 4, True)]
    em_all, em = _capture(pk, rng)
    assert len(em) == 2, [(e.label, e.decoded) for e in em_all]
    assert [e.decoded["nonce"] for e in em] == [41, 44]
    assert [e.decoded["role"] for e in em] == ["control", "telemetry"]
    assert em[0].decoded["link"]["tlm_ratio"] == ["1:4"] and "SYNC" in em[0].decoded["link"]["verified_by"]


def _crsf(sync, typ, payload, ext=None):
    body = bytes([typ]) + (bytes(ext) if ext else b"") + bytes(payload)
    return bytes([sync, len(body) + 1]) + body + bytes([E._crc8_d5(body)])


def test_bench_stream_baro_frame():
    """Bench: telemetry link statistics (index 0, idle) then DATA index 1 'c8 05 09 27 12' -> one partial message,
    a CRSF baro-altitude frame (7 bytes, 5 present): +0.2 m, aircraft data (high), no CRC yet."""
    ch = [(0, *E.ota4_chunk(bytes.fromhex(BENCH[0][1]), "telemetry")),
          (2, *E.ota4_chunk(bytes.fromhex(BENCH[2][1]), "telemetry"))]
    m = E.reassemble(ch, 127)
    assert len(m) == 1 and m[0]["indices"] == [1] and not m[0]["complete"]
    f = E.crsf_frames(m[0]["data"])
    assert len(f) == 1 and f[0]["type_name"] == "baro altitude" and f[0]["crc_ok"] is None
    assert f[0]["fields"] == {"altitude_m": 0.2} and (f[0]["role"], f[0]["role_certainty"]) == ("telemetry", "high")


def test_reassemble_stubborn_rules():
    gps = _crsf(0xC8, 0x02, (127000000).to_bytes(4, "big") + (774000000).to_bytes(4, "big", signed=True)
                + bytes([0, 100, 0x23, 0x28, 0x03, 0xF2, 9]))                       # 19 bytes -> 4 chunks
    ck = [gps[i:i + 5].ljust(5, b"\0") for i in range(0, len(gps), 5)]
    seq = [(0, 0, b"\0" * 5), (1, 1, ck[0]), (2, 1, ck[0]), (3, 2, ck[1]), (4, 3, ck[2]), (5, 0, ck[3])]
    m = E.reassemble(seq, 127)
    assert len(m) == 1 and m[0]["complete"] and m[0]["indices"] == [1, 2, 3, 0]    # repeat of index 1 dropped
    f = E.crsf_frames(m[0]["data"])
    assert len(f) == 1 and f[0]["crc_ok"] and (f[0]["role"], f[0]["role_certainty"]) == ("telemetry", "certain")
    assert f[0]["fields"] == dict(latitude_deg=12.7, longitude_deg=77.4, groundspeed_kmh=10.0, heading_deg=90.0,
                                  altitude_m=10, satellites=9)
    # a gap in the index sequence, a resync and a chunk without its start give no message data
    assert E.reassemble([(0, 1, ck[0]), (1, 3, ck[2])], 127)[0]["indices"] == [1]
    assert E.reassemble([(0, 2, ck[1]), (1, 0, ck[3])], 127) == []
    r = E.reassemble([(0, 1, ck[0]), (1, 127, b"\0" * 5), (2, 0, ck[3])], 127)
    assert len(r) == 1 and not r[0]["complete"]


def test_crsf_frames_direction_and_crc():
    up = _crsf(0xC8, 0x2C, [0x05, 0x00], ext=(0xEC, 0xEA))         # parameter read handset -> receiver: uplink
    dn = _crsf(0xC8, 0x2B, b"\x05\x00abc", ext=(0xEA, 0xEC))      # parameter entry receiver -> handset: downlink
    f = E.crsf_frames(up + dn)
    assert [(x["role"], x["role_certainty"]) for x in f] == [("control", "certain"), ("telemetry", "certain")]
    assert f[0]["dest"] == "0xEC" and f[1]["origin"] == "0xEC"
    bad = bytearray(up)
    bad[-1] ^= 1
    f = E.crsf_frames(bytes(bad) + dn)
    assert len(f) == 1 and f[0]["crc_ok"] is False and "role" not in f[0]
    assert E.crsf_frames(_crsf(0xC8, 0x2D, [1, 2, 3], ext=(0x00, 0xEA)))[0]["role"] == "unknown"   # broadcast
    assert E.crsf_frames(bytes([0x55, 5, 9, 0x27, 0x12])) == []                                     # not an address
    b4 = E.crsf_frames(_crsf(0xC8, 0x09, [0x80, 0x64, 0xFF, 0x9C]))[0]["fields"]               # ELRS 4-byte form
    assert b4 == dict(altitude_m=100, vertical_speed_cm_s=-100)
