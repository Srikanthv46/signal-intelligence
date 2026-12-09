"""Control vs telemetry for the RC links of research/drone_transmitters/23_control_vs_telemetry.md Part D (PLAN CT5):
synthetic packets of each direction through the decoders -> role, certainty, basis. FrSky D16 telemetry is length
0x0E (D8 stays unknown), HoTT 22 bytes (sync D391 or 2C6E), Hitec 0x0C / 0x0A, RadioLink 15 bytes, AFHDS 2A by
type, Hubsan 0xE0 / 0xE1, Bayang 0x85."""
from fractions import Fraction

import numpy as np
import pytest
from scipy.signal import resample_poly

from spectrum_intel.receivers.rc_link import (afhds2a as A, cc2500 as CC, hitec as HI, hott as H, hubsan as HB,
                                              radiolink as RL, synth as S, xn297 as X)
from spectrum_intel.receivers.rc_link.plugin import _add_roles


def _y(iq, fs_out):
    fr = Fraction(fs_out / S.FS).limit_denominator(1000)
    return resample_poly(np.r_[np.zeros(500), iq, np.zeros(500)], fr.numerator, fr.denominator), \
        fr.numerator / fr.denominator * S.FS


def _role(d):
    return d["role"], d["role_certainty"]


@pytest.mark.parametrize("variant", ["D16 v1", "D16 v2", "D16 LBT"])
def test_frsky_d16_telemetry_length(variant):
    rng = np.random.default_rng(3)
    br = S.FRSKY_PHY[variant][0]
    tl = bytearray(rng.integers(0, 256, 12).tolist())              # 12 bytes after the length byte -> length 0x0E
    tl[0:2], tl[3:7] = b"\x34\x12", bytes([0x80 | 0x5A, 0x13, 3, 0x98])   # (random: a balanced synthetic burst)
    d = CC.try_identify(S.frsky_burst(variant, bytes(tl), fs=8 * br, rng=rng)[0], 8 * br, br)
    assert d["crc_ok"] and d["length"] == 0x0E and d["tx_id"] == "0x1234" and _role(d) == ("telemetry", "certain")
    assert d["variant"] == ("D16 v2" if variant == "D16 v2" else "D16")
    assert d["telemetry"] == dict(rssi_or_a1=0xDA, rssi_flag=True, sequence=0x13, sport_bytes=3,
                                  sport_hex=bytes(tl[6:9]).hex())
    ctl = bytes([0x34, 0x12]) + bytes(rng.integers(0, 256, (0x20 if variant == "D16 LBT" else 0x1D) - 4).tolist())
    d = CC.try_identify(S.frsky_burst(variant, ctl, fs=8 * br, rng=rng)[0], 8 * br, br)
    assert d["crc_ok"] and _role(d) == ("control", "certain")


def test_frsky_d8_role_unknown():
    rng = np.random.default_rng(4)
    br = S.FRSKY_PHY["D8"][0]
    d = CC.try_identify(S.frsky_burst("D8", bytes([0x34, 0x12]) + bytes(rng.integers(0, 256, 15).tolist()), fs=8 * br, rng=rng)[0], 8 * br, br)
    assert d["crc_ok"] and _role(d) == ("unknown", "unknown") and "no type field" in d["role_basis"]


@pytest.mark.parametrize("sync", [H.SYNC_TX, H.SYNC_TLM])
def test_hott_roles(sync):
    rng = np.random.default_rng(1)
    tlm = bytes.fromhex("7c94000d50" "31bd010090") + bytes([0, 0, 0, 52, 45, 200, 100]) + bytes(5)
    y, o = _y(S.hott_burst(tlm, sync=sync, rng=rng)[0], 8 * H.RATE)
    d = H.try_decode(y, o)
    assert d["packet_name"] == "telemetry" and d["rx_voltage_v"] == 5.2 and _role(d) == ("telemetry", "certain")
    tx = H.tx_packet(3, 17, [3000] * 12, bytes.fromhex("7c94000d50"), bytes.fromhex("31bd010090"))
    y, o = _y(S.hott_burst(tx, rng=rng)[0], 8 * H.RATE)
    assert _role(H.try_decode(y, o)) == ("control", "certain")


def test_hitec_roles():
    rng = np.random.default_rng(2)
    tid = bytes.fromhex("00036a")
    tlm = bytes([0x0C]) + tid + bytes([0, 0x11, 0x00, 0x9C]) + bytes(5)
    y, o = _y(S.hitec_burst(tlm, 0x6A03, rng=rng)[0], 8 * HI.RATE)
    d = HI.hitec_try_decode(y, o)
    assert d["packet_name"] == "telemetry" and _role(d) == ("telemetry", "certain")
    y, o = _y(S.hitec_burst(HI.hitec_frame(tid, [10822] * 9), 0x6A03, rng=rng)[0], 8 * HI.RATE)
    assert _role(HI.hitec_try_decode(y, o)) == ("control", "certain")


@pytest.mark.parametrize("sync,cert", [(0xABCD, "certain"), (0xBADC, "high")])
def test_radiolink_roles(sync, cert):
    rng = np.random.default_rng(5)
    body = bytes([0x05]) + bytes.fromhex("fc110d20") + bytes([0x23, 0x50, 0x2A]) + bytes(6)
    fifo = bytes([0x0F]) + body + bytes([sum(body) & 0xFF])
    y, o = _y(S.radiolink_burst(fifo, sync=sync, rng=rng)[0], 8 * RL.RATE)
    d = RL.try_decode(y, o)
    assert d["packet_name"] == "telemetry" and _role(d) == ("telemetry", cert)
    if sync == 0xABCD:
        fifo = RL.data_packet(0x23, bytes.fromhex("fc110d20"), [1024] * 16, pseudo=26567)
        y, o = _y(S.radiolink_burst(fifo, rng=rng)[0], 8 * RL.RATE)
        assert _role(RL.try_decode(y, o)) == ("control", "certain")


@pytest.mark.parametrize("typ,b9,role", [(0x58, 0x00, ("control", "certain")), (0xAC, 0x01, ("telemetry", "certain")),
                                         (0xAA, 0xFD, ("control", "high")), (0xAA, 0x01, ("telemetry", "high")),
                                         (0xBC, 0x01, ("unknown", "unknown"))])
def test_afhds2a_roles(typ, b9, role):
    rng = np.random.default_rng(6)
    pl = bytes([typ, 1, 2, 3, 4, 5, 6, 7, 8, b9]) + bytes(rng.integers(0, 256, 28).tolist())
    d = A.try_identify(S.afhds2a_burst(pl, fs=4e6, rng=rng)[0], 4e6)
    assert d["crc_ok"] and _role(d) == role


def test_hubsan_roles():
    rng = np.random.default_rng(7)
    for hdr, role in ((0xE0, "telemetry"), (0x20, "control")):
        body = (bytes([0, 0x80, 0, 0x7F, 0, 0x80, 0, 0x80, 0x02, 0x64]) + bytes.fromhex("db042679") if hdr == 0x20
                else bytes(12) + bytes([42, 0]))
        y, o = _y(S.a7105_burst(0x12ABCDEF, HB.packet(hdr, body), rate=100e3, rng=rng)[0], 8e5)
        d = HB.try_decode(y, o)
        assert _role(d) == (role, "certain")
        if hdr == 0xE0:
            assert d["battery_v"] == 4.2


def test_bayang_telemetry():
    rng = np.random.default_rng(8)
    tx = bytes.fromhex("1122334455")
    p = [0x85, 0, 0, 0x01, 0x9A, 0x01, 0x90, 0x32, 0, 0, 0, 0, 0, 0]
    d = X.try_decode(S.xn297_burst(tx, bytes(p + [sum(p) & 0xFF]), fs=8e6, rng=rng)[0], 8e6)
    assert d["packet_name"] == "telemetry" and d["telemetry_hex"] == bytes(p[1:]).hex()
    assert _role(d) == ("telemetry", "certain")
    d = X.try_decode(S.xn297_burst(tx, S.bayang_payload("data", tx), fs=8e6, rng=rng)[0], 8e6)
    assert _role(d) == ("control", "certain")


def test_add_roles():
    f = {}
    _add_roles(f, [dict(role="control"), dict(role="telemetry"), dict(role="control"), {}])
    assert f == {"roles": {"control": 2, "telemetry": 1}}
    f = {}
    _add_roles(f, [{}])
    assert f == {}
