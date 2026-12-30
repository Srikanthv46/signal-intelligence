"""XN297 / Bayang toy drones (research, PLAN R8; research/drone_transmitters/10_cc2500_a7105_xn297_flarm_xbee.md):
scramble table, packet encode / decode, rc_link detect -> address, TX ID, label, fields, model."""
import numpy as np
import pytest

from spectrum_intel.receivers.rc_link import detector as D, synth as S, xn297 as X
from spectrum_intel.receivers.rc_link.plugin import PLUGINS

FS, FC = 61.44e6, 2440e6
TX = bytes([0x11, 0x22, 0x33, 0x44, 0x55])


def test_scramble_table_matches_published_start():
    assert X.SCRAMBLE[:8] == [0xE3, 0xB1, 0x4B, 0xEA, 0x85, 0xBC, 0xE5, 0x66]


@pytest.mark.parametrize("kind", ["bind", "data"])
def test_decode(kind):
    rng = np.random.default_rng(1)
    p = S.bayang_payload(kind, TX, (700, 512, 100, 300))
    iq, _ = S.xn297_burst(TX, p, fs=8e6, rng=rng)
    d = X.try_decode(iq, 8e6)
    assert d["checksum_ok"] and d["address"] == "1122334455" and d["packet_name"] == kind
    if kind == "bind":
        assert d["tx_id"] == "1122334455" and d["hop_channels"] == [0, 0x14, 0x34, 0x54]
    else:
        assert d["sticks"] == dict(aileron=700, elevator=512, throttle=100, rudder=300)
    assert X.try_decode(rng.normal(size=4000) + 1j * rng.normal(size=4000), 8e6) is None


def test_detect():
    rng = np.random.default_rng(5)
    x = S.noise_capture(1 << 21, rng)
    bursts = []
    for k, f in enumerate((2420.0e6, 2436.0e6, 2452.0e6)):        # Bayang hops every 2 ms
        iq, _ = S.xn297_burst(TX, S.bayang_payload("data", TX), cfo_hz=10e3, rng=rng)
        bursts.append(dict(t0_us=1000 + 2000 * k, f_hz=f, iq=iq, bw_hz=1.2e6))
    y, _ = S.embed(x, FS, FC, bursts, 20)
    em = [e for e in D.detect(y, FS, FC) if e.label == "bayang"]
    assert len(em) == 3
    out = PLUGINS[0].summarise(em, None)
    assert out["fields"]["xn297"]["addresses"] == ["1122334455"] and out["fields"]["xn297"]["bayang_checksum_ok"] == 3
    assert out["fields"]["model"]["family"] == "Bayang (XN297) toy drone"
    assert PLUGINS[0].pretty("bayang", em) == "Bayang (XN297)"


# live 2462 MHz XN297 link (bench/xn297_2462, testdata/live/LIVE_AFHDS2A_2440MHz): on-air bytes after the prefix
LIVE_AIR = [bytes.fromhex("77c17dba9f6225266a2ecd891368fa13c762ac83d4"),
            bytes.fromhex("77c17dba9f622526662ecd891368fa13c76287e514"),
            bytes.fromhex("77c17dba9ee225266e2ecd891368fa13c7628b7f94")]


def test_live_crc_constant():
    for air in LIVE_AIR:                        # 19 CRC-covered bytes, measured length constant 0x3917
        assert X.crc16(air[:19]) ^ (air[19] << 8 | air[20]) == X.CRC_XOR[19][0]


def test_decode_crc_verified():
    rng = np.random.default_rng(3)
    addr, pl = bytes.fromhex("50367094"), bytes.fromhex("587b0302e6018280808028300000dc")
    iq, _ = S.xn297_burst(addr, pl, fs=8e6, rng=rng, crc_xor=0x3917)
    d = X.try_decode(iq, 8e6)
    assert d["crc_ok"] is True and d["protocol"] == "XN297 link (CRC ok)"
    assert d["address"] == "50367094" and d["payload_hex"] == pl.hex() and d["address_len"] == 4
    iq, _ = S.xn297_burst(addr, pl, fs=8e6, rng=rng, crc_xor=0x1234)      # wrong constant: prefix match only
    d = X.try_decode(iq, 8e6)
    assert d["crc_ok"] is None and d["protocol"].startswith("XN297-like")


def test_detect_crc_verified_label():
    rng = np.random.default_rng(7)
    x = S.noise_capture(1 << 21, rng)
    iq, _ = S.xn297_burst(bytes.fromhex("50367094"), bytes.fromhex("587b0302e6018280808028300000dc"),
                          cfo_hz=5e3, rng=rng, crc_xor=0x3917)
    y, _ = S.embed(x, FS, FC, [dict(t0_us=2000, f_hz=2462e6, iq=iq, bw_hz=1.2e6)], 25)
    em = [e for e in D.detect(y, FS, FC) if e.label == "xn297"]
    assert len(em) == 1 and em[0].decoded["crc_ok"] is True
    out = PLUGINS[0].summarise(em, None)
    assert out["status"] == "success" and PLUGINS[0].pretty("xn297", em) == "XN297 link (CRC ok)"
    assert out["fields"]["xn297"]["crc_ok"] == 1
