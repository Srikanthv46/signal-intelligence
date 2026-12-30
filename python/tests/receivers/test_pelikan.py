"""Pelikan RC (A7105, 250 kb/s; bench 2026-12-19, bench/pelikan_2417): the four live packets parse with both sums,
built packets round-trip, a broken sum or the wrong ID code is rejected, and synthetic bursts go through rc_link detect
-> label, fields, model block; nothing from noise."""
import numpy as np

from spectrum_intel.receivers.rc_link import detector as D, pelikan as PK, synth as S
from spectrum_intel.receivers.rc_link.plugin import PLUGINS

FS, FC = 61.44e6, 2420e6
LIVE = ("150002001bfea922fb000a02af6415", "150000000000aa22e1aa0a03af648c", "150002001bfea922fb000a04af6417",
        "150000000000aa22e1aa0b00af648a")       # testdata/live/LIVE_PELIKAN_2417MHz, 5.7 / 13.6 / 21.6 / 29.6 ms
TX = bytes.fromhex("0022af64")


def test_live_packets_parse():
    ds = [PK.parse(bytes.fromhex(h)) for h in LIVE]
    assert all(d and d["tx_id"] == "0022af64" for d in ds)
    assert ds[0]["channels"] == {"ch1": 514, "ch2": 512, "ch3": 539, "ch4": 510}
    assert ds[1]["channel_group"] == "5-8" and ds[1]["channels_pct"]["ch5"] == 0.0
    assert [(d["hop_index"], d["packet_counter"]) for d in ds] == [(10, 2), (10, 3), (10, 4), (11, 0)]


def test_build_round_trip_and_rejects():
    p = PK.build_packet(TX, [514, 512, 539, 510], hop=10, count=2)
    assert p.hex() == LIVE[0]
    assert PK.build_packet(TX, [512] * 4, upper=True, hop=11).hex() == LIVE[3]
    bad = bytearray(p); bad[3] ^= 1
    assert PK.parse(bytes(bad)) is None
    b = PK.parse(PK.build_packet(TX, [], bind=True))
    assert b["packet_name"] == "bind" and b["variant"] == "Pro" and b["tx_id"] == "0022af64"
    s = PK.parse(PK.build_packet(TX, [600, 512, 400], kind="scx24", hop=3, count=1))
    assert s["variant"] == "SCX24" and s["channels"]["ch1"] == 600


def test_try_decode_burst():
    rng = np.random.default_rng(5)
    iq, _ = S.a7105_burst(PK.ID_CODE, bytes.fromhex(LIVE[0]), rate=PK.RATE, cfo_hz=6e3, rng=rng)
    up = 8 * PK.RATE
    y = iq[::int(FS // up)][:]                                          # 61.44 MSps -> 2.048 MSps (~8 samples/bit)
    d = PK.try_decode(np.r_[np.zeros(40, np.complex64), y], FS / int(FS // up))
    assert d and d["packet_hex"] == LIVE[0] and d["id_bit_errors"] == 0
    iq, _ = S.a7105_burst(0x5475C52A, bytes.fromhex(LIVE[0]), rate=PK.RATE, rng=rng)    # AFHDS ID code: not Pelikan
    assert PK.try_decode(iq[::int(FS // up)], FS / int(FS // up)) is None


def test_detect_pipeline():
    rng = np.random.default_rng(11)
    x = S.noise_capture(1 << 21, rng)
    bursts = []
    for k, (h, ch) in enumerate(zip(LIVE, (34, 34, 34, 14))):          # the live hop pattern, 7.98 ms apart
        iq, _ = S.a7105_burst(PK.ID_CODE, bytes.fromhex(h), rate=PK.RATE, cfo_hz=5e3, rng=rng)
        bursts.append(dict(t0_us=1500 + 7980 * k, f_hz=PK.A7105_F0 + ch * PK.A7105_STEP, iq=iq, bw_hz=0.8e6))
    y, _ = S.embed(x, FS, FC, bursts, 14)
    em = [e for e in D.detect(y, FS, FC) if e.label == "pelikan"]
    assert len(em) == 4 and {e.decoded["a7105_channel"] for e in em} == {34, 14}
    assert all(e.features["symbol_rate"] == PK.RATE for e in em)
    P = PLUGINS[0]
    assert P.pretty("pelikan", em) == "Pelikan RC (A7105)"
    f = P.summarise(em, None)["fields"]
    assert f["pelikan"]["tx_ids"] == ["0022af64"] and f["pelikan"]["variants"][0].startswith("Pro")
    assert f["pelikan"]["channels"]["ch3"] == 539 and f["pelikan"]["hop_indices"] == [10, 11]
    assert f["model"]["family"] == "Pelikan"
    assert not [e for e in D.detect(S.noise_capture(1 << 21, rng), FS, FC) if e.label == "pelikan"]
