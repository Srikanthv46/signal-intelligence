"""TBS Crossfire 150 Hz FSK (research, PLAN R9; research/drone_transmitters/08_crossfire_dsm.md): synthetic uplink
packets on the 868 grid through rc_link detect -> sync word, packet bytes, grid channel."""
import numpy as np
import pytest

from spectrum_intel.receivers.rc_link import crossfire as CF, detector as D, synth as S
from spectrum_intel.receivers.rc_link.plugin import PLUGINS

FS, FC = 61.44e6, 868e6


def test_grid():
    assert CF.grid_channel(860.165e6 + 7 * 260e3) == {"band": "868", "channel": 7, "link": "uplink"}
    assert CF.grid_channel(860.165e6 + 57 * 260e3) == {"band": "868", "channel": 7, "link": "downlink"}
    assert CF.grid_channel(861.0e6) is None
    # 915 channels 50-99 are also the AU grid (915.165 MHz + n x 260 kHz): the channel says nothing about direction
    assert CF.grid_channel(902.165e6 + 60 * 260e3) == {"band": "915", "channel": 10, "link": "unknown",
                                                     "au_overlap": True}


@pytest.mark.parametrize("snr_db", [20, 12])
def test_crossfire_uplink(snr_db):
    rng = np.random.default_rng(5)
    x = S.noise_capture(1 << 21, rng)
    data = bytes(rng.integers(0, 256, 23).tolist())
    bursts = []
    for k, n in enumerate((12, 30, 44)):                      # three hops, 6.666 ms apart
        iq, _ = S.crossfire_burst(data, cfo_hz=3e3, rng=rng)
        bursts.append(dict(t0_us=1000 + 6666 * k, f_hz=860.165e6 + n * 260e3, iq=iq, bw_hz=170e3))
    y, _ = S.embed(x, FS, FC, bursts, snr_db)
    em = [e for e in D.detect(y, FS, FC) if e.label == "crossfire_sync"]
    assert len(em) == 3
    for e in em:
        d = e.decoded
        assert d["sync"] == "0x3E6B3E" and d["grid"]["link"] == "uplink"
        assert d["length_cue"]["bytes"] == 23 and (d["role"], d["role_certainty"]) == ("control", "high")
        assert "channel agrees" in d["role_basis"]
        errs = bin(int(d["dewhitened_hex"], 16) ^ int(data.hex(), 16)).count("1")
        assert errs <= (0 if snr_db >= 20 else 3), errs              # hard slicer, no CRC to correct with
    f = PLUGINS[0].summarise(em, None)["fields"]["crossfire"]
    assert f["packets"] == 3 and f["band"] == "868" and [c for _, c in f["channels"]] == [12, 30, 44]
    assert f["roles"] == {"control": 3}
    assert PLUGINS[0].pretty("crossfire_sync", em).startswith("TBS Crossfire-like")


@pytest.mark.parametrize("n,link,agrees", [(57, "downlink", True), (9, "uplink", False), (60 + 50, None, None)])
def test_crossfire_downlink_by_length(n, link, agrees):
    """13-byte receiver packets: telemetry from the burst length, on a downlink channel (868 n + 50, channel agrees),
    on a low channel (RACE mode: the channel disagrees, the length wins) and on 915 n >= 50 (AU overlap: no channel
    cue)."""
    rng = np.random.default_rng(7)
    fc = 868e6 if n < 100 else 915e6
    f = (860.165e6 + n * 260e3) if n < 100 else (902.165e6 + (n - 50) * 260e3)
    x = S.noise_capture(1 << 20, rng)
    data = bytes(rng.integers(0, 256, 13).tolist())
    iq, _ = S.crossfire_burst(data, cfo_hz=-2e3, rng=rng)
    y, _ = S.embed(x, FS, fc, [dict(t0_us=2000, f_hz=f, iq=iq, bw_hz=170e3)], 20)
    em = [e for e in D.detect(y, FS, fc) if e.label == "crossfire_sync"]
    assert len(em) == 1
    d = em[0].decoded
    assert d["packet_bytes"] == 13 and d["dewhitened_hex"] == data.hex()
    assert d["length_cue"]["bytes"] == 13 and (d["role"], d["role_certainty"]) == ("telemetry", "high")
    assert d["grid"].get("link") == (link or "unknown")
    if agrees is True:
        assert "channel agrees" in d["role_basis"]
    elif agrees is False:
        assert "RACE" in d["role_basis"]


def test_packet_role_without_length():
    assert CF.packet_role({"band": "868", "channel": 3, "link": "uplink"}, None)[0] == "unknown"
    assert CF.packet_role(None, {"bytes": None, "tail_to_head_power": 0.3})[0] == "unknown"
