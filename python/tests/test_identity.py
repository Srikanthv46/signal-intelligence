"""Identity tokens: api.identity.derive (decode fields -> scoped identifiers) and tracker.identity_tokens.

The same vectors run in C++ (c++/tests/test_identity.cpp reads tests/vectors/identity.json); keep them in sync."""
import json
from pathlib import Path

from spectrum_intel.api import EmitterTracker, identity_tokens
from spectrum_intel.api.identity import derive

VEC = Path(__file__).resolve().parents[2] / "c++" / "tests" / "vectors" / "identity.json"


def test_vectors():
    for v in json.loads(VEC.read_text()):
        assert derive(v["fields"], v.get("decoder")) == v["identifiers"], v["name"]
        sig = {"technology": v.get("technology", "x"), "identifiers": dict(v.get("plain", {}), **v["identifiers"])}
        assert identity_tokens(sig) == v["tokens"], v["name"]


def test_unverified_values_are_ignored():
    # an unverified ELRS seed is only a partial (never a link / unit token)
    assert derive({"elrs_link": {"verified_by": None, "crc_seed_uid4_xor_version": "0x27 (low 6 bits, unverified)"}},
                  "rc_link") == {"partial_ids": ["elrs.seed6:27"]}
    f = {"elrs_sync": {"uid4": 0x23, "uid5": 0xF0, "binding": True},
         "elrs_gfsk": {"sync_packets": 0, "uid4": 0x23, "uid5": 0xF0, "binding": False},
         "afhds1": {"crc_ok": 0, "tx_ids": ["01020304"]},
         "toy_drone": {"tx_ids": ["aa"], "addresses": ["bb"]},
         "xn297": {"addresses": ["0102030405"], "tx_ids": []},
         "crossfire": {"sync": "0x3E6B3E"}, "ogn": {"addresses": ["ICAO:ABCDEF"]},
         "flarm": {"radio_ids": ["ABCDEF"]}, "hubsan": {"id_codes": ["0x55201041", "0xAA201041"]},
         "bredr": {"laps": ["9E8B33"]}, "sik": {"netid": 25, "packets_radio_crc_ok": 0}}
    assert derive(f, "rc_link") == {}


def test_drone_id_and_remote_id_excluded():
    sig = {"technology": "dji_droneid", "identifiers": {"serial": "F6CDC2448003K673", "uas_id": "1581F5FJD123"}}
    assert identity_tokens(sig) == []
    f = {"remote_id": {"uas_id": "X"}, "uas_id": "X",
         "bursts": [{"decoded": {"crc_ok": True, "adv_addr": "00:11:22:33:44:55", "tx_addr_random": False,
                                 "ad": {"remote_id": {"uas_id": "X"}}}}]}
    assert derive(f, "rc_link") == {"identity_excluded": ["*"]}
    assert identity_tokens({"technology": "remote_id", "identifiers": derive(f, "rc_link")}) == []


def test_tracker_merges_a_hopping_link_by_link_id():
    def sig(i, mhz, link):
        return {"id": i, "category": "emission", "technology": "elrs", "label": "ExpressLRS",
                "frequency": {"center_hz": mhz * 1e6, "bandwidth_hz": 800e3}, "time": {"start_utc": None},
                "identifiers": {"link_ids": [link]}}
    tr = EmitterTracker()
    r = tr.update({"signals": [sig(0, 2410.4, "elrs.uid:23f0"), sig(1, 2470.4, "elrs.uid:23f0"),
                               sig(2, 2440.4, "elrs.uid:1111")]})
    assert len(r["tracks"]) == 2
    a = next(t for t in r["tracks"] if 0 in t["signal_ids"])
    assert a["signal_ids"] == [0, 1] and a["match"] == "new"
    r2 = tr.update({"signals": [sig(0, 2455.4, "elrs.uid:23f0")]})
    assert r2["tracks"][0]["track_id"] == a["track_id"] and r2["tracks"][0]["match"] == "identity"


def test_wifi_remote_id_macs_cover_every_frame():
    from spectrum_intel.receivers.wifi.droneid import remote_id_macs
    macs = [{"ta": "70:70:70:00:00:01", "bssid": "70:70:70:00:00:01"}] * 300 + \
        [{"ta": "60:60:1F:AA:BB:DD", "bssid": "60:60:1f:aa:bb:dd", "addr3": "60:60:1f:aa:bb:dd", "remote_id": {"x": 1}}]
    assert remote_id_macs(macs) == ["60:60:1f:aa:bb:dd"]


def test_implied_partials_vectors():
    from spectrum_intel.api import implied_partials
    vecs = json.loads((VEC.parent / "identity_implied.json").read_text())
    for v in vecs:
        assert implied_partials(v["signal"], v["token"]) == v["implies"], (v["name"], v["token"])
    # bench 2026-12-08..23: the uid 23f0 link (OTA version 4) sends seed 27; version 3 would be seed 20
    got = {(v["name"], tuple(v["implies"])) for v in vecs if v["implies"]}
    assert ("elrs sync + verified OTA4 link", ("elrs.seed6:27", "elrs.seed8:27")) in got
    assert ("elrs SYNC OTA version 3", ("elrs.seed6:20", "elrs.seed8:20")) in got
    assert len(got) == 2                    # no version, mixed versions, other tokens: nothing


def test_adsl_and_fanet_excluded():
    for f in ({"adsl": {"addresses": ["ICAO:4CA123"]}}, {"fanet": {"device_ids": ["11:2233"]}}):
        ids = derive(f, "rc_link")
        assert ids == {"identity_excluded": ["*"]}
        assert identity_tokens({"technology": "x", "identifiers": ids}) == []
