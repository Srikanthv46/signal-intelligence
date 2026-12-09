"""EmitterTracker: transmitters followed across blocks by identity, oscillator fingerprint and channel."""
from spectrum_intel.api.tracker import EmitterTracker


def _sig(i, tech, label, fc, bw=1e6, ids=None, t="2026-11-27T10:00:00+00:00"):
    return {"id": i, "category": "emission", "technology": tech, "label": label,
            "frequency": {"center_hz": fc, "bandwidth_hz": bw}, "time": {"start_utc": t},
            "identifiers": ids or {}}


def _resp(sigs, emitters=(), t="2026-11-27T10:00:00+00:00"):
    return {"input": {"start_time_utc": t}, "signals": list(sigs), "emitters": list(emitters)}


def _em(sids, ppm=None, wrapped=None, freqs=(5770.5,)):
    fp = {}
    if ppm is not None:
        fp = {"carrier_ppm": ppm, "carrier_ppm_sigma": 0.02}
    if wrapped is not None:
        fp = {"cfo_wrapped_hz": wrapped, "cfo_wrapped_sigma_hz": 150.0, "cfo_wrap_hz": 15000.0}
    return {"signal_ids": list(sids), "frequencies": list(freqs), "fingerprint": fp}


def test_identity_follows_across_channels():
    tr = EmitterTracker()
    r1 = tr.update(_resp([_sig(0, "lte", "lte_dl", 1826.5e6, 20e6, {"earfcn": 1415, "pci": 101})]))
    r2 = tr.update(_resp([_sig(3, "lte", "lte_dl", 1826.5e6, 20e6, {"earfcn": 1415, "pci": 101}),
                          _sig(4, "lte", "lte_dl", 1841.5e6, 10e6, {"earfcn": 1565, "pci": 110})],
                         t="2026-11-27T10:00:05+00:00"))
    assert r1["tracks"][0]["new"] and r1["tracks"][0]["track_id"] == "T1"
    by = {t["signal_ids"][0]: t for t in r2["tracks"]}
    assert by[3]["track_id"] == "T1" and by[3]["match"] == "identity" and by[3]["n_blocks"] == 2
    assert by[4]["new"] and by[4]["track_id"] == "T2"


def test_mac_list_overlap_is_identity():
    tr = EmitterTracker()
    tr.update(_resp([_sig(0, "wifi", "wifi_ofdm", 2437e6, 20e6, {"bssids": ["AA:BB:CC:00:00:01"]})]))
    r = tr.update(_resp([_sig(0, "wifi", "wifi_ofdm", 5180e6, 20e6,
                              {"bssids": ["aa:bb:cc:00:00:01", "aa:bb:cc:00:00:02"]})]))
    assert r["tracks"][0]["track_id"] == "T1" and r["tracks"][0]["match"] == "identity"


def test_fingerprint_separates_two_radios_on_one_channel():
    tr = EmitterTracker()
    tr.update(_resp([_sig(0, "drone", "ofdm_hop_15kHz", 5752.5e6, 4.4e6)], [_em([0], ppm=1.20)]))
    same = tr.update(_resp([_sig(1, "drone", "ofdm_hop_15kHz", 5752.5e6, 4.4e6)], [_em([1], ppm=1.23)],
                           t="2026-11-27T10:00:30+00:00"))
    other = tr.update(_resp([_sig(2, "drone", "ofdm_hop_15kHz", 5752.5e6, 4.4e6)], [_em([2], ppm=-2.4)],
                            t="2026-11-27T10:01:00+00:00"))
    assert same["tracks"][0]["track_id"] == "T1" and same["tracks"][0]["match"] == "fingerprint"
    assert other["tracks"][0]["new"] and other["tracks"][0]["track_id"] == "T2"


def test_wrapped_cfo_fingerprint_and_wrap_edge():
    tr = EmitterTracker()
    tr.update(_resp([_sig(0, "drone", "ofdm_link_15kHz", 5770.5e6, 18e6)], [_em([0], wrapped=7300.0)]))
    # -7400 Hz is +7600 Hz: the same oscillator across the +-7.5 kHz wrap
    r = tr.update(_resp([_sig(0, "drone", "ofdm_link_15kHz", 5770.5e6, 18e6)], [_em([0], wrapped=-7400.0)],
                        t="2026-11-27T10:00:01+00:00"))
    assert r["tracks"][0]["track_id"] == "T1" and r["tracks"][0]["match"] == "fingerprint"
    r = tr.update(_resp([_sig(0, "drone", "ofdm_link_15kHz", 5770.5e6, 18e6)], [_em([0], wrapped=2000.0)],
                        t="2026-11-27T10:00:02+00:00"))
    assert r["tracks"][0]["new"]


def test_channel_only_and_ageing():
    tr = EmitterTracker(max_age_s=60)
    tr.update(_resp([_sig(0, "voice_fm", "fm_voice", 446.1e6, 12.5e3)]))
    r = tr.update(_resp([_sig(0, "voice_fm", "fm_voice", 446.1e6, 12.5e3, t="2026-11-27T10:00:30+00:00")],
                        t="2026-11-27T10:00:30+00:00"))
    assert r["tracks"][0]["match"] == "channel"
    tr.update(_resp([], t="2026-11-27T10:05:00+00:00"))          # 4.5 min of silence closes it
    r = tr.update(_resp([_sig(0, "voice_fm", "fm_voice", 446.1e6, 12.5e3, t="2026-11-27T10:05:10+00:00")],
                        t="2026-11-27T10:05:10+00:00"))
    assert r["tracks"][0]["new"] and r["tracks"][0]["track_id"] == "T2"
    assert [t["open"] for t in tr.tracks()] == [False, True]


def test_artifacts_and_unknown_are_not_tracked():
    tr = EmitterTracker()
    s = _sig(0, "unknown", "unknown", 100e6)
    a = dict(_sig(1, "gsm", "gsm_bcch", 940e6), category="artifact")
    assert tr.update(_resp([s, a]))["tracks"] == []


def test_tracks_match_the_response_schema():
    import json
    from pathlib import Path
    import jsonschema
    from spectrum_intel.api import contract as K
    sch = json.loads((Path(K.schema_dir()) / "response.schema.json").read_text())["properties"]["tracks"]
    tr = EmitterTracker()
    tr.update(_resp([_sig(0, "drone", "ofdm_hop_15kHz", 5752.5e6, 4.4e6)], [_em([0], wrapped=7000.0)]))
    r = tr.update(_resp([_sig(0, "lte", "lte_dl", 1826.5e6, 20e6, {"earfcn": 1415, "pci": 101}),
                         _sig(1, "drone", "ofdm_hop_15kHz", 5752.5e6, 4.4e6)], [_em([1], wrapped=7100.0)]))
    jsonschema.validate(r["tracks"], sch)
    assert {t["match"] for t in r["tracks"]} == {"new", "fingerprint"}


def test_same_cell_new_network_attributes_is_reported():
    """Same EARFCN + PCI, another TAC / PLMN later: the fake-base-station indicator across blocks."""
    tr = EmitterTracker()
    ids = {"earfcn": 9235, "pci": 351, "mcc": "404", "mnc": "10", "tac": 2216, "cell_identity": 1047563}
    tr.update(_resp([_sig(0, "lte", "lte_dl", 760.5e6, 5e6, ids)]))
    r = tr.update(_resp([_sig(0, "lte", "lte_dl", 760.5e6, 5e6, dict(ids))]))
    assert r["tracks"][0]["changes"] == [] and r["tracks"][0]["n_changes"] == 0
    r = tr.update(_resp([_sig(0, "lte", "lte_dl", 760.5e6, 5e6, dict(ids, mnc="999", tac=30900))]))
    t = r["tracks"][0]
    assert t["track_id"] == "T1" and t["match"] == "identity"
    assert t["changes"] == [{"key": "mnc", "old": "10", "new": "999"}, {"key": "tac", "old": 2216, "new": 30900}]
    assert t["n_changes"] == 2
