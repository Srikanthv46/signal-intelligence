"""WifiJudge: the cross-block drone vs regular Wi-Fi verdict per BSSID (api/wifi_judge.py)."""
from spectrum_intel.api import WifiJudge

AP = "60:60:1f:aa:bb:cc"


def _clue(kind, clue, effect="supports", strength="strong"):
    return {"kind": kind, "clue": clue, "effect": effect, "strength": strength}


def _resp(clues=(), drone_link=None, data=True, bssid=AP, dur=0.034):
    w = {"bssid": bssid, "ssid": "x", "clients": ["11:22:33:44:55:66"],
         "downlink": {"data_ppdus": 5 if data else 0}, "uplink": {"data_ppdus": 1 if data else 0},
         "assessment": {"clues": list(clues)}}
    if drone_link:
        w["drone_link"] = drone_link
    return {"input": {"duration_s": dur},
            "signals": [{"frequency": {"center_hz": 2.437e9}, "decode": {"fields": {"wifi_links": [w]}}}]}


BEH = _clue("behaviour", "one client, heavy steady downlink, small uplink")
BEH_VIDEO = _clue("behaviour", "one client, heavy steady downlink, small uplink, video payload")
IDENT = {"basis": "identity", "platform": "DJI", "source": "oui", "confidence": 0.8, "evidence": "DJI OUI"}


def _net(resp):
    (n,) = resp["wifi_networks"]
    return n


def test_identity_is_sticky_across_blocks():
    j = WifiJudge()
    j.update(_resp([_clue("identity", "DJI: oui")], drone_link=IDENT), t_s=0)
    n = _net(j.update(_resp(), t_s=1))                  # no identity in this block
    assert n["role"] == "drone link" and n["confidence"] == 0.8 and n["platform"] == "DJI"
    n = _net(j.update(_resp([_clue("counter", "AP up 3 days", "opposes")]), t_s=2))
    assert n["role"] == "drone link"                   # counter-evidence never overrules identity


def test_beacon_counter_in_an_earlier_block_clears_later_behaviour():
    j = WifiJudge()
    j.update(_resp([_clue("counter", "infrastructure maker Routerboard.com", "opposes")], data=False), t_s=0)
    n = _net(j.update(_resp([BEH_VIDEO]), t_s=0.1))
    assert n["role"] == "regular Wi-Fi" and n["basis"] == "counter-evidence" and n["confidence"] == 0.7


def test_behaviour_steps_up_when_steady():
    j = WifiJudge()
    confs = [_net(j.update(_resp([BEH]), t_s=t))["confidence"] for t in (0.0, 0.6, 1.2)]
    assert confs == [0.55, 0.55, 0.6]                   # 3 blocks over >= 1 s: steady
    assert _net(j.update(_resp([BEH_VIDEO]), t_s=1.8))["confidence"] == 0.7


def test_one_burst_among_many_data_blocks_is_not_steady():
    j = WifiJudge()
    for t in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
        j.update(_resp(), t_s=t)                        # data, no drone shape
    for t in (3.5, 4.0, 4.5):
        n = _net(j.update(_resp([BEH]), t_s=t))
    assert n["behaviour_blocks"] == 3 and n["data_blocks"] == 10 and n["confidence"] == 0.55


def test_weak_clues_and_latest_uptime():
    j = WifiJudge()
    up = _clue("context", "AP powered on 5 min ago", "supports", "weak")
    n = _net(j.update(_resp([BEH, up]), t_s=0))
    assert n["confidence"] == 0.6
    n = _net(j.update(_resp([BEH, _clue("counter", "WPS", "opposes", "weak")]), t_s=0.1))
    assert n["confidence"] == 0.55                      # +0.05 uptime -0.05 WPS
    # a later beacon says the AP has been up for 8 h: the uptime clue is replaced, not added
    n = _net(j.update(_resp([_clue("counter", "AP up 8.0 h", "opposes")]), t_s=0.2))
    assert n["role"] == "regular Wi-Fi"


def test_radio_clue_and_no_evidence():
    j = WifiJudge()
    n = _net(j.update(_resp([_clue("radio", "802.11 at a 5 MHz clock")]), t_s=0))
    assert n["role"] == "drone link-like" and n["basis"] == "radio" and n["confidence"] == 0.6
    n = _net(j.update(_resp(bssid="aa:bb:cc:00:00:01"), t_s=0))
    assert n["role"] == "no drone evidence" and n["confidence"] is None


def test_networks_age_out_and_time_from_durations():
    j = WifiJudge(max_age_s=1.0)
    j.update(_resp(dur=0.5))                            # t = 0
    j.update(_resp(bssid="aa:bb:cc:00:00:01", dur=0.5))  # t = 0.5
    j.update(_resp(bssid="aa:bb:cc:00:00:01", dur=0.5))  # t = 1.0
    j.update(_resp(bssid="aa:bb:cc:00:00:01", dur=0.5))  # t = 1.5: AP last seen 1.5 s ago -> dropped
    assert [n["bssid"] for n in j.networks()] == ["aa:bb:cc:00:00:01"]
