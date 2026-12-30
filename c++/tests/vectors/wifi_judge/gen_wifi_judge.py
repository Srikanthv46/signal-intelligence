"""Vectors for test_wifi_judge.cpp: a sequence of responses through python WifiJudge (sticky identity, counter
evidence from an earlier beacon, uptime replaced by the latest beacon, steady behaviour step, a one-off burst,
the radio clue, weak clues, ageing, times from start_time_utc and from block durations)."""
import copy, json, os
from spectrum_intel.api.wifi_judge import WifiJudge


def clue(kind, text, effect="supports", strength="strong"):
    return {"kind": kind, "clue": text, "effect": effect, "strength": strength}


BEH = clue("behaviour", "one client, steady heavy downlink, small uplink")
BEHV = clue("behaviour", "one client, steady heavy downlink, small uplink, video payload")


def link(bssid, clues=(), data=True, ident=None, **kw):
    w = {"bssid": bssid, "ssid": kw.get("ssid"), "clients": kw.get("clients", ["02:00:00:00:00:%02x" % len(bssid)]),
         "downlink": {"data_ppdus": 7 if data else 0}, "uplink": {"data_ppdus": 1 if data else 0},
         "ap_vendor": kw.get("vendor"), "assessment": {"clues": list(clues)}}
    if kw.get("uptime") is not None:
        w["ap_uptime_s"] = kw["uptime"]
    if ident:
        w["drone_link"] = {"verdict": "drone link", "basis": "identity", "platform": ident[0], "source": "oui",
                           "confidence": ident[1], "evidence": ident[0] + " OUI"}
    return w


def resp(links_by_freq, t=None, dur=0.034, key="decode"):
    sigs = [{"id": i, "frequency": {"center_hz": f}, key: {"fields": {"wifi_links": ls}}}
            for i, (f, ls) in enumerate(links_by_freq)]
    inp = {"duration_s": dur}
    if t is not None:
        inp["start_time_utc"] = t
    return {"input": inp, "signals": sigs}


def T(s):
    return f"2026-12-21T09:00:{s:06.3f}+00:00"


DRONE, ROUTER, CAM, SPARK, BURST = "60:60:1f:00:00:01", "18:fd:74:00:00:02", "aa:bb:cc:00:00:03", \
    "60:60:1f:00:00:04", "aa:bb:cc:00:00:05"
seq = []
for b in range(12):
    t = b * 0.6
    ls = []
    ls.append(link(DRONE, [clue("identity", "DJI: DJI OUI")] if b == 2 else [BEHV], ident=("DJI", 0.75) if b == 2 else None,
                   uptime=300 + t if b % 4 == 0 else None))
    if b % 3 == 0:
        ls.append(link(ROUTER, [BEH] if b else [clue("counter", "access-point / fixed-wireless maker Routerboard.com",
                                                     "opposes")], data=b > 0, vendor="Routerboard.com"))
    up = clue("context", "AP powered on 5 min ago", "supports", "weak") if b < 6 else \
        clue("counter", "AP up 8.0 h (no drone battery lasts that long)", "opposes")
    ls.append(link(CAM, [BEH, up] + ([clue("counter", "WPS in the beacon (home router)", "opposes", "weak")]
                                     if b == 4 else []), ssid="cam"))
    ls.append(link(SPARK, [clue("radio", "802.11 at a 5 MHz clock (not a standard Wi-Fi width; DJI Spark / Mavic "
                                         "Air / Mini class)")] + ([up] if b < 3 else [])))
    ls.append(link(BURST, [BEH] if b >= 9 else []))
    seq.append(resp([(2437e6, ls[:2]), (2437.0004e6, ls[2:])], t=T(t), key="decode" if b % 2 else "decoded"))
# 2.4 s later the old networks age out (max_age_s 2.0); then blocks without a start time (back to back)
for b in range(4):
    seq.append(resp([(5745e6, [link("aa:bb:cc:00:00:09", [BEH])])], t=T(9.0 + b) if b < 2 else None, dur=1.5))

j = WifiJudge(max_age_s=2.0)
inputs, outs = [], []
for r in seq:
    inputs.append(copy.deepcopy(r))
    outs.append(j.update(r)["wifi_networks"])
ref = {"max_age_s": 2.0, "inputs": inputs, "wifi_networks": outs, "final": j.networks()}
here = os.path.dirname(os.path.abspath(__file__))
json.dump(ref, open(os.path.join(here, "wifi_judge_ref.json"), "w"), indent=1)
print({n["bssid"]: (n["role"], n["confidence"], n["basis"]) for n in outs[11]})
print(ref["final"])
