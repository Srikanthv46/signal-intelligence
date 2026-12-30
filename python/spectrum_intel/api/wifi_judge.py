"""Wi-Fi drone vs regular Wi-Fi across blocks: one running verdict per network (BSSID), PLAN W9.

    judge = WifiJudge()
    for resp in responses:              # Engine.analyze / StreamAnalyzer results, in time order
        judge.update(resp)              # adds resp["wifi_networks"] (the networks heard in this block)
    judge.networks()                    # every network so far

One block (34-105 ms) shows only a few frames of a network: its beacon (every 102 ms, so often missing), a burst
of its traffic. The Wi-Fi receiver gives each network's clues per block (receivers/wifi/clues.py, in
decode.fields.wifi_links[].assessment). This judge keeps them per BSSID and climbs the same ladder over everything
seen so far:
- identity seen in any block (Remote ID, drone app protocol, drone SSID / OUI) -> "drone link";
- else strong counter-evidence seen in any block (infrastructure maker, AP up >= 6 h, several SSIDs on one radio)
  -> "regular Wi-Fi": a beacon in one block clears the network for every later block;
- else the non-standard 802.11 clock (5 / 10 MHz) -> "drone link-like";
- else the drone traffic shape: "drone link-like" from one block (0.55, video payload 0.65), raised by
  BEHAVIOUR_STEP once it held in >= BEHAVIOUR_BLOCKS blocks over >= BEHAVIOUR_SPAN_S and in at least
  BEHAVIOUR_SHARE of the blocks where the network carried data (a steady link, not one burst); weak clues (AP
  powered on < 1 h, WPS) move it by 0.05 each, counted once;
- else "no drone evidence".
Networks unseen for max_age_s are dropped. The judge reads the response contract only (no IQ, no receiver
import), so it works on Python and C++ responses alike.
"""
from __future__ import annotations

from datetime import datetime

BEHAVIOUR_BLOCKS = 3          # blocks with the drone traffic shape before the cross-block step
BEHAVIOUR_SPAN_S = 1.0        # ... spread over at least this
BEHAVIOUR_SHARE = 0.5         # ... and in at least this share of the network's data-carrying blocks
BEHAVIOUR_STEP = 0.05         # confidence step for a steady shape
LIKE_MIN = 0.5
LIKE_MAX = 0.75               # a behaviour / radio verdict never reaches identity confidence


def _utc(s):
    if not s:
        return None
    try:
        return datetime.fromisoformat(s.replace("Z", "+00:00")).timestamp()
    except ValueError:
        return None


class WifiJudge:
    def __init__(self, max_age_s: float = 600.0):
        self.max_age_s = max_age_s
        self._net: dict[str, dict] = {}
        self._block = 0
        self._t = 0.0

    def _time(self, resp, t_s):
        inp = resp.get("input") or {}
        if t_s is not None:
            return float(t_s)
        t = _utc(inp.get("start_time_utc"))
        if t is not None:
            return t
        t = self._t                                   # files without a start time: blocks back to back
        self._t += float(inp.get("duration_s") or 0.0)
        return t

    def update(self, resp: dict, t_s: float | None = None) -> dict:
        """Add one block's Wi-Fi networks; returns resp with resp["wifi_networks"] (those heard in this block)."""
        self._block += 1
        t = self._time(resp, t_s)
        seen = []
        for sig in resp.get("signals") or []:
            f = ((sig.get("decode") or sig.get("decoded") or {}).get("fields")) or {}
            for w in f.get("wifi_links") or []:
                n = self._net.get(w["bssid"])
                if n is None:
                    n = self._net[w["bssid"]] = {
                        "bssid": w["bssid"], "first_s": t, "blocks": 0, "data_blocks": 0, "behaviour_t": [],
                        "clients": set(), "identity": None, "clues": {}, "frequency_hz": set()}
                n["last_s"] = t
                n["blocks"] += 1
                for k in ("ssid", "security", "phy", "ap_vendor", "ap_uptime_s"):
                    if w.get(k) is not None:
                        n[k] = w[k]
                n["clients"].update(w.get("clients") or [])
                n["frequency_hz"].add(round((sig.get("frequency") or {}).get("center_hz") or 0))
                if (w.get("downlink") or {}).get("data_ppdus") or (w.get("uplink") or {}).get("data_ppdus"):
                    n["data_blocks"] += 1
                a = w.get("assessment") or {}
                for c in a.get("clues") or []:
                    if c["kind"] == "behaviour":
                        n["behaviour_t"].append(t)
                        n["video"] = n.get("video") or "video payload" in c["clue"]
                        continue
                    if c["kind"] == "context" or (c["kind"] == "counter" and "AP up" in c["clue"]):
                        key = "uptime"                    # the latest beacon decides the uptime clue
                    else:
                        key = c["kind"] + ":" + c["clue"]
                    n["clues"][key] = c
                dl = w.get("drone_link") or {}
                if dl.get("basis") == "identity" and (n["identity"] is None or
                                                      (dl.get("confidence") or 0) > (n["identity"]["confidence"] or 0)):
                    n["identity"] = {k: dl.get(k) for k in ("platform", "source", "confidence", "evidence")}
                seen.append(w["bssid"])
        for b in [b for b, n in self._net.items() if t - n["last_s"] > self.max_age_s]:
            del self._net[b]
        resp["wifi_networks"] = [self._out(self._net[b]) for b in dict.fromkeys(seen)]
        return resp

    def _verdict(self, n: dict) -> dict:
        cl = list(n["clues"].values())
        strong_counter = [c for c in cl if c["effect"] == "opposes" and c["strength"] == "strong"]
        weak = sum(0.05 if c["effect"] == "supports" else -0.05 for c in cl if c["strength"] == "weak")
        if n["identity"]:
            return {"role": "drone link", "confidence": n["identity"]["confidence"], "basis": "identity",
                    "platform": n["identity"]["platform"], "evidence": n["identity"]["evidence"]}
        if strong_counter:
            return {"role": "regular Wi-Fi", "confidence": round(min(0.6 + 0.1 * len(strong_counter), 0.9), 2),
                    "basis": "counter-evidence", "evidence": "; ".join(c["clue"] for c in strong_counter)}
        if any(c["kind"] == "radio" for c in cl):
            return {"role": "drone link-like", "confidence": round(min(0.6 + max(weak, 0.0), LIKE_MAX), 2),
                    "basis": "radio", "evidence": next(c["clue"] for c in cl if c["kind"] == "radio")}
        bt = n["behaviour_t"]
        if bt:
            c = (0.65 if n.get("video") else 0.55) + weak
            steady = (len(bt) >= BEHAVIOUR_BLOCKS and bt[-1] - bt[0] >= BEHAVIOUR_SPAN_S
                      and len(bt) >= BEHAVIOUR_SHARE * max(n["data_blocks"], 1))
            if steady:
                c += BEHAVIOUR_STEP
            c = round(min(c, LIKE_MAX), 2)
            if c >= LIKE_MIN:
                return {"role": "drone link-like", "confidence": c, "basis": "behaviour",
                        "evidence": f"drone traffic shape in {len(bt)} of {n['data_blocks']} data blocks over "
                                    f"{bt[-1] - bt[0]:.1f} s" + (" (steady)" if steady else "")}
        return {"role": "no drone evidence", "confidence": None, "basis": None, "evidence": None}

    def _out(self, n: dict) -> dict:
        return {"bssid": n["bssid"], "ssid": n.get("ssid"), "security": n.get("security"), "phy": n.get("phy"),
                "ap_vendor": n.get("ap_vendor"), "ap_uptime_s": n.get("ap_uptime_s"),
                "clients": sorted(n["clients"]), "frequencies_hz": sorted(n["frequency_hz"]),
                "first_s": n["first_s"], "last_s": n["last_s"], "blocks": n["blocks"],
                "data_blocks": n["data_blocks"], "behaviour_blocks": len(n["behaviour_t"]),
                **self._verdict(n), "clues": list(n["clues"].values())}

    def networks(self) -> list[dict]:
        return [self._out(n) for n in self._net.values()]
