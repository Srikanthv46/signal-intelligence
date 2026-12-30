"""Wi-Fi drone vs regular Wi-Fi: the clues of one BSS in one block and the verdict ladder (PLAN W9).

A Wi-Fi drone is an access point that flies: nothing in 802.11 says "drone", so each BSS collects clues of four
kinds and the verdict climbs a ladder, strongest evidence first:

    identity   Remote ID, drone app protocol, Tello SDK, MAVLink, drone SSID / OUI     -> "drone link" (its confidence)
    radio      802.11 at a non-standard clock (5 / 10 MHz: DJI Spark / Mavic Air)    -> "drone link-like" 0.6
    behaviour  one client, steady heavy downlink, small uplink                        -> "drone link-like" 0.55-0.65
    context    AP powered on < 1 h (weak support) ...
    counter    infrastructure maker, AP up >= 6 h, several SSIDs on one radio, WPS     -> "regular Wi-Fi"

Identity is never overruled by counter-evidence (a DJI OUI on an AP that has been up for days is still a DJI
device). Without identity, a strong counter clue makes the BSS "regular Wi-Fi"; weak clues move a behaviour
verdict by 0.05 each. Measured on the testdata networks (2026-12-21, 36 BSS profiles, 20 inputs):
- AP uptime (beacon TSF): drones 3 min (HS720E), 11 min (Mavic Air); regular APs 17 min (one router just
  rebooted), else 3.5 h to 39 days -> < 1 h only weak support, >= 6 h strong counter (no drone battery lasts that);
- AP maker: drones DJI, Parrot, Bilian (module); regular TP-Link, MikroTik (Routerboard), Cambium, ZTE, TeraNXT,
  Ubiquiti (vendor element). The behaviour rule alone called a MikroTik point-to-point link (Routerboard
  18:fd:74, LIVE_DJI_O4PLUS_MINI5PRO_5770MHz) a drone video link: the maker clue removes it;
- several SSIDs from one radio (BSSIDs equal but for the first octet): Ubiquiti x3 (CDRF HS110G background), a
  home AP x2 (LIVE_ISM_2452MHz); never on a drone;
- WPS vendor element: home routers (ZTE, TP-Link), no drone -> weak counter.
"""
from __future__ import annotations

import re

UPTIME_RECENT_S = 3600.0          # AP powered on less than this: weak support (drones 3-11 min; one router 17 min)
UPTIME_LONG_S = 6 * 3600.0        # AP up at least this: strong counter (no drone battery lasts hours)
WEAK_STEP = 0.05                  # each weak clue moves a behaviour-only confidence by this
RADIO_CONF = 0.6                  # non-standard 802.11 clock without identity (MikroTik / Ubiquiti also offer 5/10 MHz)
LIKE_MIN = 0.5                    # below: no drone claim

# makers of access points, routers and fixed-wireless gear (IEEE registry names); a BSS of theirs is infrastructure
# unless its own identity says otherwise
INFRA_VENDORS = (
    r"routerboard", r"mikrotik", r"ubiquiti", r"cambium", r"cisco", r"meraki", r"aruba", r"hewlett packard enterprise",
    r"ruckus", r"juniper", r"mist systems", r"extreme networks", r"fortinet", r"tp-link", r"netgear", r"d-link",
    r"tenda", r"huawei", r"zte", r"sagemcom", r"arcadyan", r"teranxt", r"shanghai infinity", r"technicolor",
    r"askey", r"sercomm", r"zyxel", r"linksys", r"mercusys", r"commscope", r"airspan", r"siklu", r"mimosa",
)


def infra_maker(name: str | None) -> str | None:
    """The infrastructure maker a vendor name belongs to, or None."""
    if not name:
        return None
    n = name.lower()
    return name if any(re.search(p, n) for p in INFRA_VENDORS) else None


def multi_ssid(beacon_ssids: dict) -> set:
    """BSSIDs that share a radio with another BSSID of a different SSID (equal but for the first octet, the
    locally-administered variants an AP gives its extra SSIDs). beacon_ssids: {bssid: ssid}."""
    by_tail = {}
    for b, s in beacon_ssids.items():
        if b and s is not None:
            by_tail.setdefault(b[3:].lower(), []).append((b, s))
    out = set()
    for grp in by_tail.values():
        if len({s for _, s in grp}) >= 2:
            out.update(b for b, _ in grp)
    return out


def _clue(kind, clue, effect, strength):
    return {"kind": kind, "clue": clue, "effect": effect, "strength": strength}


def clues(row: dict, drone: list, beh: dict, behaviour_match: bool, radio: dict | None = None,
          multi: bool = False) -> list[dict]:
    """Every clue of one BSS profile (field.links row) in this block."""
    out = []
    for d in drone:
        out.append(_clue("identity", f"{d.get('platform')}: {d.get('evidence') or d.get('source')}", "supports",
                         "strong"))
    if radio and radio.get("clock_mhz") not in (None, 20, 40, 80, 160):
        out.append(_clue("radio", f"802.11 at a {radio['clock_mhz']:g} MHz clock (not a standard Wi-Fi width; "
                                  "DJI Spark / Mavic Air / Mini class)", "supports", "strong"))
    if behaviour_match:
        out.append(_clue("behaviour", "one client, steady heavy downlink, small uplink"
                         + (", video payload" if beh.get("video_payload") else ""), "supports", "strong"))
    up = row.get("ap_uptime_s")
    if up is not None:
        if up < UPTIME_RECENT_S:
            out.append(_clue("context", f"AP powered on {up / 60:.0f} min ago", "supports", "weak"))
        elif up >= UPTIME_LONG_S:
            out.append(_clue("counter", f"AP up {up / 3600:.1f} h (no drone battery lasts that long)", "opposes",
                             "strong"))
    for name in (row.get("ap_vendor"), *row.get("beacon_vendor_elements", ())):
        m = infra_maker(name)
        if m:
            out.append(_clue("counter", f"access-point / fixed-wireless maker {m}", "opposes", "strong"))
            break
    if multi:
        out.append(_clue("counter", "several SSIDs from one radio (home / enterprise AP)", "opposes", "strong"))
    if row.get("wps"):
        out.append(_clue("counter", "WPS in the beacon (home router)", "opposes", "weak"))
    return out


def assess(row: dict, drone: list, beh: dict, behaviour_match: bool, radio: dict | None = None,
           multi: bool = False) -> dict:
    """The verdict ladder (module docstring) -> {role, confidence, basis, clues}."""
    cl = clues(row, drone, beh, behaviour_match, radio, multi)
    strong_counter = [c for c in cl if c["effect"] == "opposes" and c["strength"] == "strong"]
    weak = sum(WEAK_STEP if c["effect"] == "supports" else -WEAK_STEP for c in cl if c["strength"] == "weak")
    if drone:
        best = max(drone, key=lambda x: x.get("confidence", 0))
        return {"role": "drone link", "confidence": best.get("confidence"), "basis": "identity", "clues": cl}
    if strong_counter:
        return {"role": "regular Wi-Fi", "confidence": round(min(0.6 + 0.1 * len(strong_counter), 0.9), 2),
                "basis": "counter-evidence", "clues": cl}
    if any(c["kind"] == "radio" for c in cl):
        return {"role": "drone link-like", "confidence": round(RADIO_CONF + max(weak, 0.0), 2), "basis": "radio",
                "clues": cl}
    if behaviour_match:
        c = round((0.65 if beh.get("video_payload") else 0.55) + weak, 2)
        if c >= LIKE_MIN:
            return {"role": "drone link-like", "confidence": c, "basis": "behaviour", "clues": cl}
    return {"role": "no drone evidence", "confidence": None, "basis": None, "clues": cl}
