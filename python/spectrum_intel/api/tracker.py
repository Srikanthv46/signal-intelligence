"""Follow transmitters across analysis blocks (one tuning over time, or a sweep).

    tracker = EmitterTracker()
    for resp in responses:                  # Engine.analyze / StreamAnalyzer results, in time order
        tracker.update(resp)                # adds resp["tracks"]
    tracker.tracks()                        # every track so far

A track is one transmitter followed over time. Each emission signal of a block is matched to an existing
track by, in order of strength:
1. **decoded identity**: a shared identity token of the same technology (ICAO address, MAC / BSSID, drone
   serial / UAS ID, LTE EARFCN + PCI, NR ARFCN + PCI, GSM ARFCN + BSIC, TETRA MCC + MNC + colour code + carrier,
   DMR colour code + carrier, CTCSS / DCS + carrier, the unit / link identities of `identity.derive`: RC transmitter
   IDs, ExpressLRS UID, BLE access address, ...);
2. **oscillator fingerprint** of its emitter (`emitters` stage): same technology and label, the same channel
   (or an overlapping hop set) and a carrier offset in ppm (or, for CP-OFDM, the carrier offset modulo the
   subcarrier spacing) within `z_max` sigma of the track's, the sigma including the slow drift of a crystal
   between blocks. A fingerprint mismatch on the same channel starts a new track: another radio;
3. **channel only**: same technology and label on the same channel, no identity or fingerprint on one side
   (`match: "channel"`, the weakest: two radios taking turns on one channel look the same).
Tracks unseen for `max_age_s` are closed. The tracker needs no IQ: it reads the response contract only.

**Changes:** a track matched again whose network attributes differ (`ATTR_KEYS`: PLMN MCC / MNC, LTE TAC and cell
identity, GSM BSIC, colour code) gets a `changes` entry (key, old, new) in that block: the same EARFCN + PCI with
another PLMN / TAC / cell identity is a fake base station (IMSI-catcher) indicator, or a network reconfiguration.
"""
from __future__ import annotations

import math
from datetime import datetime

# identity tokens: (technology prefix or None for any, identifier keys that must all be present, include the
# carrier?) -> a token; tokens of one technology that intersect mean the same transmitter
_ID_RULES = [
    (("icao",), False), (("serial",), False), (("uas_id",), False),
    (("bssids",), False), (("device_macs",), False),
    (("earfcn", "pci"), False), (("nr_arfcn", "pci"), False), (("arfcn", "bsic"), False),
    (("mcc", "mnc", "colour_code"), True), (("colour_code",), True),
    (("ctcss_hz",), True), (("dcs_code",), True),
    (("unit_ids",), False), (("link_ids",), False),
]
ATTR_KEYS = ("mcc", "mnc", "tac", "cell_identity", "bsic", "colour_code")
CHANNEL_TOL_HZ = 25e3          # carriers this close (or within half a bandwidth) are one channel
DRIFT_PPM_PER_S = 2e-3         # slow crystal drift between blocks (temperature): 0.12 ppm per minute
PPM_FLOOR = 0.1                # fingerprint sigma floor between blocks (AFC wander, Doppler)


def _utc(s: str | None) -> datetime | None:
    if not s:
        return None
    try:
        return datetime.fromisoformat(s.replace("Z", "+00:00"))
    except ValueError:
        return None


def _tokens(sig: dict) -> set[str]:
    ids = sig.get("identifiers") or {}
    cen = round(sig["frequency"]["center_hz"] / 1e3)
    out = set()
    for keys, with_carrier in _ID_RULES:
        if not all(ids.get(k) not in (None, [], "") for k in keys):
            continue
        vals = [ids[k] for k in keys]
        if len(keys) == 1 and isinstance(vals[0], list):       # MAC / BSSID lists: one token per address
            out.update(f"{keys[0]}={str(v).lower()}" for v in vals[0])
            continue
        tok = ",".join(f"{k}={str(v).lower()}" for k, v in zip(keys, vals))
        out.add(tok + (f",khz={cen}" if with_carrier else ""))
    return out


_SCOPE_RANK = {"unit": 0, "link": 1, "partial": 2, "configured": 3}
_ID_SCOPE_KEYS = (("unit_ids", "unit"), ("link_ids", "link"), ("partial_ids", "partial"),
                  ("configured_ids", "configured"))
# identifiers -> configured tokens "<technology>.<name>:<value>": operator / user set, reused between transmitters
_CONFIGURED = ((("earfcn", "pci"), "cell"), (("nr_arfcn", "pci"), "cell"), (("arfcn", "bsic"), "cell"),
               (("mcc", "mnc", "colour_code"), "network"), (("colour_code",), "colour_code"),
               (("ctcss_hz",), "ctcss_hz"), (("dcs_code",), "dcs_code"))


def _mac_scope(mac: str) -> str | None:
    """Unicast MAC -> unit (globally administered) or link (locally administered: random / per session)."""
    h = mac[:2].lower()
    if len(h) != 2 or any(c not in "0123456789abcdef" for c in h):
        return None
    b0 = int(h, 16)
    return None if b0 & 1 else ("link" if b0 & 2 else "unit")


def identity_tokens(sig: dict) -> list[dict]:
    """A response signal's identity tokens with their scope, strongest scope first, then by token:
    [{"token": "elrs.uid:3a44", "scope": "link"}, ...]. Tokens carry a protocol prefix, so two technologies never
    share one. Only "unit" and "link" tokens identify a transmitter or link; "partial" (too few bits) and
    "configured" (user / operator set) must not merge tracks on their own. DJI DroneID serials and Remote ID UAS
    IDs are excluded by design: nothing from a signal or address in `identifiers.identity_excluded` (a Remote ID /
    DroneID broadcaster; "*" = the whole signal). Same as C++ si::identity_tokens."""
    ids = sig.get("identifiers") or {}
    excl = {str(v).lower() for v in (ids.get("identity_excluded") or []) if isinstance(v, str)}
    if "*" in excl:
        return []
    out: dict[str, str] = {}

    def put(tok: str, scope: str):
        if tok not in out or _SCOPE_RANK[scope] < _SCOPE_RANK[out[tok]]:
            out[tok] = scope

    for key, prefix in (("bssids", "wifi.bssid"), ("device_macs", "wifi.mac")):
        for m in ids.get(key) or []:
            sc = _mac_scope(str(m))
            if sc and str(m).lower() not in excl:
                put(f"{prefix}:{str(m).lower()}", sc)
    icao = ids.get("icao")
    for a in (icao if isinstance(icao, list) else [icao] if icao else []):
        put(f"icao:{str(a).lower()}", "unit")
    for key, scope in _ID_SCOPE_KEYS:
        for t in ids.get(key) or []:
            put(str(t), scope)
    tech = sig.get("technology") or "unknown"
    for keys, name in _CONFIGURED:
        if all(ids.get(k) not in (None, [], "") for k in keys) and not any(isinstance(ids[k], (list, dict))
                                                                         for k in keys):
            put(f"{tech}.{name}:" + "/".join(str(ids[k]).lower() for k in keys), "configured")
    return [{"token": t, "scope": s} for t, s in sorted(out.items(), key=lambda kv: (_SCOPE_RANK[kv[1]], kv[0]))]


def _wrap(d: float, w: float) -> float:
    return (d + w / 2) % w - w / 2


class EmitterTracker:
    def __init__(self, max_age_s: float = 600.0, z_max: float = 3.0):
        self.max_age_s = max_age_s
        self.z_max = z_max
        self._tracks: list[dict] = []
        self._block = 0

    # ------------------------------------------------------------------ helpers
    def _fingerprints(self, resp: dict) -> dict:
        """signal id -> oscillator fingerprint of the emitter it belongs to (first one)."""
        out = {}
        for em in resp.get("emitters") or []:
            fp = em.get("fingerprint") or {}
            f = None
            if fp.get("carrier_ppm") is not None:
                f = {"ppm": fp["carrier_ppm"], "ppm_sigma": fp.get("carrier_ppm_sigma") or PPM_FLOOR}
            elif fp.get("cfo_wrapped_hz") is not None:
                f = {"cfo_wrapped_hz": fp["cfo_wrapped_hz"], "cfo_wrapped_sigma_hz": fp.get("cfo_wrapped_sigma_hz"),
                     "cfo_wrap_hz": fp["cfo_wrap_hz"], "ref_hz": (em.get("frequencies") or [0])[0] * 1e6}
            if f is None:
                continue
            f["frequencies_mhz"] = em.get("frequencies") or []
            for sid in em.get("signal_ids") or []:
                out.setdefault(sid, f)
        return out

    @staticmethod
    def _same_channel(tr: dict, sig: dict, fp: dict | None) -> bool:
        fq = sig["frequency"]
        tol = max(CHANNEL_TOL_HZ, 0.5 * (fq.get("bandwidth_hz") or 0))
        cand = [fq["center_hz"]] + [f * 1e6 for f in (fp or {}).get("frequencies_mhz", [])]
        return any(abs(c - t) <= tol for c in cand for t in tr["frequencies_hz"])

    def _fp_z(self, tr: dict, fp: dict, dt_s: float) -> float | None:
        """|difference| / sigma between the track's fingerprint and this block's; None if not comparable."""
        tf = tr.get("fingerprint")
        if not tf or not fp:
            return None
        drift = DRIFT_PPM_PER_S * max(dt_s, 0.0)
        if "ppm" in tf and "ppm" in fp:
            s = math.sqrt(tf["ppm_sigma"] ** 2 + fp["ppm_sigma"] ** 2 + PPM_FLOOR ** 2 + drift ** 2)
            return abs(fp["ppm"] - tf["ppm"]) / s
        if "cfo_wrapped_hz" in tf and "cfo_wrapped_hz" in fp and tf["cfo_wrap_hz"] == fp["cfo_wrap_hz"]:
            w = fp["cfo_wrap_hz"]
            f_hz = fp["ref_hz"] or tf["ref_hz"]
            s = math.sqrt((tf.get("cfo_wrapped_sigma_hz") or 0) ** 2 + (fp.get("cfo_wrapped_sigma_hz") or 0) ** 2
                          + ((PPM_FLOOR + drift) * f_hz * 1e-6) ** 2)
            if s >= w / 6:                                  # drift over the gap can wrap: not informative
                return None
            return abs(_wrap(fp["cfo_wrapped_hz"] - tf["cfo_wrapped_hz"], w)) / s
        return None

    # ------------------------------------------------------------------ API
    def update(self, resp: dict) -> dict:
        """Match the block's emission signals to tracks; adds resp["tracks"] (the tracks seen in this block)."""
        self._block += 1
        t_blk = _utc((resp.get("input") or {}).get("start_time_utc"))
        fps = self._fingerprints(resp)
        seen: dict[int, dict] = {}
        for sig in resp.get("signals") or []:
            if sig.get("category") != "emission" or sig.get("technology") in (None, "unknown"):
                continue
            tech, lab = sig["technology"], sig["label"]
            toks = _tokens(sig)
            fp = fps.get(sig["id"])
            s_sig = sig["time"].get("start_utc") or (resp.get("input") or {}).get("start_time_utc")
            t_sig = _utc(s_sig)
            best, how = None, None
            if toks:
                best = next((tr for tr in self._tracks if tr["open"] and tr["technology"] == tech
                             and tr["tokens"] & toks), None)
                how = "identity" if best else None
            if best is None:
                for tr in self._tracks:
                    if not (tr["open"] and tr["technology"] == tech and tr["label"] == lab
                            and self._same_channel(tr, sig, fp)):
                        continue
                    if toks and tr["tokens"] and not (tr["tokens"] & toks):
                        continue                                   # decoded identities differ: another radio
                    dt = (t_sig - tr["_last_t"]).total_seconds() if t_sig and tr["_last_t"] else 0.0
                    z = self._fp_z(tr, fp, dt)
                    if z is not None and z > self.z_max:
                        continue                                   # another oscillator on the same channel
                    best, how = tr, ("fingerprint" if z is not None else "channel")
                    break
            if best is None:
                best = {"track_id": f"T{len(self._tracks) + 1}", "technology": tech, "label": lab,
                        "tokens": set(), "frequencies_hz": [], "fingerprint": None, "first_block": self._block,
                        "first_seen_utc": None, "n_blocks": 0, "open": True, "_last_t": None, "_last_s": None,
                        "_last_block": 0, "attrs": {}, "n_changes": 0}
                self._tracks.append(best)
                how = "new"
            best["tokens"] |= toks
            ids = sig.get("identifiers") or {}
            changes = []
            for k in ATTR_KEYS:
                v = ids.get(k)
                if v in (None, "", []):
                    continue
                old = best["attrs"].get(k)
                if old is not None and old != v:
                    changes.append({"key": k, "old": old, "new": v})
                best["attrs"][k] = v
            best["n_changes"] += len(changes)
            c = sig["frequency"]["center_hz"]
            if all(abs(c - f) > CHANNEL_TOL_HZ for f in best["frequencies_hz"]):
                best["frequencies_hz"].append(c)
            if fp and (best["fingerprint"] is None or how == "new"):
                best["fingerprint"] = {k: v for k, v in fp.items() if k != "frequencies_mhz"}
            elif fp and "ppm" in fp and "ppm" in (best["fingerprint"] or {}):
                a, b = best["fingerprint"], fp                     # inverse-variance running mean
                wa, wb = 1 / a["ppm_sigma"] ** 2, 1 / b["ppm_sigma"] ** 2
                best["fingerprint"] = {"ppm": (wa * a["ppm"] + wb * b["ppm"]) / (wa + wb),
                                       "ppm_sigma": 1 / math.sqrt(wa + wb)}
            if best["_last_block"] != self._block:
                best["n_blocks"] += 1
                best["_last_block"] = self._block
            if best["first_seen_utc"] is None and t_sig:
                best["first_seen_utc"] = s_sig
            if t_sig:
                best["_last_t"], best["_last_s"] = t_sig, s_sig
            e = seen.setdefault(id(best), {"tr": best, "signal_ids": [], "match": how, "changes": []})
            e["signal_ids"].append(sig["id"])
            e["changes"] += changes
        # close tracks not seen for max_age_s
        if t_blk:
            for tr in self._tracks:
                if tr["open"] and tr["_last_t"] and (t_blk - tr["_last_t"]).total_seconds() > self.max_age_s:
                    tr["open"] = False
        resp["tracks"] = [dict(self._public(v["tr"]), signal_ids=v["signal_ids"], match=v["match"],
                               new=v["match"] == "new", changes=v["changes"]) for v in seen.values()]
        return resp

    @staticmethod
    def _public(tr: dict) -> dict:
        fp = tr["fingerprint"]
        return {"track_id": tr["track_id"], "technology": tr["technology"], "label": tr["label"],
                "identity": sorted(tr["tokens"]), "frequencies_hz": sorted(round(f) for f in tr["frequencies_hz"]),
                "fingerprint": None if fp is None else {k: (round(v, 4) if isinstance(v, float) else v)
                                                        for k, v in fp.items()},
                "first_block": tr["first_block"], "last_block": tr["_last_block"], "n_blocks": tr["n_blocks"],
                "first_seen_utc": tr["first_seen_utc"],
                "last_seen_utc": tr["_last_s"], "open": tr["open"], "n_changes": tr["n_changes"]}

    def tracks(self) -> list[dict]:
        return [self._public(t) for t in self._tracks]
