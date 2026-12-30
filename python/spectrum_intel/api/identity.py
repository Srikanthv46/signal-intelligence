"""Transmitter / link identity from decoded, integrity-checked fields (schema 1.8.0).

`derive(fields, decoder)` reads one signal's decode.fields and returns the identity values the decoders PROVE in
that block, grouped by scope (plus `implied_ids`: the partial tokens each link token implies, see implied_partials); response.signal() puts them in the signal's `identifiers` as `unit_ids`, `link_ids`,
`partial_ids` and `configured_ids`. `tracker.identity_tokens(signal)` turns a response signal into scoped tokens.

Scopes:
- unit: unique to one transmitter (ICAO address, public MAC / BSSID, BLE public address);
- link: chosen at binding / pairing or per connection, >= 16 bits, separates concurrent links and changes on re-pair
  (ELRS UID bytes 4-5, RC transmitter IDs, mLRS FrameSyncWord, BLE access address, BR/EDR LAP, locally administered
  Wi-Fi MAC, BLE random static address, IEEE 802.15.4 extended address of a node on the link);
- partial: a pairing value too short or not stable enough to be unique: different values prove different links,
  equal ones prove nothing (ELRS 6-bit and 8-bit CRC seeds, DJI O2 video and uplink ZC roots: the video root also
  changes with the video bandwidth mode of the same drone);
- configured: user / operator set and often left at the default (SiK NETID, MAVLink system ID, 802.15.4 PAN ID,
  FLRC sync word + CrcInit).
Only unit and link may merge or split tracks. Remote ID, DJI DroneID, ADS-L and FANET broadcasters give no token at
all (by design): a signal carrying Remote ID / DroneID / ADS-L / FANET fields gives `identity_excluded: ["*"]`; a Wi-Fi frame or BLE advert
carrying Remote ID excludes its transmitter's addresses (listed in `identity_excluded`); a BT5 ADV_EXT_IND without
AdvData gives no token (its Remote ID content may be in the AUX_ADV_IND).
Every value comes from a packet whose CRC / BCH / checksum passed in this block; see receivers/rc_link/README.md
("Identity") for the per-protocol evidence. Keep in sync with c++/src/api/identity.cpp.
"""
from __future__ import annotations

import re

SCOPES = ("unit", "link", "partial", "configured")
KEYS = {"unit": "unit_ids", "link": "link_ids", "partial": "partial_ids", "configured": "configured_ids"}

_HUBSAN_BIND = {"55201041", "aa201041"}
# "0x27", "0x27 (low 6 bits)", "0x27 (low 6 bits, unverified)", "0x27 (unverified)"
_ELRS_SEED = re.compile(r"^0x([0-9A-Fa-f]{2})(?: \((low 6 bits)?(?:, )?(unverified)?\))?$")
# OTA versions the receiver's CRC seed relation covers (elrs.parse: seed = (UID4 << 8 | UID5) ^ (version << 8))
_ELRS_OTA_VERSIONS = (3, 4)


def _hex(v) -> str | None:
    """A hex identifier as lower-case digits without 0x; ints become two digits (bytes)."""
    if isinstance(v, bool) or v is None:
        return None
    if isinstance(v, int):
        return f"{v:02x}" if v >= 0 else None
    s = str(v).strip().lower()
    if s.startswith("0x"):
        s = s[2:]
    return s if s and all(c in "0123456789abcdef:" for c in s) else None


def _list(v) -> list:
    return v if isinstance(v, list) else []


def _num(v) -> float:
    return v if isinstance(v, (int, float)) and not isinstance(v, bool) else 0


def _int(v) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def _ble_addr_scope(addr: str, random: bool) -> str | None:
    """Public -> unit; random static (two top bits 11) -> link (new on power cycle); private ones rotate -> none."""
    h = addr[:2].lower()
    if len(h) != 2 or any(c not in "0123456789abcdef" for c in h):
        return None
    if not random:
        return None if int(h, 16) & 1 else "unit"        # group bit set: not a valid public address
    return "link" if int(h, 16) >> 6 == 3 else None


EXCLUDED = "identity_excluded"
# signal-level fields of a Remote ID / DJI DroneID broadcaster
# signal-level fields of a broadcaster excluded by design: Remote ID, DJI DroneID, ADS-L, FANET
_BROADCAST_ID_KEYS = ("remote_id", "uas_id", "serial", "droneid_frame", "droneid_payload_state", "adsl", "fanet")
_MAC_KEYS = ("ta", "sa", "addr2", "addr2_ta", "bssid", "addr3")


def _remote_id_macs(f: dict) -> set[str]:
    """Addresses of the transmitters whose decoded frames / adverts carry Remote ID or DroneID: the Wi-Fi receivers'
    `remote_id_macs` (every frame), the kept `ppdus` and the BLE bursts."""
    out = {h for h in (_hex(v) for v in _list(f.get("remote_id_macs"))) if h}
    for p in _list(f.get("ppdus")):
        if not isinstance(p, dict):
            continue
        ms = p.get("macs") if isinstance(p.get("macs"), list) else [p.get("mac")]
        for m in ms:
            if isinstance(m, dict) and m.get("remote_id"):
                out.update(h for h in (_hex(m.get(k)) for k in _MAC_KEYS) if h)
    for b in _list(f.get("bursts")):
        d = b.get("decoded") if isinstance(b, dict) else None
        if isinstance(d, dict) and isinstance(d.get("ad"), dict) and d["ad"].get("remote_id"):
            h = _hex(d.get("adv_addr"))
            if h:
                out.add(h)
    return out


_UID_TOKEN = re.compile(r"^elrs\.uid:([0-9a-f]{2})([0-9a-f]{2})$")


IMPLIED = "implied_ids"


def _elrs_seeds(token: str, version: int) -> list[str]:
    """elrs.uid:<UID4><UID5> sent with OTA version v -> its CRC seed tokens: elrs.seed8:<UID4 ^ v> (OTA8) and the low 6
    bits elrs.seed6 (OTA4); bench 2026-12-08..23: uid 23f0, version 4 <-> seed8 27 / seed6 27."""
    m = _UID_TOKEN.match(token or "")
    if not m or version not in _ELRS_OTA_VERSIONS:
        return []
    x = int(m.group(1), 16) ^ version
    return sorted({f"elrs.seed8:{x & 0xFF:02x}", f"elrs.seed6:{x & 0x3F:02x}"})


def _elrs_version(f: dict) -> int | None:
    """The OTA version the signal's ExpressLRS packets were decoded with (SYNC / FSK), or None when unknown or mixed."""
    # filter before the set: 4.0 == 4 would otherwise collapse with an int (C++ ignores non-integers)
    vs = {d.get("ota_version") for d in (f.get("elrs_sync"), f.get("elrs_gfsk"))
          if isinstance(d, dict) and _int(d.get("ota_version"))}
    return vs.pop() if len(vs) == 1 else None


def implied_partials(signal: dict, token: str) -> list[str]:
    """Partial tokens a link / unit token of this response signal implies, sorted: what the same transmitter shows when
    a block or box decodes only the partial (identifiers.implied_ids). Only proven relations: an elrs.uid token implies
    the CRC seed of the OTA version its packets were decoded with; with no decoded version it implies nothing. Same as
    C++ si::implied_partials."""
    imp = ((signal or {}).get("identifiers") or {}).get(IMPLIED)
    v = imp.get(token) if isinstance(imp, dict) else None
    return sorted(x for x in v if isinstance(x, str)) if isinstance(v, list) else []


def derive(fields: dict, decoder: str | None) -> dict[str, list[str]]:
    """decode.fields of one signal -> {"unit_ids": [...], "link_ids": [...], ...}, only non-empty lists, sorted."""
    out: dict[str, set] = {s: set() for s in SCOPES}
    f = fields or {}
    if any(f.get(k) not in (None, "", [], {}) for k in _BROADCAST_ID_KEYS):
        return {EXCLUDED: ["*"]}
    excluded = _remote_id_macs(f)

    def add(scope, prefix, val):
        h = _hex(val)
        if h:
            out[scope].add(f"{prefix}:{h}")

    # ---- ExpressLRS: UID bytes 4-5 (binding phrase) from a CRC-verified SYNC, or the link's verified CRC seed
    es = f.get("elrs_sync")
    if isinstance(es, dict) and not es.get("binding") and es.get("uid4") is not None and es.get("uid5") is not None:
        add("link", "elrs.uid", f"{_hex(es['uid4'])}{_hex(es['uid5'])}")
    el = f.get("elrs_link")
    if isinstance(el, dict):
        if el.get("verified_by") and el.get("uid4") is not None and el.get("uid5") is not None:
            add("link", "elrs.uid", f"{_hex(el['uid4'])}{_hex(el['uid5'])}")
        # the seed's high byte = UID4 ^ OTA version. A verified link checks it over >= 3 packets; a single LoRa packet
        # ("unverified") gives it from its FEC-clean bits (the CRC is solved for the seed, so it checks nothing)
        m = _ELRS_SEED.match(str(el.get("crc_seed_uid4_xor_version") or ""))
        if m:
            if m.group(2):
                add("partial", "elrs.seed6", f"{int(m.group(1), 16) & 0x3F:02x}")
            else:
                add("partial", "elrs.seed8", m.group(1))
    eg = f.get("elrs_gfsk")
    if isinstance(eg, dict) and not eg.get("binding") and eg.get("uid4") is not None and eg.get("uid5") is not None:
        if _num(eg.get("sync_packets")) > 0:
            add("link", "elrs.uid", f"{_hex(eg['uid4'])}{_hex(eg['uid5'])}")
        # every decoded FSK packet passed the CRC with the seed bits of the sync word's UID4 (elrs.fsk2g4_decode)
        u, v = _hex(eg["uid4"]), eg.get("ota_version")
        if u and len(u) == 2 and _int(v):
            x = int(u, 16) ^ v
            if eg.get("ota") == "OTA8":
                add("partial", "elrs.seed8", f"{x & 0xFF:02x}")
            else:
                add("partial", "elrs.seed6", f"{x & 0x3F:02x}")
    # ---- RC transmitter IDs (CRC / checksum gated in the summaries)
    for key, prefix in (("frsky", "frsky.tx"), ("afhds2a", "afhds2a.tx"), ("radiolink", "radiolink.tx"),
                        ("cc2500_rc", "cc2500rc.tx"), ("pelikan", "pelikan.tx"), ("xn297", "bayang.tx")):
        d = f.get(key)
        if isinstance(d, dict):
            for v in _list(d.get("tx_ids")):
                add("link", prefix, v)
    a1 = f.get("afhds1")
    if isinstance(a1, dict) and _num(a1.get("crc_ok")) > 0:
        for v in _list(a1.get("tx_ids")):
            add("link", "afhds1.tx", v)
    hb = f.get("hubsan")
    if isinstance(hb, dict):
        for v in _list(hb.get("id_codes")):
            if _hex(v) not in _HUBSAN_BIND:
                add("link", "hubsan.id", v)
    ml = f.get("mlrs")
    if isinstance(ml, dict):
        for v in _list(ml.get("frame_sync_words")):
            add("link", "mlrs.sync", v)
    # ---- Bluetooth: LE connection access address, BR/EDR LAP (not the inquiry LAPs 9E8B00-9E8B3F)
    bc = f.get("ble_connection")
    if isinstance(bc, dict):
        for v in _list(bc.get("access_addresses")):
            add("link", "ble.aa", v)
    br = f.get("bredr")
    if isinstance(br, dict):
        for v in _list(br.get("laps")):
            h = _hex(v)
            if h and not (len(h) == 6 and h[:4] == "9e8b" and h[4:] < "40"):
                add("link", "bt.lap", h)
    if decoder == "rc_link":
        for b in _list(f.get("bursts")):
            d = b.get("decoded") if isinstance(b, dict) else None
            if not (isinstance(d, dict) and d.get("crc_ok") is True and isinstance(d.get("adv_addr"), str)):
                continue
            if _hex(d["adv_addr"]) in excluded:
                continue                                  # a Remote ID broadcaster: excluded by design
            if d.get("pdu_type") == 7 and not d.get("adv_data_hex"):
                continue                                  # ADV_EXT_IND: the AdvData (maybe Remote ID) is elsewhere
            sc = _ble_addr_scope(d["adv_addr"], bool(d.get("tx_addr_random")))
            if sc:
                add(sc, "ble.addr", d["adv_addr"])
    zb = f.get("ieee802154")
    if isinstance(zb, dict):
        for v in _list(zb.get("addresses")):
            h = _hex(v)
            if h and len(h) == 16:
                add("link", "802154.ext", h)          # src and dst are merged in the summary: a node of the link
        for v in _list(zb.get("pan_ids")):
            add("configured", "802154.pan", v)
    # ---- configured values
    sk = f.get("sik")
    if isinstance(sk, dict) and _num(sk.get("packets_radio_crc_ok")) > 0 and _int(sk.get("netid")):
        out["configured"].add(f"sik.netid:{sk['netid']}")
    mv = f.get("mavlink")
    if isinstance(mv, dict) and _int(mv.get("sysid")):
        out["configured"].add(f"mavlink.sysid:{mv['sysid']}")
    fl = f.get("flrc_link")
    if isinstance(fl, dict):
        for n in _list(fl.get("nodes")):
            if isinstance(n, dict) and _hex(n.get("sync_hex")):
                for ci in _list(n.get("crc_inits")):
                    if _hex(ci):
                        out["configured"].add(f"flrc.link:{_hex(n['sync_hex'])}/{_hex(ci)}")
    # ---- DJI OcuSync 2 (15 kHz): ZC roots chosen at pairing (bench 2026-12-05, 4 x Mini 2 SE)
    if decoder == "dji":
        for b in _list(f.get("bursts")):
            if not isinstance(b, dict):
                continue
            ft = b.get("features")
            lab, r = str(b.get("label") or ""), ft.get("zc_root") if isinstance(ft, dict) else None
            if not _int(r):
                continue
            if lab.startswith("video_") and not lab.startswith("video_o4"):
                out["partial"].add(f"dji.o2.video_root:{r}")
            elif lab == "uplink":
                out["partial"].add(f"dji.o2.uplink_root:{r}")
    res = {KEYS[s]: sorted(v) for s, v in out.items() if v}
    ver = _elrs_version(f)
    if ver is not None:
        imp = {t: _elrs_seeds(t, ver) for t in sorted(out["link"]) if _elrs_seeds(t, ver)}
        if imp:
            res[IMPLIED] = imp
    if excluded:
        res[EXCLUDED] = sorted(excluded)
    return res
