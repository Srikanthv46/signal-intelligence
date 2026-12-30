"""Per-folder ground truth from gt.py (LoRa) + oracle decode, and fsk_gt2.py (FSK) (bench 2026-12-23).

    python gt_report.py gt_all.jsonl fsk_all.jsonl > gt_report.txt ; also writes gt_packets.jsonl (one line per
    verified/unverified ground-truth packet, Gemini copies merged)

Verification: the link's UID4 / UID5 are known from the FSK sync word (0xF0, 0x23 = UID5, UID4) and agree with every
LoRa folder's CRC-seed high byte (0x27 = UID4 ^ OTA version 4). So every FEC-clean packet verifies on its own:
CRC-14 / CRC-16 seed = 0x27F0 ^ nonce (SYNC: 0x27F0), i.e. the seed's high bits must be 0x27 and its low byte gives
the slot nonce N. Role (ExpressLRS tx_main / rx_main slot schedule): telemetry iff N % TlmDenom == 0 (TlmDenom from a
SYNC packet's newTlmRatio, else the air mode's default), else control. A packet is 'grid-consistent' when its nonce
matches its time on the capture's slot grid.
"""
import json
import sys
from collections import Counter, defaultdict

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import oracle  # noqa: E402
from spectrum_intel.receivers.rc_link import elrs as E  # noqa: E402

UID4, UID5, VER = 0x23, 0xF0, 4
SEED = ((UID4 << 8) | UID5) ^ (VER << 8)
DEFAULT_DENOM = {5: 128, 6: 64, 7: 32, 8: 16}
RATE_NAMES = {21: "2G4 50 Hz", 23: "2G4 100 Hz Full", 24: "2G4 150 Hz", 27: "2G4 250 Hz", 28: "2G4 333 Hz Full",
              29: "2G4 500 Hz", 30: "FLRC D250", 31: "FLRC D500", 32: "FLRC F500", 33: "FLRC F1000",
              34: "FSK DK250", 35: "FSK DK500", 36: "FSK K1000"}


def folder(cap):
    return cap.split("_2026")[0].replace("EXPRESSELRS_", "")


def verify(d):
    """Oracle decode -> (layout, payload, nonce or 'SYNC', sync fields) for the first layout whose CRC seed carries the
    link's UID, else None."""
    for r in d:
        if r["fec_err"]:
            continue
        bits = 16 if r["ota"] == "OTA8" else 14
        m = (1 << bits) - 1
        init = r.get("init")
        if init is None:
            continue
        if r["type"] == 2 and init == (SEED & m):
            return r, "SYNC"
        if (init ^ SEED) & m & ~0xFF == 0:
            return r, (init ^ SEED) & 0xFF
    return None


IV = {5: None, "FSK": 1000.0}
MODE_IV = {("FSK", "OTA4"): 1000.0, (5, "OTA4"): 2000.0, (5, "OTA8"): 3003.0, (6, "OTA4"): 4000.0,
           (7, "OTA4"): 6666.667, (7, "OTA8"): 10000.0, (8, "OTA4"): 20000.0}


def solve_roles(recs, iv):
    """Telemetry ratio of one capture from the slot schedule: for each TlmDenom hypothesis (1 = no telemetry, 2..128)
    the handset's packets (N % den != 0) must sit on one time grid t = phase + N x interval (+-40 us), and the
    receiver's (N % den == 0) are timed by the receiver (off that grid) or carry DATA / link statistics. Returns
    (den, score, n_hyp_tied, phase)."""
    v = [r for r in recs if isinstance(r.get("nonce"), int)]
    if not v:
        return None
    v.sort(key=lambda r: r["t_us"])
    n0 = v[0]["nonce"]
    N = []
    for r in v:
        dn = (r["nonce"] - n0) % 256
        N.append(n0 + (dn - 256 if dn > 200 else dn))
    best = []
    for den in (1, 2, 4, 8, 16, 32, 64, 128):
        ctrl = [den == 1 or n % den != 0 for n in N]
        res = [r["t_us"] - n * iv for r, n in zip(v, N)]
        cr = sorted(x for x, c in zip(res, ctrl) if c)
        if not cr:
            continue
        ph = cr[len(cr) // 2]
        # content: a type-0 OTA4 packet shaped like link statistics (LQ <= 100, SNR in range) whose channel bytes
        # differ from the capture's most common RC payload is the receiver's (bench: RC data fails the shape test)
        sc = 0
        for x, c, r in zip(res, ctrl, v):
            ls = r.get("ls_like", False)
            if c:
                sc += (abs(x - ph) < 40) and not ls
            else:
                sc += (abs(x - ph) >= 40) or r["type"] == 1 or ls
        best.append((sc, den, ph))
    top = max(b[0] for b in best)
    tied = [b for b in best if b[0] == top]
    return tied, len(v)


def main():
    lora = [json.loads(l) for l in open(sys.argv[1])]
    fsk = [json.loads(l) for l in open(sys.argv[2])] if len(sys.argv) > 2 else []
    per = defaultdict(list)
    for q in lora:
        if q["sf"] not in (5, 6, 7, 8):
            continue
        ds = oracle.decode(q["vals"], q["sf"])
        v = verify(ds)
        q["verified"] = v is not None
        if v:
            r, n = v
            q.update(ota=r["ota"], cw=r["cw"], payload=r["payload"], type=r["type"], nonce=n)
            p = bytes.fromhex(r["payload"])
            if n == "SYNC":
                q["sync"] = E.parse(p).get("sync")
        per[q["capture"]].append(q)
    for q in fsk:
        q["sf"] = "FSK"
        q["verified"] = bool(q.get("crc_hi_ok")) and q.get("fec_corrected", 9) <= 2
        if q["verified"]:
            q["nonce"] = "SYNC" if q.get("sync_pkt") else q["nonce"]
            if q.get("sync_pkt"):
                q["sync"] = q["sync_pkt"]
        q["sfd_us"] = q["t0_us"]
        per[q["capture"]].append(q)
    out = open("gt_packets.jsonl", "w")
    fold = defaultdict(Counter)
    fold_sf = defaultdict(Counter)
    fold_info = defaultdict(lambda: defaultdict(Counter))
    for cap, qs in sorted(per.items()):
        fo = folder(cap)
        # dominant air mode of the capture: SF (or FSK) of the verified packets
        sfc = Counter(q["sf"] for q in qs if q["verified"])
        if not sfc:
            fold[fo]["captures_without_verified"] += 1
            fold[fo]["captures"] += 1
            for q in qs:
                fold_sf[fo][f"unverified_sf{q['sf']}"] += 1
            continue
        sf = sfc.most_common(1)[0][0]
        fold[fo]["captures"] += 1
        syncs = [q for q in qs if q.get("nonce") == "SYNC" and q.get("sync")]
        den = None
        for s in syncs:
            den = E.tlm_denom(s["sync"]["tlm_ratio_code"])
            fold_info[fo]["sync_rate_enum"][s["sync"].get("rate_enum")] += 1
            fold_info[fo]["sync_tlm"][f"1:{den}" if den > 1 else "off"] += 1
        # merge Gemini copies (same nonce / same time): one packet, list of channels
        pk = {}
        for q in sorted(qs, key=lambda q: q["sfd_us"]):
            if not q["verified"]:
                key = ("u", q["ch"], round(q["sfd_us"] / 50))
            else:
                key = ("v", q["nonce"] if q["nonce"] != "SYNC" else f"S{round(q['sfd_us'] / 200)}")
            pk.setdefault(key, []).append(q)
        recs = []
        for key, grp in pk.items():
            q = max(grp, key=lambda g: g.get("pre_r", g.get("rho", 0)))
            rec = dict(capture=cap, folder=fo, mode=sf, t_us=q["sfd_us"], channels=sorted({g["ch"] for g in grp}),
                       verified=q["verified"], gemini=len({g["ch"] for g in grp}) > 1)
            if q["verified"]:
                n = q["nonce"]
                d = den or (128 if sf == "FSK" else DEFAULT_DENOM.get(sf))
                rec.update(nonce=n, type=q["type"], ota=q.get("ota", "OTA4"), payload=q["payload"],
                           role=("control" if n == "SYNC" else ("telemetry" if n % d == 0 else "control")),
                           denom=d, denom_from=("SYNC" if den else "default"))
                fold[fo]["verified"] += 1
                fold[fo][f"role_{rec['role']}"] += 1
                fold[fo][f"type{q['type']}"] += 1
                fold_info[fo]["ota"][rec["ota"]] += 1
                if q["sf"] != "FSK":
                    fold_info[fo]["cw"][q["cw"]] += 1
                    fold_info[fo]["iq_inv"][q["iq_inv"]] += 1
                    fold_info[fo]["ppm_by_role"][(rec["role"], round(q["ppm"]))] += 1
            else:
                fold[fo]["unverified"] += 1
                rec.update(sf=q["sf"], n_pre=q.get("n_pre"), pre_r=q.get("pre_r"), ppm=q.get("ppm"))
            fold_sf[fo][f"sf{q['sf']}"] += 1
            recs.append(rec)
        rc = Counter(r["payload"][2:12] for r in recs if r["verified"] and r["type"] == 0)
        top_rc = rc.most_common(1)[0][0] if rc else None
        for r in recs:
            if r["verified"] and r["type"] == 0 and r.get("ota") == "OTA4" and isinstance(r.get("nonce"), int):
                p = bytes.fromhex(r["payload"])
                r["ls_like"] = bool(E.link_stats_shaped(p))
        # telemetry ratio from the slot schedule (when no SYNC gave it)
        ota = Counter(r.get("ota") for r in recs if r["verified"]).most_common(1)[0][0]
        iv = MODE_IV.get((sf, ota))
        sol = solve_roles(recs, iv) if iv else None
        if sol:
            tied, nv = sol
            dens = [d for _, d, _ in tied]
            # the schedule fixes a role when every tied hypothesis gives it
            for r in recs:
                if not isinstance(r.get("nonce"), int):
                    continue
                ro = {("control" if (d == 1 or r["nonce"] % d) else "telemetry") for d in dens}
                if den:
                    ro = {"control" if r["nonce"] % den else "telemetry"}
                r["role"] = ro.pop() if len(ro) == 1 else "unknown"
                r["denoms"] = [den] if den else dens
            fold_info[fo]["denoms"][str([den] if den else dens)] += 1
        for r in recs:
            if r["verified"]:
                fold[fo][f"ROLE_{r['role']}"] += 1
            out.write(json.dumps(r) + "\n")
    for fo in sorted(fold):
        print(fo, dict(fold[fo]))
        print("   modes:", dict(fold_sf[fo]))
        for k, v in fold_info[fo].items():
            print("  ", k, dict(v))


if __name__ == "__main__":
    main()
