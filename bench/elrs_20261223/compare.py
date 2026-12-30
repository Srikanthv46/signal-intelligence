"""Library output (lib_run.py jsonl) vs ground truth (gt_report.py -> gt_packets.jsonl), per folder (bench 2026-12-23).

    python compare.py gt_packets.jsonl lib.jsonl [--detail]

A ground-truth packet (Gemini copies merged: one packet, several channels) is
- detected when a library ExpressLRS / LoRa / FSK emission on one of its channels (+-0.6 MHz) covers its time
  (LoRa: GT time = SFD start, inside the emission; FSK: GT time = preamble start, within 100 us of the emission start);
- decoded when such an emission carries the same payload (crc_ok True, or crc_basis single / unverified);
- role right / wrong / unknown against the GT role (only GT packets with a definite role).
Library ExpressLRS emissions matching no GT packet are 'extra' (checked by hand: a GT miss or a false packet).
"""
import json
import sys
from collections import Counter, defaultdict

CH0 = 2400.4


def main():
    gt = [json.loads(l) for l in open(sys.argv[1])]
    lib = [json.loads(l) for l in open(sys.argv[2])]
    detail = "--detail" in sys.argv
    caps = {d["capture"]: d for d in lib if "path" in d}
    em = defaultdict(list)
    for d in lib:
        if "path" not in d:
            em[d["capture"]].append(d)
    gtc = defaultdict(list)
    for g in gt:
        if g["capture"] in caps:
            gtc[g["capture"]].append(g)
    res = defaultdict(Counter)
    times = defaultdict(list)
    for cap, info in caps.items():
        par = info["path"].split("/")[-3]
        fo = par.split("EXPRESSELRS_")[1].split("_Height")[0] + ("_G49" if "Gain49" in par else "")
        times[fo].append(info["s"])
        used = set()
        for g in sorted(gtc[cap], key=lambda g: g["t_us"]):
            if not g["verified"]:
                res[fo]["gt_unverified"] += 1
                continue
            res[fo]["gt"] += 1
            fsk = g["mode"] == "FSK"
            hits = []
            for i, e in enumerate(em[cap]):
                if not any(abs(e["f_mhz"] - (CH0 + c)) < 0.6 for c in g["channels"]):
                    continue
                ok = (abs(e["t0_us"] - g["t_us"]) < 100) if fsk else (e["t0_us"] - 50 <= g["t_us"] <= e["t1_us"] + 50)
                if ok:
                    hits.append(i)
            if not hits:
                res[fo]["missed"] += 1
                if detail:
                    print("MISS", cap, g["t_us"], g["channels"], g.get("role"), g.get("type"))
                continue
            used.update(hits)
            res[fo]["detected"] += 1
            dec = [em[cap][i] for i in hits if em[cap][i]["payload"] == g["payload"]]
            if dec:
                res[fo]["decoded"] += 1
                ro = next((e["role"] for e in dec if e["role"]), None)
                gr = g.get("role")
                if gr in ("control", "telemetry"):
                    res[fo]["gt_role_known"] += 1
                    k = "role_right" if ro == gr else ("role_unknown" if ro in (None, "unknown") else "role_wrong")
                    res[fo][k] += 1
                    if detail and k == "role_wrong":
                        print("WRONG ROLE", cap, g["t_us"], gr, ro, g.get("type"))
                    res[fo][f"gt_{gr}"] += 1
                    if ro == gr:
                        res[fo][f"right_{gr}"] += 1
            elif detail:
                wrong = [em[cap][i]["payload"] for i in hits if em[cap][i]["payload"]]
                print("UNDECODED" if not wrong else "WRONG PAYLOAD", cap, g["t_us"], g["channels"], wrong)
            if any(em[cap][i]["payload"] and em[cap][i]["payload"] != g["payload"] for i in hits):
                res[fo]["wrong_payload"] += 1
        gpay = {g.get("payload") for g in gtc[cap] if g.get("payload")}
        for i, e in enumerate(em[cap]):
            if i not in used and e["payload"] and e["payload"] in gpay:
                res[fo]["extra_copy"] += 1           # a copy (Gemini twin) of a GT packet the GT found on one channel
                continue
            if i not in used and ("elrs" in e["label"] or "lora" in e["label"]):
                res[fo]["extra"] += 1
                if detail:
                    print("EXTRA", cap, e["t0_us"], e["f_mhz"], e["label"], e["payload"])
    for fo in sorted(res):
        r = res[fo]
        print(f"{fo:14s} caps {len(times[fo]):3d}  s/blk {sum(times[fo]) / len(times[fo]):5.1f}  "
              f"gt {r['gt']:4d} det {r['detected']:4d} dec {r['decoded']:4d} miss {r['missed']:3d} "
              f"wrongpay {r['wrong_payload']:2d} extra {r['extra']:3d} | roles known {r['gt_role_known']:4d} "
              f"right {r['role_right']:4d} wrong {r['role_wrong']:3d} unk {r['role_unknown']:3d} "
              f"(ctl {r['right_control']}/{r['gt_control']}, tlm {r['right_telemetry']}/{r['gt_telemetry']})")


if __name__ == "__main__":
    main()
