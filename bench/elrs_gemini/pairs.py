"""Bench 2026-12-09: simultaneous ExpressLRS LoRa pairs in survey.py output. A pair: same SF, starts within 2.5
symbols (a preamble-only start is +-1 symbol), channels i and (i + N/2) mod N of one domain. Prints each pair (stronger / weaker side, power, decode state)
and a summary: Gemini (a second radio) puts the weaker copy above OR below; a receiver spur mixing with the 40 MHz
reference would always sit at +40 MHz. Usage: pairs.py SURVEY.jsonl"""
import json, sys
N_CH = {"ISM2G4": 80, "FCC915": 40, "AU915": 20, "EU868": 13}
rows = [json.loads(l) for l in open(sys.argv[1])]
n_pairs = above = below = 0; lone = 0; same_payload = 0; both_dec = 0
for r in rows:
    em = r["emissions"]
    used = set()
    for i, a in enumerate(em):
        for j, b in enumerate(em):
            if j <= i or a["sf"] != b["sf"] or a["dom"] != b["dom"]:
                continue
            sym = 2 ** a["sf"] / 812.5e3 * 1e6
            n = N_CH.get(a["dom"], 0)
            if abs(a["t_us"] - b["t_us"]) > 2.5 * sym or not n or (a["ch"] - b["ch"]) % n != n // 2:
                continue
            used |= {i, j}
            n_pairs += 1
            s, w = (a, b) if (a["p_db"] or -1e9) >= (b["p_db"] or -1e9) else (b, a)
            above += w["f_mhz"] > s["f_mhz"]; below += w["f_mhz"] < s["f_mhz"]
            if a["cands"] and b["cands"]:
                both_dec += 1; same_payload += a["cands"][0] == b["cands"][0]
            print(f"{r['file'][:34]} t={a['t_us']:8.0f}us sf{a['sf']} strong ch{s['ch']:2d} {s['f_mhz']:.3f} {s['p_db']:.1f}dB "
                  f"{'dec' if s['cands'] else s['label'][:22]:22s} | weak ch{w['ch']:2d} {w['f_mhz']:.3f} {w['p_db']:.1f}dB "
                  f"{'dec' if w['cands'] else w['label'][:22]}")
    for k, e in enumerate(em):
        if k in used or e["sf"] < 7 or e["dom"] != "ISM2G4":
            continue
        tw = 2400.4 + (e["ch"] + 40) % 80
        if abs(tw - 2440.0) < 30.72 * 0.9:
            lone += 1
            print(f"  unpaired, twin ch{(e['ch'] + 40) % 80} {tw:.1f} MHz in band: {r['file'][:34]} t={e['t_us']:.0f} "
                  f"ch{e['ch']} {e['label'][:30]} {e['p_db']:.1f}dB")
print(f"\npairs {n_pairs}: weaker copy above {above}, below {below}; both FEC-clean {both_dec}, identical payload "
      f"{same_payload}; unpaired 2.4 GHz SF>=7 emissions whose twin is in band {lone}; snapshots {len(rows)}")
