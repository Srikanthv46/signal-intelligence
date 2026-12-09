"""Vectors for test_tracker.cpp: a sequence of responses through python EmitterTracker (identity across
channels, MAC lists, ppm and wrapped-CFO fingerprints, two radios on one channel, ageing, artifacts)."""
import copy, json, os, random
from spectrum_intel.api.tracker import EmitterTracker


def sig(i, tech, label, fc, bw, ids=None, t=None, cat="emission"):
    return {"id": i, "category": cat, "technology": tech, "label": label,
            "frequency": {"center_hz": fc, "bandwidth_hz": bw}, "time": {"start_utc": t}, "identifiers": ids or {}}


def em(sids, freqs, ppm=None, sp=0.02, wrapped=None, ws=150.0, wrap=15000.0):
    fp = {"carrier_ppm": ppm, "carrier_ppm_sigma": sp} if ppm is not None else \
         {"cfo_wrapped_hz": wrapped, "cfo_wrapped_sigma_hz": ws, "cfo_wrap_hz": wrap} if wrapped is not None else {}
    return {"emitter_id": "E", "signal_ids": sids, "frequencies": freqs, "fingerprint": fp}


def T(m, s=0):
    return f"2026-11-27T10:{m:02d}:{s:02d}+00:00"


seq = []
rng = random.Random(7)
for b in range(14):
    t = T(b // 2, (b % 2) * 30)
    sigs, ems = [], []
    sigs.append(sig(0, "lte", "lte_dl", 1826.5e6, 20e6, {"earfcn": 1415, "pci": 101, "mcc": "405", "mnc": "854",
                                                         "tac": 111 if b < 10 else 4242, "cell_identity": 3457585}, t))
    if b % 3 == 0:
        sigs.append(sig(1, "lte", "lte_dl", 1841.5e6, 10e6, {"earfcn": 1565, "pci": 110}, t))
    sigs.append(sig(2, "wifi", "wifi_ofdm", 2437e6 if b % 2 else 5180e6, 20e6,
                    {"bssids": ["AA:BB:CC:00:00:01"] + (["aa:bb:cc:00:00:02"] if b > 5 else [])}, t))
    # one drone hop link (ppm +1.20) and, from block 6, a second radio on the same channel (-2.4 ppm)
    sigs.append(sig(3, "drone", "ofdm_hop_15kHz", 5752.5e6, 4.4e6, None, t))
    ems.append(em([3], [5752.5, 5792.5], ppm=1.2 + rng.gauss(0, 0.02)))
    if b >= 6:
        sigs.append(sig(4, "drone", "ofdm_hop_15kHz", 5752.5e6, 4.4e6, None, t))
        ems.append(em([4], [5752.5], ppm=-2.4 + rng.gauss(0, 0.02)))
    # wrapped-CFO video link across the +-7.5 kHz edge
    sigs.append(sig(5, "drone", "ofdm_link_15kHz", 5770.5e6, 18e6, None, t))
    ems.append(em([5], [5770.5], wrapped=((7400 + rng.gauss(0, 150) + 7500) % 15000) - 7500))
    if b in (0, 1, 2) or b >= 12:                     # FM voice: silent for 5 min in between -> a new track
        sigs.append(sig(6, "voice_fm", "fm_voice", 446.1e6, 12.5e3, {"ctcss_hz": 67.0}, t))
    sigs.append(sig(7, "dmr", "dmr_bs", 860.8e6, 12.5e3, {"colour_code": 3}, None))
    sigs.append(sig(8, "unknown", "unknown", 100e6, 1e6, None, t))
    sigs.append(sig(9, "gsm", "gsm_bcch", 940e6, 200e3, {"arfcn": 11, "bsic": 47}, t, cat="artifact"))
    seq.append({"input": {"start_time_utc": t if b != 9 else None}, "signals": sigs, "emitters": ems})
# a long gap: everything closes
seq.append({"input": {"start_time_utc": "2026-11-27T11:30:00Z"}, "signals": [sig(0, "lte", "lte_dl", 1826.5e6, 20e6,
            {"earfcn": 1415, "pci": 101}, "2026-11-27T11:30:00Z")], "emitters": []})
tr = EmitterTracker(max_age_s=240.0)
out = []
for r in seq:
    o = tr.update(copy.deepcopy(r))
    out.append(o["tracks"])
here = os.path.dirname(os.path.abspath(__file__))
json.dump({"max_age_s": 240.0, "inputs": seq, "tracks": out, "final": tr.tracks()},
          open(os.path.join(here, "tracker_ref.json"), "w"), indent=0)
print(len(seq), "blocks,", len(tr.tracks()), "tracks")
