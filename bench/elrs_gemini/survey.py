"""Bench 2026-12-09: ExpressLRS Gemini (two radios, the same packet on FHSS channel i and (i + N/2) mod N at once).
Per snapshot: every LoRa emission the rc_link detector reports (decoded or preamble-only), its ELRS channel, time,
IQ polarity, and the in-band power measured directly from the IQ over the burst; then simultaneous pairs whose
channels differ by N/2. Usage: survey.py OUT.jsonl FILES..."""
import json, sys
import numpy as np
from spectrum_intel.io import sigmf
from spectrum_intel.receivers.rc_link import detector as D


def band_power_db(x, fs, fc, f0, t0, t1, bw=812.5e3):
    n0, n1 = max(0, int(t0 * fs)), min(len(x), int(t1 * fs))
    s = x[n0:n1]
    if len(s) < 4096:
        return None
    F = np.fft.fftshift(np.fft.fft(s[: 1 << int(np.log2(len(s)))]))
    f = np.fft.fftshift(np.fft.fftfreq(len(F), 1 / fs)) + fc
    m = np.abs(f - f0) <= bw / 2
    return float(10 * np.log10(np.mean(np.abs(F[m]) ** 2) + 1e-30))


out = open(sys.argv[1], "a")
for path in sys.argv[2:]:
    cap = sigmf.load(path)
    x = np.asarray(cap.iq, np.complex64)
    rows = []
    for e in D.detect(x, cap.fs, cap.fc):
        f = e.features
        if f.get("modulation") != "lora" or not f.get("elrs_channel"):
            continue
        t0, t1 = e.start_us * 1e-6, (e.start_us + f.get("burst_us", 0)) * 1e-6
        rows.append(dict(t_us=round(e.start_us, 1), f_mhz=round(e.center_mhz, 4), sf=f.get("sf"), label=e.label,
                         dom=f["elrs_channel"][0], ch=f["elrs_channel"][1], inv=bool(f.get("iq_inverted")),
                         sfd=f.get("sfd_found"), decoded=bool(e.decoded),
                         cands=[c["payload_hex"] for c in f.get("elrs_ota_candidates") or []],
                         p_db=band_power_db(x, cap.fs, cap.fc, e.center_mhz * 1e6, t0, min(t1, t0 + 3e-3))))
    out.write(json.dumps(dict(file=path.split("/")[-1], emissions=rows)) + "\n")
    out.flush()
