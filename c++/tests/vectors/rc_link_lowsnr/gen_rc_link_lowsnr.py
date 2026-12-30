#!/usr/bin/env python3
"""Synthetic reference for rc_link LoRa at low SNR (bench/lowsnr, 2026-12-23): weak packets the blind LoRa search
walks only with the low-SNR refinements (per-symbol peaks searched near the predicted bin, sync symbols judged only
when read confidently, an 8-symbol payload-end mean at low SNR).
  cap_2g4.cf32  7.68 MS/s at 2440 MHz, 2^17 samples: SF7 / 812.5 kHz at -11 dB and SF5 / 812.5 kHz at -5 dB
  cap_915.cf32  7.68 MS/s at 915 MHz, 2^17 samples: SF6 / 500 kHz at -9 dB and SF7 / 500 kHz at -11 dB
  af_slices.cf32  FlySky AFHDS 2A packets at 4 MS/s (+-300 kHz slices) at 3 / 1 / 0 dB: afhds2a.try_identify_soft
  cap_af.cf32   7.68 MS/s at 2440 MHz, 2^14 x 16 samples: three AFHDS 2A packets at 3 dB (no symbol rate measured:
                the soft path), rc_link detect() afhds2a emissions
  cap_pk.cf32   7.68 MS/s at 2440 MHz, 2^18 samples: three Pelikan packets at 5 dB (narrow-slice decode)
  cases.json    rc_link detect() LoRa emissions on each (python reference)

    nice -n 19 .venv/bin/python -I c++/tests/vectors/rc_link_lowsnr/gen_rc_link_lowsnr.py
"""
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
REPO = OUT.parents[3]
sys.path.insert(0, str(REPO / "python"))
import scipy.fft as sfft  # noqa: E402
from spectrum_intel.receivers.rc_link import afhds2a as A, detector as D, pelikan as PK, synth as S  # noqa: E402

FS, N = 7.68e6, 1 << 17
CAPS = {"cap_2g4": (2440e6, [(7, 812.5e3, -11.0, -1.9e6, 1500.0, False), (5, 812.5e3, -4.0, 1.6e6, 9000.0, True)]),
        "cap_915": (915e6, [(6, 500e3, -9.0, -1.2e6, 1200.0, False), (7, 500e3, -11.0, 1.5e6, 7000.0, True)])}


def capture(fc, pk, seed):
    rng = np.random.default_rng(seed)
    x = S.noise_capture(N, rng)
    bs = []
    for sf, bw, snr, df, t0, inv in pk:
        iq, _ = S.lora_packet(sf, bw, 12, n_payload=20, cfo_hz=7e3, clock_ppm=8, rng=rng, iq_invert=inv, fs=FS)
        bs.append(dict(iq=iq, f_hz=fc + df, t0_us=t0, bw_hz=bw))
    y, _ = S.embed(x, FS, fc, bs, [p[2] for p in pk])
    return y.astype(np.complex64)


def ems_json(em):
    out = []
    for e in em:
        f = e.features
        if f.get("modulation") != "lora":
            continue
        out.append({"label": e.label, "start_us": e.start_us, "end_us": e.end_us, "center_mhz": e.center_mhz,
                    "sf": f.get("sf"), "preamble_syms": f.get("preamble_syms"), "payload_syms": f.get("payload_syms"),
                    "sync_syms": f.get("sync_syms"), "iq_inverted": f.get("iq_inverted")})
    return out


if __name__ == "__main__":
    cases = {}
    for k, (name, (fc, pk)) in enumerate(CAPS.items()):
        y = capture(fc, pk, 300 + k)
        y.tofile(OUT / f"{name}.cf32")
        cases[name] = {"fs": FS, "fc": fc, "emissions": ems_json(D.detect(y, FS, fc))}
        print(name, [(e["label"], round(e["center_mhz"], 3), e["preamble_syms"], e["payload_syms"]) for e in cases[name]["emissions"]])
    # AFHDS 2A soft path
    parts, outs = [], []
    for k, lev in enumerate((3.0, 1.0, 0.0)):
        rng = np.random.default_rng(400 + k)
        x = S.noise_capture(1 << 17, rng)
        pay = bytes([0x58, 1, 2, 3, 4, 5, 6, 7, 8]) + bytes(rng.integers(0, 256, 29).tolist())
        iq = S.afhds2a_burst(pay, cfo_hz=8e3, rng=rng)[0]
        y, _ = S.embed(x, S.FS, 2440e6, [dict(t0_us=300, f_hz=2441e6, iq=iq, bw_hz=1.2e6)], lev)
        ya, oa, _ = D._slice(sfft.fft(y), S.FS, 1e6 + 8e3, A.SOFT_HALF_BW, 8 * A.RATE)
        w = ya[int(150e-6 * oa):int(1.9e-3 * oa)].astype(np.complex64)
        parts.append(w)
        outs.append({"n": len(w), "ofs": oa, "out": A.try_identify_soft(w, oa)})
    np.concatenate(parts).tofile(OUT / "af_slices.cf32")
    cases["af_slices"] = outs
    rng = np.random.default_rng(410)
    x = S.noise_capture(1 << 18, rng)
    bs = []
    for k, f in enumerate((2437.5e6, 2440.5e6, 2442.0e6)):
        pay = bytes([0x58, 0x11, 0x22, 0x33, 0x44, 5, 6, 7, 8]) + bytes(rng.integers(0, 256, 29).tolist())
        bs.append(dict(t0_us=1500 + 3850 * k, f_hz=f, iq=S.afhds2a_burst(pay, cfo_hz=8e3, fs=FS, rng=rng)[0], bw_hz=1.2e6))
    y, _ = S.embed(x, FS, 2440e6, bs, 3.0)
    y = y.astype(np.complex64)
    y.tofile(OUT / "cap_af.cf32")
    em = [e for e in D.detect(y, FS, 2440e6) if e.label.startswith("afhds2a")]
    cases["cap_af"] = {"fs": FS, "fc": 2440e6, "emissions": [
        {"label": e.label, "start_us": e.start_us, "end_us": e.end_us, "center_mhz": e.center_mhz, "decoded": e.decoded}
        for e in em]}
    print("af_slices", [(o["out"] or {}).get("protocol") for o in outs])
    print("cap_af", [(e.label, round(e.center_mhz, 3), (e.decoded or {}).get("crc_ok")) for e in em])
    rng = np.random.default_rng(420)
    x = S.noise_capture(1 << 18, rng)
    bs = []
    for k, f in enumerate((2437.5e6, 2440.5e6, 2442.0e6)):
        pk = PK.build_packet(bytes([1, 2, 3, 4]), [512, 600, 400, 700], hop=k, count=k)
        bs.append(dict(t0_us=1500 + 7980 * k, f_hz=f, iq=S.a7105_burst(PK.ID_CODE, pk, rate=250e3, cfo_hz=8e3, fs=FS,
                                                                      rng=rng)[0], bw_hz=0.9e6))
    y, _ = S.embed(x, FS, 2440e6, bs, 5.0)
    y = y.astype(np.complex64)
    y.tofile(OUT / "cap_pk.cf32")
    em = [e for e in D.detect(y, FS, 2440e6) if e.label == "pelikan"]
    cases["cap_pk"] = {"fs": FS, "fc": 2440e6, "emissions": [
        {"label": e.label, "start_us": e.start_us, "end_us": e.end_us, "center_mhz": e.center_mhz, "decoded": e.decoded}
        for e in em]}
    print("cap_pk", [(e.label, round(e.center_mhz, 3), round(e.start_us), round(e.end_us)) for e in em])
    (OUT / "cases.json").write_text(json.dumps(cases, indent=1, default=float))
