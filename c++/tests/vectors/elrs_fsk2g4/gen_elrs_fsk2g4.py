#!/usr/bin/env python3
"""Synthetic reference for the 2026-12-23 ExpressLRS work (bench/elrs_20261223): the 2.4 GHz FSK layout
(rc_link/elrs fec_encode / lr11xx_whitening / fsk2g4_decode, detector _elrs_fsk_guided / _elrs_fsk_link), the soft
long-interleaved LoRa decode (lora_phy.decode_li_soft) and the LoRa slot-timing roles (detector._elrs_timing_roles).

    nice -n 19 .venv/bin/python -I c++/tests/vectors/elrs_fsk2g4/gen_elrs_fsk2g4.py
"""
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[3] / "python"))
from spectrum_intel.receivers.rc_link import detector as D, elrs as E, lora_phy as P, synth as S   # noqa: E402

UID = bytes([0x11, 0x22, 0x5C, 0x23, 0x7E, 0xF0])
rng = np.random.default_rng(23)
ref = {}
ref["whitening"] = E.lr11xx_whitening(112).tolist()
ref["fec"] = []
for _ in range(6):
    p = bytes(rng.integers(0, 256, 8).tolist())
    ref["fec"].append(dict(hex=p.hex(), out=E.fec_encode(p).hex(), bits=E.fsk2g4_air_bits(UID, p).tolist()))


def fsk_iq(bits, fs, rate=300e3, dev=100e3, lead=40, tail=40):
    n = int(len(bits) * fs / rate)
    k = np.minimum((np.arange(n) * rate / fs).astype(int), len(bits) - 1)
    f = np.where(np.asarray(bits)[k] > 0, dev, -dev)
    ph = np.cumsum(2 * np.pi * f / fs)
    return np.r_[np.zeros(lead), np.exp(1j * ph), np.zeros(tail)].astype(np.complex64)


# single bursts at 8 samples per bit: decode blind and guided, clean / noisy / noise only
ofs = 2.4e6
segs, ref["decode"] = [], []
for k, (snr, typ) in enumerate([(30, 0), (10, 0), (6, 1), (30, 2), (None, 0)]):
    if typ == 2:
        p = E.build_sync(7, 33, 35, 2, UID)
    else:
        p = E.build_packet(bytes([0x00, 0x82, 0xDA, 0x23, 0x80, 0x12]) if typ == 0 else bytes([0x05, 1, 2, 3, 4, 5]),
                           typ, UID, 77 + k)
    y = fsk_iq(E.fsk2g4_air_bits(UID, p), ofs) if snr is not None else np.zeros(1400, np.complex64)
    sig = 1.0 if snr is None else 10 ** (-snr / 20)
    y = (y + (rng.standard_normal(len(y)) + 1j * rng.standard_normal(len(y))) * sig / np.sqrt(2)).astype(np.complex64)
    ref["decode"].append(dict(offset=sum(len(s) for s in segs), n=len(y), blind=E.fsk2g4_decode(y, ofs),
                              guided=E.fsk2g4_decode(y, ofs, uid45=(UID[4], UID[5]))))
    segs.append(y)
np.concatenate(segs).astype(np.complex64).tofile(OUT / "bursts.cf32")

# soft LI decode: an SF7 OTA4 4/8 packet's symbols as soft metrics, clean and with errors
ref["soft_li"] = []
for k, flip in enumerate((0, 3, 8)):
    p = E.build_packet(bytes([0x00, 0x02, 0xD8, 0x1F, 0x80, 0x12]), 0, UID, 40 + k)
    sy = S.lora_li_symbols(p, 7, 8)
    M = rng.exponential(1.0, (len(sy), 128)).astype(np.float32)
    for i, v in enumerate(sy):
        M[i, v] += 30.0
    for i in rng.choice(len(sy), flip, replace=False):
        M[i, rng.integers(0, 128)] += 60.0
    d = P.decode_li_soft(M, 7, 8, 8)
    ref["soft_li"].append(dict(metrics=M.tolist(), out=dict(payload=d["payload"].hex(), flips=d["soft_flips"],
                                                           margin=d["soft_margin"]), truth=p.hex()))

# FSK link block (7.68 MSps, fc 2440 MHz): 7 packets on the 1 ms grid, nonces 101-107; even slots: link statistics
# (receiver) and RC data; one packet beside a wideband burst; one Gemini copy
fs, fc = 7.68e6, 2440e6
x = S.noise_capture(1 << 16, rng)
x = np.tile(x, 1)
n_blk = 1 << 16 * 1
x = S.noise_capture(int(9.5e-3 * fs), rng)
bursts = []
chans = [38, 41, 40, 37, 42, 39, 41]
for k in range(7):
    n = 101 + k
    if n % 2 == 0 and k % 4 == 1:
        body, typ = bytes([0x00, 0xBD, 0xC0, 0xE4, 0x00, 0x00]), 0          # link statistics
    else:
        body, typ = bytes([0x00, 0x02, 0xF8, 0x2A, 0x80, 0x10 + k]), 0
    p = E.build_packet(body, typ, UID, n)
    iq = fsk_iq(E.fsk2g4_air_bits(UID, p), fs)
    f = 2400.4e6 + chans[k] * 1e6 + 7e-6 * 2440e6
    bursts.append(dict(t0_us=500 + k * 1000.0 + (-10.0 if n % 2 == 0 else 0.0), f_hz=f, iq=iq, bw_hz=600e3))
    if k == 3:
        bursts.append(dict(t0_us=500 + k * 1000.0, f_hz=f - 2e6, iq=iq, bw_hz=600e3))   # off-raster copy (ignored)
y, _ = S.embed(x, fs, fc, bursts, [14, 12, 10, 14, 9, 14, 12, 14])
y = y.astype(np.complex64)
y.tofile(OUT / "capture_fsk.cf32")
em = D.detect(y, fs, fc)
keep = [e for e in em if e.label.startswith("elrs_gfsk")]
ref["capture_fsk"] = dict(fs=fs, fc=fc, n=len(keep), labels=[e.label for e in keep],
                          start_us=[round(e.start_us, 1) for e in keep],
                          decoded=[e.decoded for e in keep])
print("fsk", [(e.label, round(e.start_us), (e.decoded or {}).get("nonce"), (e.decoded or {}).get("role"))
              for e in keep])

# LoRa 150 Hz block: handset packets on the slot grid (odd nonces), receiver packets 230 us early (even nonces, one
# OTA4 type-0 RC-shaped reading that only the timing settles), TLM 1:2
fs, fc = 7.68e6, 2440e6
x = S.noise_capture(1 << 18, rng)
band, sf, bw, cr_den, pre, pl, hop, ival = D.ELRS_LORA["2g4_150hz"]
ival = 1e6 / 150
bursts = []
plan = [(41, 0, bytes([0x00, 0x02, 0xD8, 0x1F, 0x80, 0x00])), (42, 1, bytes([0x05, 0, 0, 0, 0, 0])),
        (43, 0, bytes([0x00, 0x02, 0xD8, 0x1F, 0x80, 0x00])), (44, 0, bytes([0x00, 0x02, 0xD8, 0x1F, 0x80, 0x01])),
        (45, 0, bytes([0x00, 0x02, 0xD8, 0x1F, 0x80, 0x00]))]
for k, (n, typ, body) in enumerate(plan):
    p = E.build_packet(body, typ, UID, n)
    iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=S.lora_li_symbols(p, sf, cr_den), sync_word=0x12,
                          iq_invert=True, cfo_hz=7e-6 * 2440e6, fs=fs, rng=rng)
    f = 2440.4e6 + (k % 3 - 1) * 1e6
    bursts.append(dict(t0_us=1000 + k * ival - (230.0 if n % 2 == 0 else 0.0), f_hz=f, iq=iq, bw_hz=bw))
y, _ = S.embed(x, fs, fc, bursts, 12)
y = y.astype(np.complex64)
y.tofile(OUT / "capture_lora.cf32")
em = D.detect(y, fs, fc)
keep = [e for e in em if (e.decoded or {}).get("protocol") == "ExpressLRS"]
ref["capture_lora"] = dict(fs=fs, fc=fc, n=len(keep), decoded=[e.decoded for e in keep],
                           start_us=[round(e.start_us, 1) for e in keep])
print("lora", [(round(e.start_us), e.decoded.get("nonce_offset"), e.decoded.get("role"), e.decoded.get("role_certainty"))
               for e in keep])
(OUT / "cases.json").write_text(json.dumps(ref, default=str))
