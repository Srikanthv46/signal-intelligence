"""Reference vectors for the low-SNR GSM BCCH receiver (c++/tests/unit/test_rx_gsm.cpp, bench 2026-12-23): a synthetic
GMSK C0 downlink (FCCH, SCH one TDMA frame later, normal bursts elsewhere) in band-limited noise at several in-band
SNRs; the Python receiver's weak FCCH search (find_fcch_cfo with FCCH_PUR_WEAK, burst-aligned start, refined CFO),
SCH training-sequence sync and the coherent SCH (least-squares channel + max-log BCJR) LLRs, Viterbi, CRC-10.

    .venv/bin/python c++/tests/vectors/gsm/gen_gsm_lowsnr.py   -> gsm_lowsnr.json next to this script
"""
import json
from pathlib import Path

import numpy as np

from spectrum_intel.receivers.gsm import sch as S, uplink as UL

cx = lambda a: [[float(v.real), float(v.imag)] for v in np.asarray(a).ravel()]   # noqa: E731


def crc10_par(b25):
    poly = 0b10101110101
    reg = list(b25) + [0] * 10
    for i in range(25):
        if reg[i]:
            for j in range(11):
                reg[i + j] ^= (poly >> (10 - j)) & 1
    return [r ^ 1 for r in reg[25:]]


def conv(u):
    s, out = 0, []
    for b in u:
        out += [int(v) for v in S._OUT[s, b]]
        s = S._NXT[s, b]
    return out


def c0(snr_db, seed, n_frames=7, f_fcch=1, cfo=2500.0):
    """GMSK C0: TS0 of frame f_fcch = FCCH, of f_fcch + 1 = SCH; other slots normal bursts (TSC 3); 220 kHz noise."""
    rng = np.random.default_rng(seed)
    info = [int(v) for v in rng.integers(0, 2, 25)]
    coded = conv(info + crc10_par(info) + [0, 0, 0, 0])
    sch = np.array([0, 0, 0] + coded[:39] + [int(v) for v in S.TS_SCH] + coded[39:] + [0, 0, 0], np.uint8)
    bits = []
    for f in range(n_frames):
        for ts in range(8):
            if ts == 0 and f == f_fcch:
                b = np.zeros(148, np.uint8)
            elif ts == 0 and f == f_fcch + 1:
                b = sch
            else:
                b = np.r_[np.zeros(3, np.uint8), rng.integers(0, 2, 58).astype(np.uint8), UL.TSC[3],
                          rng.integers(0, 2, 58).astype(np.uint8), np.zeros(3, np.uint8)]
            bits.append(np.r_[b, np.ones(9 if ts % 4 == 0 else 8, np.uint8)])
    s = UL.gmsk(np.concatenate(bits))
    n = np.arange(len(s))
    s = s * np.exp(2j * np.pi * (cfo * n / S.OFS + rng.uniform()))
    lead = 700
    y = np.r_[np.zeros(lead), s]
    nv = 1 / 10 ** (snr_db / 10) * S.OFS / 200e3
    y = y + np.sqrt(nv / 2) * (rng.standard_normal(len(y)) + 1j * rng.standard_normal(len(y)))
    Y = np.fft.fft(y)
    Y[np.abs(np.fft.fftfreq(len(y), 1 / S.OFS)) > 110e3] = 0
    y = np.fft.ifft(Y).astype(np.complex64)
    a = lead + 1250 * 4 * f_fcch - 1200                  # keep FCCH - 1200 .. SCH + 1200 samples (vector size)
    return y[a:a + 5000 + 600 + 2400], info


out = {"cases": []}
for k, (snr, seed) in enumerate([(12.0, 1), (3.0, 2), (0.0, 3), (-3.0, 4), (-8.0, 6)]):
    y, info = c0(snr, seed)
    c = {"snr_db": snr, "y": cx(y), "info": info}
    fc = S.find_fcch_cfo(y, 6.7e3, min_pur=S.FCCH_PUR_WEAK)
    if fc is not None:
        a0, f, pk = fc
        y2 = y * np.exp(-2j * np.pi * f * np.arange(len(y)) / S.OFS)
        sy = S.sch_sync(y2, a0 + 5000)
        c.update(fcch=[int(a0), f, pk], sync=[int(sy[0]), sy[1]])
        d = S.demod_sch_mlse(y2, a0 + 5000)
        if d is not None:
            bits = S.viterbi(d[0])
            ok = S.crc10_ok(bits[:25], bits[25:35])
            c.update(soft=d[0].tolist(), bits=[int(v) for v in bits], crc_ok=bool(ok))
    out["cases"].append(c)
    print(snr, c.get("fcch"), c.get("sync"), c.get("crc_ok"), c.get("bits", [None])[:25] == info if "bits" in c else None)
Path(__file__).with_name("gsm_lowsnr.json").write_text(json.dumps(out))
