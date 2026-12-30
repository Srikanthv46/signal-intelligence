"""Wi-Fi OFDM preambles the full-band L-STF test misses (review 2026-12-23, WIFI_ON_MINI_PRO_4 boxes U1-U3).

* Half-band rescue: a narrowband signal under one half of the channel (there: a ~5 MHz hopping link at
  +3.4..+8.4 MHz, 5 dB under the Wi-Fi) pulls the full-band metric to ~0.70 < 0.75. Each 10 MHz half of
  the L-STF is periodic on its own, so the clean half still reaches ~1 and the PPDU is decoded.
* Edge channel: a channel 28 MHz off the centre of a 61.44 MSps capture loses 6.4 MHz (21 of 52
  subcarriers); MAX_MISSING_HZ = 6.5 MHz keeps it in the plan and its 6 Mbps frames pass FCS.
Run: cd python/tests/receivers && ../../../.venv/bin/python test_det_wifi_halfband.py
"""
from __future__ import annotations

import numpy as np
import scipy.signal as ss

from spectrum_intel.receivers.wifi import dsss_tx as D
from spectrum_intel.receivers.wifi import ofdm_rx as W
from spectrum_intel.receivers.wifi import ofdm_tx as TX
from spectrum_intel.receivers.wifi import payload as P

FS, FC = 20e6, 2437e6
CHAN = dict(name="2g6", ch=6, freq_hz=FC, offset_hz=0.0, usable_half_hz=10e6, partial=False)
MPDU = D.beacon("24:a3:f0:11:22:33", "HB-lab", 6, seq=7)


def _interferer(n, f0_hz, bw_hz, power, seed=1):
    """Band-limited noise (no 0.8 us periodicity) of bandwidth bw_hz at f0_hz, mean power `power`."""
    rng = np.random.default_rng(seed)
    w = rng.normal(size=n + 400) + 1j * rng.normal(size=n + 400)
    y = ss.lfilter(ss.firwin(201, bw_hz / 2, fs=FS), 1, w)[400:]
    y *= np.sqrt(power / np.mean(np.abs(y) ** 2))
    return (y * np.exp(2j * np.pi * f0_hz / FS * np.arange(n))).astype(np.complex64)


def _scene(with_wifi=True, sir_db=3.0, snr_db=25.0, seed=0):
    tx = TX.ppdu(MPDU, fmt="NON_HT", rate_mbps=6)
    n = len(tx) * 2 + 8000
    x = TX.scene([dict(samples=tx, f_hz=FC, t_s=2000 / FS, snr_db=snr_db)] if with_wifi else [],
                 n, FS, FC, seed=seed)
    # Wi-Fi power in the channel is 10^(snr/10) (noise = 1); the interferer sits sir_db below it.
    # Like the hopping link in the review capture it is on only around the PPDU (from 300 samples before
    # the preamble), so the capture's noise floor stays the thermal floor.
    y = _interferer(n, 5.9e6, 5e6, 10 ** ((snr_db - sir_db) / 10), seed=seed + 1)
    y[:1700] = 0
    y[2000 + len(tx):] = 0
    return x + y


def _run(x, **kw):
    return W.WifiDetector(FS, FC, channels=[CHAN], **kw).run(x)


def _fcs_ok(p):
    rx = p.extra["_rx"]
    return P.decode_nonht_payload(rx[0], p.lsig_rate_mbps, p.lsig_length, rx[1], rx[2])[1]


SEEDS = range(8)


def _ours(pk):
    return [p for p in pk if p.lsig_length == len(MPDU) + 4]


def test_full_band_misses_it():
    """At the former full-band threshold (0.75) the covered preamble is missed; the low-SNR threshold (0.4,
    2026-12-23) reaches some of them on the full band too, and the rescue the rest (next tests)."""
    assert sum(bool(_ours(_run(_scene(seed=s), half_band=False, stf_thresh=0.75, power_margin_db=4.0)))
               for s in SEEDS) == 0


def test_half_band_finds_every_preamble():
    """Detection: the clean half finds the L-STF in every seed. (Decoding L-SIG is a separate step:
    the signal under the other half also corrupts some L-SIG subcarriers, see the next test.)"""
    for s in SEEDS:
        det = W.WifiDetector(FS, FC, channels=[CHAN])
        x20 = det.baseband(_scene(seed=s), 0.0)
        P_, R_ = det.stf_metric(x20)
        M = np.abs(P_) / (R_ + 1e-20)
        st, en = det._runs(M > det.near_thresh)
        hits = [det._half_band_at(x20, a, b) for a, b in zip(st, en) if b - a >= det.min_plateau]
        assert any(h is not None and abs(h[0] - 1991) < 20 for h in hits), s


def test_half_band_rescues_and_decodes():
    n_ok = 0
    for s in SEEDS:
        pk = _ours(_run(_scene(seed=s)))
        assert len(pk) <= 1, s
        if pk:
            p = pk[0]
            assert p.fmt == "NON_HT" and p.lsig_rate_mbps == 6
            assert abs(p.cfo_khz) < 15, p.cfo_khz               # the +-5 MHz shift keeps the CFO (no 4-turn wrap)
            n_ok += bool(_fcs_ok(p))
    assert n_ok >= 6, n_ok                                       # measured 6/8 at SIR 3 dB (full band at 0.75: 0/8)


def test_interferer_alone_is_not_wifi():
    det = W.WifiDetector(FS, FC, channels=[CHAN])
    for seed in SEEDS:
        assert not det.run(_scene(with_wifi=False, seed=seed)), seed
    assert not det.rejects                                          # the rescue never adds undecodable bursts


def test_channel_at_the_capture_edge():
    fs, fc = 61.44e6, 2440e6
    plan = {c["name"] for c in W.channel_plan(fc, fs, 60e6)}
    assert "2g1" in plan and "2g13" not in plan                    # 6.4 MHz missing kept; 10.4 MHz not
    tx = TX.ppdu(MPDU, fmt="NON_HT", rate_mbps=6)
    x = TX.scene([dict(samples=tx, f_hz=2412e6, t_s=1e-4, snr_db=25)], int(len(tx) * 3.072 * 2), fs, fc)
    pk = [p for p in W.WifiDetector(fs, fc).run(x) if p.channel == "2g1"]
    assert len(pk) == 1 and _fcs_ok(pk[0]) and pk[0].extra["erased_subcarriers"] >= 20


if __name__ == "__main__":
    import time
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            t = time.perf_counter()
            fn()
            print(f"PASS {name}  ({time.perf_counter() - t:.1f} s)")
