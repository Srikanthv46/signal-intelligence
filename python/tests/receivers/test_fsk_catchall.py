"""Catch-all for unknown FSK control / telemetry links (2026-12-19, after the Pelikan miss): a link with no decoder is
named by what is measured (rate class, deviation, packet interval) plus a published sync word / ID code when one is
found ("-like"). Synthetic A7105 links without a decoder: Height (0x25A53C45), WFLY2 bind (0x50FFFFFE, 500 kb/s:
no false AFHDS 2A claim) and a Kyosho Hype bind train (0xAF00FF00, 0.83 ms every 1.42 ms on one channel: the noise
floor must not be taken from the other packets). Also the two fixes underneath: the symbol-rate estimate of a packet
that sits mostly on one tone (median split -> tone-midpoint retry) and the 32-bit ID-code search in fsk_frame."""
import numpy as np

from spectrum_intel.receivers.rc_link import detector as D, fsk_frame as FF, synth as S
from spectrum_intel.receivers.rc_link.plugin import PLUGINS

FS, FC = 7.68e6, 2430e6


def _link(id_code, rate, period_us, n_bytes, chans_mhz, seed, snr=15, n=1 << 17):
    rng = np.random.default_rng(seed)
    x = S.noise_capture(n, rng)
    bursts, t, k = [], 800.0, 0
    while t < n / FS * 1e6 - 2500:
        iq, _ = S.a7105_burst(id_code, bytes(rng.integers(0, 4, n_bytes, dtype=np.uint8)), rate=rate, cfo_hz=3e3,
                              fs=FS, rng=rng)
        bursts.append(dict(t0_us=t, f_hz=chans_mhz[k % len(chans_mhz)] * 1e6, iq=iq, bw_hz=0.8e6 if rate < 400e3 else 1.2e6))
        t += period_us
        k += 1
    y, _ = S.embed(x, FS, FC, bursts, snr)
    return y.astype(np.complex64), len(bursts)


def _summary(y):
    em = [e for e in D.detect(y, FS, FC) if e.family == "rc_fhss"]
    labs = [e.label for e in em]
    top = max(set(labs), key=labs.count)
    return labs, PLUGINS[0].pretty(top, em), PLUGINS[0].summarise(em, None)["fields"]


def test_symbol_rate_one_tone_packet():
    # 250 kb/s, +-190 kHz, 80 % zeros: the median sits on the low tone and noise crosses it
    rng = np.random.default_rng(3)
    bits = np.r_[np.tile([1, 0], 16), (rng.random(600) < 0.2).astype(int)]
    ofs, R = 3.0e6, 250e3                       # 12 samples per bit exactly
    f = np.repeat(np.where(bits > 0, 190e3, -190e3), int(ofs / R))
    y = np.exp(2j * np.pi * np.cumsum(f) / ofs) + 0.1 * (rng.standard_normal(len(f)) + 1j * rng.standard_normal(len(f)))
    ifr = np.angle(y[1:] * np.conj(y[:-1])) * ofs / (2 * np.pi)
    med = D._symbol_rate_at(ifr, ofs, 20e3, 1.3e6, False)
    r, conc, _ = D._symbol_rate(ifr, ofs)
    assert med[1] < 0.5 and conc >= 0.5 and abs(r / R - 1) < 0.03


def test_height_link_named_by_id_code():
    y, n = _link(0x25A53C45, 250e3, 1500, 11, (2428.0, 2432.0), seed=1)
    labs, name, f = _summary(y)
    assert labs.count("gfsk_250k_like") >= n - 2
    assert name.startswith("250 kb/s FSK link-like") and name.endswith("sync word Height-like (A7105 ID code)")
    assert abs(f["packet_interval_ms"] - 1.5) < 0.01
    assert f["protocol_candidates"][0]["protocol"] == "Height (A7105)"


def test_wfly2_bind_not_afhds():
    y, n = _link(0x50FFFFFE, 500e3, 3600, 32, (2427.0, 2430.0, 2433.0), seed=2)
    labs, name, f = _summary(y)
    assert not any(l.startswith(("afhds2a_id", "afhds2a")) and l != "afhds2a_like" for l in labs)
    assert name == "500 kb/s FSK link-like (A7105-class: FlySky AFHDS, WFLY2, Kyosho, Joysway), " \
                   "sync word WFLY2 bind-like (A7105 ID code)"
    assert f["protocol_candidates"][0]["protocol"] == "WFLY2 (A7105)"


def test_dense_train_one_channel():
    y, n = _link(0xAF00FF00, 250e3, 1421, 17, (2431.0,), seed=1)
    labs, name, f = _summary(y)
    assert labs.count("gfsk_250k_like") >= n - 3
    assert name.endswith("sync word Kyosho Hype bind-like (A7105 ID code)")


def test_known_id_without_preamble_run():
    # an ID code after a damaged preamble (no 12-bit alternating run) is still found 8-72 bits into the burst
    word = 0x06230623
    bits = np.r_[[1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0],
                 [(word >> (31 - i)) & 1 for i in range(32)], np.zeros(40, int)].astype(np.uint8)
    hit = FF.known_sync32_any([bits], 8, 72)
    assert hit and hit[0] == "Pelikan-like (A7105 ID code)" and hit[3] == 20 and hit[5] == 0
