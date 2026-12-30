"""Semtech FLRC 1.3 Mb/s links (bench 2026-12-15, bench/flrc_1m3): 1.3 Mb/s slicing behind a 0xAA preamble, the joint
CRC-32 (0xF4ACFB13) span / seed search over the packets of one node with more than one seed, the FHSS dwell re-cut
that keeps the weaker node's packets, and the link summary with its role hints."""
from pathlib import Path

import numpy as np
import pytest

from spectrum_intel.receivers.rc_link import detector as D, flrc as F, plugin as P, synth as S

FS, FC = 61.44e6, 2440e6
DOWN, UP = 0x43EE2A48, 0x43EE2248             # bench sync words, counted from the preamble's end
LIVE = Path(__file__).resolve().parents[2] / "testdata/live/LIVE_FLRC_1M3_2440MHz/LIVE_FLRC_1M3_2440MHz.sigmf-data"


def _bits(v, n):
    return np.array([(v >> (n - 1 - k)) & 1 for k in range(n)], np.uint8)


def _crc(bits, init):
    c = init
    for b in bits:
        fb = ((c >> 31) & 1) ^ int(b)
        c = ((c << 1) & 0xFFFFFFFF) ^ (F.CRC_POLY if fb else 0)
    return c


def _frame(sync, payload, init):
    """Bits after the preamble: sync + payload + CRC-32 (init at the frame start) + a zero tail (PA ramp)."""
    m = np.r_[_bits(sync, 32), np.unpackbits(np.frombuffer(payload, np.uint8))]
    return np.r_[m, _bits(_crc(m, init), 32), np.zeros(16, np.uint8)], len(m)


def test_verify_links_finds_span_and_two_seeds():
    rng = np.random.default_rng(1)
    frames, E = [], None
    seeds = [0x74624217, 0x8185F7C5]
    for k in range(6):
        f, E = _frame(DOWN, rng.integers(0, 256, 60, dtype=np.uint8).tobytes(), seeds[k % 2])
        frames.append(f)
    lone, _ = _frame(DOWN, rng.integers(0, 256, 60, dtype=np.uint8).tobytes(), 0x12345678)   # a seed used once
    frames.append(lone)
    out = F.verify_links(frames, [1000.0 * k for k in range(7)], [2430e6] * 7)
    assert [o["crc_ok"] for o in out] == [True] * 6 + [False]
    assert {o["crc_init_hex"] for o in out[:6]} == {f"{s:08X}" for s in seeds}
    assert all(o["crc_span_bits"] == E for o in out)
    node = out[0]["link"]["nodes"][0]
    assert node["packets_crc_ok"] == 6 and node["crc_inits"] == sorted(f"{s:08X}" for s in seeds)


def _burst(sync, n_bytes, seed, rng):
    f, _ = _frame(sync, rng.integers(0, 256, n_bytes, dtype=np.uint8).tobytes(), seed)
    bits = np.r_[np.tile([1, 0], 16), f]
    return S.gfsk_burst(F.RATE, F.RATE / 4, bits=bits, bt=0.5, fs=FS, rng=rng)[0]


def test_fhss_link_both_nodes_and_roles():
    """Two 4.9 ms dwells: one 30-byte uplink packet 8 dB below three 100-byte downlink packets every 1.057 ms."""
    rng = np.random.default_rng(7)
    x = S.noise_capture(1 << 20, rng)
    bursts, snrs = [], []
    for d, ch in enumerate((2430.0e6, 2452.0e6)):
        t = 1000.0 + 4900.0 * d
        bursts.append(dict(t0_us=t, f_hz=ch, iq=_burst(UP, 30, 0x2F5DC721, rng), bw_hz=1.4e6))
        snrs.append(14.0)
        for k in range(3):
            bursts.append(dict(t0_us=t + 500.0 + 1057.0 * k, f_hz=ch,
                               iq=_burst(DOWN, 100, (0x74624217, 0x8185F7C5)[k % 2], rng), bw_hz=1.4e6))
            snrs.append(22.0)
    y, _ = S.embed(x, FS, FC, bursts, snrs)
    ems = [e for e in D.detect(y, FS, FC) if e.family == "flrc_link"]
    assert len(ems) == 8 and all(e.decoded["crc_ok"] for e in ems)
    assert all(e.label == "flrc_1m3" for e in ems)
    s = P.flrc_link_summary(ems[0].decoded["link"])
    assert sorted(round(c) for c in s["channels_mhz"]) == [2430, 2452]
    nodes = {n["sync_hex"]: n for n in s["nodes"]}
    assert nodes[f"{UP:08X}"]["packets_per_dwell"] == 1 and nodes[f"{UP:08X}"]["role_hint"] == "control-like"
    assert nodes[f"{DOWN:08X}"]["packets_per_dwell"] == 3
    assert nodes[f"{DOWN:08X}"]["role_hint"] == "telemetry/video-like"


@pytest.mark.skipif(not LIVE.exists(), reason="testdata/live not present")
def test_live_capture_all_packets():
    a = np.fromfile(LIVE, "<i2").astype(np.float32)
    x = (a[0::2] + 1j * a[1::2]).astype(np.complex64)
    ems = [e for e in D.detect(x, FS, FC) if e.family == "flrc_link"]
    assert len(ems) == 20 and all(e.decoded["crc_ok"] for e in ems)
    link = ems[0].decoded["link"]
    assert link["packets_crc_ok"] == 20 and len(link["channels_mhz"]) == 4
    assert abs(link["dwell_period_us"] - 4900.0) < 30.0
    assert {n["crc_span_bits"] for n in link["nodes"]} == {308, 1068}
