"""Box mode (analyze.analyze_box, Engine.analyze_box): the Wi-Fi receivers on one detection box.

A box is the IQ of one detection, mixed to the box centre and band-limited the way a detector + extractor cuts it
(centre on a 0.5 MHz grid, order-11 Butterworth low-pass at the rounded box width, zero phase, no preroll). The
same PPDU must decode to the same fields in a box as in a block, short PPDUs (a 28 us ACK) included; a beacon cut
by the box keeps its header only when self-consistent; a box of noise or zeros gives nothing.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.signal import butter, sosfiltfilt

from spectrum_intel.api import Engine
from spectrum_intel.analyze import analyze_iq
from spectrum_intel.decode import registry
from spectrum_intel.receivers.wifi import dsss_tx as DTX
from spectrum_intel.receivers.wifi import mac80211 as M
from spectrum_intel.receivers.wifi import ofdm_tx as TX

FS, FC = 61.44e6, 2450e6
SCHEMA = Path(__file__).resolve().parents[2] / "schema" / "response.schema.json"


def extractor_cut(x, fs, fc, t0, t1, f_lo, f_hi, max_len=100_000):
    """The detection [t0, t1] x [f_lo, f_hi] cut like a detection-box extractor: (iq, box centre, passband)."""
    i0, n = int(round(t0 * fs)), int(round((t1 - t0) * fs))
    n = min(n, max_len)
    cf = round((0.5 * (f_lo + f_hi) - fc) / 1e6 * 2) / 2 * 1e6
    bw = max(0.5, round((f_hi - f_lo) / 1e6 * 2) / 2) * 1e6
    k = np.arange(i0, i0 + n)
    y = x[i0:i0 + n] * np.exp(-2j * np.pi * cf / fs * k)
    y = sosfiltfilt(butter(11, min(0.99, bw / fs), output="sos"), y, padlen=min(36, n - 1))
    return y.astype(np.complex64), fc + cf, (fc + cf - bw / 2, fc + cf + bw / 2)


def _ack(ra="02:aa:bb:cc:dd:ee"):
    return bytes([0xD4, 0x00, 0x2C, 0x00]) + bytes(int(v, 16) for v in ra.split(":"))


def _wifi_signals(resp, dec):
    return [s for s in resp["signals"] if s["detection"]["method"].endswith(f"({dec})")]


@pytest.fixture(scope="module")
def engine():
    return Engine(enable=["wifi"])


def test_box_ack_same_as_block(engine):
    """A 28 us ACK (24 Mb/s, 14 bytes) at 20 dB: the box decodes it with its FCS, as the block does."""
    s = TX.ppdu(_ack(), fmt="NON_HT", rate_mbps=24)
    t0, f0 = 1e-3, 2437e6
    x = TX.scene([{"samples": s, "f_hz": f0, "t_s": t0, "snr_db": 20}], int(3e-3 * FS), FS, FC, seed=3)
    dur = len(s) / 20e6
    iq, bfc, (lo, hi) = extractor_cut(x, FS, FC, t0, t0 + dur, f0 - 8.3e6, f0 + 8.3e6)
    assert len(iq) / FS < 30e-6
    r = engine.analyze_box(iq, FS, bfc, lo, hi)
    assert r["status"] == "ok" and r["input"]["box"]["span_low_hz"] == lo
    got = _wifi_signals(r, "wifi_ofdm")
    assert len(got) == 1 and got[0]["decode"]["status"] == "success"
    pp = got[0]["decode"]["fields"]["ppdus"]
    assert len(pp) == 1 and pp[0]["fcs_ok"] and pp[0]["mac"]["ra"] == "02:aa:bb:cc:dd:ee"
    assert pp[0]["start_us"] < 2.0                            # box time: the PPDU starts the box
    blk = analyze_iq(x, FS, FC, plugins=registry.plugins(["wifi"]))
    bp = [p for g in blk.signals if g.features.get("decoder") == "wifi_ofdm" for p in g.decoded["fields"]["ppdus"]]
    assert [(p["fmt"], p["rate_mbps"], p["length"], p["mac"]["ra"]) for p in bp] == \
           [(p["fmt"], p["rate_mbps"], p["length"], p["mac"]["ra"]) for p in pp]


def test_box_narrower_than_channel(engine):
    """A box tighter than the 20 MHz channel (13.5 MHz: the filter removes the edge subcarriers): still decoded."""
    s = TX.ppdu(bytes(range(60)), fmt="NON_HT", rate_mbps=12)
    t0, f0 = 0.5e-3, 2462e6
    x = TX.scene([{"samples": s, "f_hz": f0, "t_s": t0, "snr_db": 25}], int(2e-3 * FS), FS, FC, seed=5)
    iq, bfc, (lo, hi) = extractor_cut(x, FS, FC, t0, t0 + len(s) / 20e6, f0 - 6.75e6, f0 + 6.75e6)
    got = _wifi_signals(engine.analyze_box(iq, FS, bfc, lo, hi), "wifi_ofdm")
    assert got and got[0]["decode"]["status"] == "success"


def test_box_5mhz_link(engine):
    """802.11 at a 5 MHz clock (DJI-style Wi-Fi) in a 4 MHz box: clock from the box's T_u, FCS-valid beacon."""
    b = DTX.beacon(bssid="60:60:1f:12:34:56", ssid="DJI-TEST", channel=149, privacy=False)
    s = TX.timescale(TX.ppdu(b, fmt="NON_HT", rate_mbps=6), 5e6, 20e6)
    t0, f0 = 0.3e-3, 2452e6
    x = TX.scene([{"samples": s, "f_hz": f0, "t_s": t0, "snr_db": 25}], int(2.5e-3 * FS), FS, FC, seed=7)
    iq, bfc, (lo, hi) = extractor_cut(x, FS, FC, t0, t0 + len(s) / 20e6, f0 - 2.08e6, f0 + 2.08e6)
    got = _wifi_signals(engine.analyze_box(iq, FS, bfc, lo, hi), "wifi_ofdm_scaled")
    assert got, "no 5 MHz link found in the box"
    f = got[0]["decode"]["fields"]
    assert f["clock_mhz"] == 5.0 and "60:60:1f:12:34:56" in f["bssids"] and "DJI-TEST" in f["ssids"]


def test_box_dsss_beacon_cut_header_only(engine):
    """A 1 Mb/s beacon longer than the box: its start is kept (BSSID, SSID) without FCS, marked header only."""
    b = DTX.beacon(bssid="1c:3b:f3:aa:bb:cc", ssid="HomeNet-2G", channel=6)
    t0, f0 = 0.2e-3, 2437e6
    x = DTX.scene([{"mpdu": b, "rate": 1.0, "f_hz": f0, "t_s": t0, "snr_db": 20}], int(3e-3 * FS), FS, FC, seed=2)
    full = (192 + (len(b) + 4) * 8) * 1e-6
    iq, bfc, (lo, hi) = extractor_cut(x, FS, FC, t0, t0 + 0.75 * full, f0 - 11e6, f0 + 11e6)
    got = _wifi_signals(engine.analyze_box(iq, FS, bfc, lo, hi), "wifi_dsss")
    assert got
    f = got[0]["decode"]["fields"]
    assert f.get("n_header_only") == 1 and f["n_fcs_ok"] == 0 and got[0]["decode"]["status"] == "partial"
    assert f["bssids"] == ["1c:3b:f3:aa:bb:cc"] and f["ssids"] == ["HomeNet-2G"]
    pp = f["ppdus"][0]
    assert pp["truncated_by"] == "box" and pp["fcs_ok"] is None and pp["mac"]["header_only"]
    assert "security" not in pp["mac"] and "phy" not in pp["mac"]          # RSN / HT elements lie past the cut


def test_header_only_checks():
    b = DTX.beacon(bssid="1c:3b:f3:aa:bb:cc", ssid="HomeNet", channel=6)
    assert M.header_only(b[:60])["bssid"] == "1c:3b:f3:aa:bb:cc"
    rng = np.random.default_rng(0)
    assert not any(M.header_only(rng.integers(0, 256, 80).astype(np.uint8).tobytes()) for _ in range(2000))
    bad = bytearray(b[:60]); bad[16] ^= 1                               # address 3 != address 2
    assert M.header_only(bytes(bad)) is None
    bad = bytearray(b[:60]); bad[4] = 0x02                              # beacon not to broadcast
    assert M.header_only(bytes(bad)) is None
    assert M.header_only(DTX.data_frame()[:60]) is None                 # data frames: FCS only
    assert M.header_only(b[:30]) is None                                # too short to check


@pytest.mark.parametrize("kind", ["noise", "zeros"])
def test_box_without_signal(engine, kind):
    n = int(1e-3 * FS)
    iq = (np.random.default_rng(1).normal(size=(n, 2)) @ [1, 1j]).astype(np.complex64) if kind == "noise" \
        else np.zeros(n, np.complex64)
    r = engine.analyze_box(iq, FS, 2437e6, 2427e6, 2447e6)
    assert r["status"] == "ok" and r["signals"] == []


def test_box_contract(engine):
    jsonschema = pytest.importorskip("jsonschema")
    s = TX.ppdu(_ack(), fmt="NON_HT", rate_mbps=24)
    x = TX.scene([{"samples": s, "f_hz": 2437e6, "t_s": 1e-4, "snr_db": 20}], int(1e-3 * FS), FS, FC, seed=4)
    iq, bfc, (lo, hi) = extractor_cut(x, FS, FC, 1e-4, 1e-4 + len(s) / 20e6, 2428.7e6, 2445.3e6)
    r = engine.analyze_box(iq, FS, bfc, lo, hi, start_time="2026-12-24T10:00:00Z", source_id="box-1")
    jsonschema.validate(r, json.loads(SCHEMA.read_text()))
    assert not [w for w in r["warnings"] if w["code"] in ("SHORT_BLOCK", "SAMPLE_RATE_TOO_LOW")]
    assert r["input"]["box"]["receivers_skipped"] == []
    wide = engine.analyze_box(iq, FS, bfc, bfc - 40e6, bfc + 40e6)            # clamped to the sampled band
    assert wide["input"]["box"]["span_low_hz"] == bfc - FS / 2
    bad = engine.analyze_box(iq, FS, bfc, bfc + 40e6, bfc + 50e6)
    assert bad["status"] == "insufficient_input"
    skip = Engine(enable=["wifi", "lte"]).analyze_box(iq, FS, bfc, lo, hi)
    assert skip["input"]["box"]["receivers_skipped"] == ["lte"]


# ---------------------------------------------------------------- control links (rc_link box mode)
def test_boxnoise_deterministic_and_floor():
    from spectrum_intel.core import boxnoise as BN
    z = BN.pseudo_normal(100_000)
    assert np.allclose(BN.pseudo_normal(3), z[:3]) and abs(np.mean(np.abs(z) ** 2) - 1) < 0.02
    fs, fc = 20e6, 2440e6
    rng = np.random.default_rng(0)
    w = (rng.normal(size=40_000) + 1j * rng.normal(size=40_000)) / np.sqrt(2)
    tone = 10 * np.exp(2j * np.pi * 0.2e6 / fs * np.arange(40_000))
    # white noise of power 1 band-limited to +-2 MHz: 0.2 per sample over fs, plus a strong carrier in the band
    W = np.fft.fft(w)
    W[np.abs(np.fft.fftfreq(40_000, 1 / fs)) > 2e6] = 0
    x = (np.fft.ifft(W) + tone).astype(np.complex64)
    assert BN.box_floor(x, fs, fc, fc - 2e6, fc + 2e6) == pytest.approx(1.0, rel=0.15)
    y, fl = BN.noise_padded(x, fs, fc, fc - 2e6, fc + 2e6, 800)
    assert len(y) == len(x) + 1600 and np.array_equal(y[800:-800], x)


def _rc_box(burst, f_hz, snr_db, half_hz, seed):
    from spectrum_intel.receivers.rc_link import synth as SY
    fc = 2420e6
    x = SY.noise_capture(int(3e-3 * FS), rng=np.random.default_rng(seed))
    t0 = 0.5e-3
    burst = burst[0] if isinstance(burst, tuple) else burst
    y, b = SY.embed(x, FS, fc, [{"iq": burst, "f_hz": f_hz, "t0_us": t0 * 1e6, "bw_hz": 2 * half_hz}], snr_db)
    return extractor_cut(y, FS, fc, t0, b[0]["t1_us"] * 1e-6, f_hz - half_hz, f_hz + half_hz)


def test_box_ble_advert():
    """A BLE advert (1 Mb/s GFSK, CRC-24) in a box: CRC-verified, as in a block."""
    from spectrum_intel.receivers.rc_link import synth as SY
    bu = SY.ble_adv_burst(bytes.fromhex("c0ffee123456"), bytes.fromhex("020106"), ch=37,
                          rng=np.random.default_rng(1))
    iq, bfc, (lo, hi) = _rc_box(bu, 2402e6, 20, 1.5e6, 1)
    r = Engine(enable=["rc_link"]).analyze_box(iq, FS, bfc, lo, hi)
    got = _wifi_signals(r, "rc_link")
    assert got and got[0]["decode"]["status"] == "success" and got[0]["label"].startswith("Bluetooth LE advertising")


def test_box_afhds2a():
    """A FlySky AFHDS 2A packet (A7105, CRC-16) in a box: decoded with its CRC."""
    from spectrum_intel.receivers.rc_link import synth as SY
    rng = np.random.default_rng(2)
    payload = bytes([0x58, 1, 2, 3, 4, 5, 6, 7, 8]) + bytes(rng.integers(0, 256, 29).tolist())   # type, TX, RX ids
    bu = SY.afhds2a_burst(payload, cfo_hz=8e3, rng=rng)
    iq, bfc, (lo, hi) = _rc_box(bu, 2440e6, 14, 0.75e6, 2)
    r = Engine(enable=["rc_link"]).analyze_box(iq, FS, bfc, lo, hi)
    got = _wifi_signals(r, "rc_link")
    assert got and any((q.get("decoded") or {}).get("crc_ok") for q in got[0]["decode"]["fields"]["bursts"])
