"""ExpressLRS 2026-12-23 work (bench/elrs_20261223): 2.4 GHz FSK layout (FEC + LR11xx whitening, UID from the sync word),
guided raster search and roles, soft-decision LI decoding, LoRa slot-timing roles."""
import json
from pathlib import Path

import numpy as np

from spectrum_intel.receivers.rc_link import detector as D, elrs as E, lora_phy as P, synth as S

VEC = Path(__file__).resolve().parents[2] / "c++" / "tests" / "vectors" / "elrs_fsk2g4"
UID = bytes([0x11, 0x22, 0x5C, 0x23, 0x7E, 0xF0])


def _fsk_iq(bits, fs, rate=300e3, dev=100e3):
    n = int(len(bits) * fs / rate)
    k = np.minimum((np.arange(n) * rate / fs).astype(int), len(bits) - 1)
    ph = np.cumsum(2 * np.pi * np.where(np.asarray(bits)[k] > 0, dev, -dev) / fs)
    return np.r_[np.zeros(40), np.exp(1j * ph), np.zeros(40)].astype(np.complex64)


def test_whitening_measured_bytes():
    # the LR11xx whitening measured on the 2026-12-23 captures (first 14 bytes, MSB first)
    w = np.packbits(E.lr11xx_whitening(112).reshape(14, 8), axis=1).ravel()
    assert bytes(w).hex() == "0088c8ead8e2546cf9e2dca4133a"


def test_fec_roundtrip_and_single_errors():
    rng = np.random.default_rng(1)
    for _ in range(20):
        p = bytes(rng.integers(0, 256, 8).tolist())
        bits = np.unpackbits(np.frombuffer(E.fec_encode(p), np.uint8)).astype(float) * 2 - 1
        assert E.fec_decode_soft(bits)[:2] == (p, 0)
        b2 = bits.copy()
        b2[rng.choice(112, 3, replace=False)] *= -1          # at most one per codeword is corrected
        q, flips, _ = E.fec_decode_soft(b2)
        assert flips >= 1


def test_fsk2g4_decode_blind_guided_and_noise():
    rng = np.random.default_rng(2)
    p = E.build_packet(bytes([0x00, 0x82, 0xDA, 0x23, 0x80, 0x12]), 0, UID, 77)
    y = _fsk_iq(E.fsk2g4_air_bits(UID, p), 2.4e6)
    y = y + (rng.standard_normal(len(y)) + 1j * rng.standard_normal(len(y))) * 0.2
    for g in (None, (UID[4], UID[5])):
        d = E.fsk2g4_decode(y, 2.4e6, uid45=g)
        assert d["payload_hex"] == p.hex() and d["nonce"] == 77 and d["sync_word"] == "0xF07E"
    s = E.build_sync(7, 33, 35, 2, UID)
    d = E.fsk2g4_decode(_fsk_iq(E.fsk2g4_air_bits(UID, s), 2.4e6), 2.4e6)
    assert d["crc_ok"] and d["crc_basis"] == "sync_self" and d["sync"]["rate_enum"] == 35
    for _ in range(20):
        z = ((rng.standard_normal(1400) + 1j * rng.standard_normal(1400)) / np.sqrt(2)).astype(np.complex64)
        assert E.fsk2g4_decode(z, 2.4e6) is None


def test_soft_li_matches_hard_and_corrects():
    rng = np.random.default_rng(3)
    for k in range(10):
        p = E.build_packet(bytes([0x00, 0x02, 0xD8, 0x1F, 0x80, k]), 0, UID, 40 + k)
        sy = S.lora_li_symbols(p, 7, 8)
        M = rng.exponential(1.0, (len(sy), 128))
        M[np.arange(len(sy)), sy] += 30.0
        assert P.decode_li_soft(M, 7, 8, 8)["payload"] == P.decode_li(sy, 7, 8, 8)["payload"] == p
        for i in rng.choice(np.arange(8, len(sy)), 2, replace=False):    # two symbols read wrong, weakly
            M[i, sy[i]] -= 25.0
            M[i, (sy[i] + 1 + rng.integers(0, 126)) % 128] += 20.0
        assert P.decode_li_soft(M, 7, 8, 8)["payload"] == p


def test_vector_captures_roles():
    ref = json.loads((VEC / "cases.json").read_text())
    c = ref["capture_fsk"]
    y = np.fromfile(VEC / "capture_fsk.cf32", np.complex64)
    em = [e for e in D.detect(y, c["fs"], c["fc"]) if e.label.startswith("elrs_gfsk")]
    got = {(e.decoded or {}).get("nonce"): (e.decoded or {}).get("role") for e in em if e.decoded}
    assert got == {101: "control", 102: "telemetry", 103: "control", 104: "control", 105: "control",
                   106: "telemetry", 107: "control"}
    assert all(e.decoded["crc_ok"] for e in em if e.decoded)
    c = ref["capture_lora"]
    y = np.fromfile(VEC / "capture_lora.cf32", np.complex64)
    em = [e for e in D.detect(y, c["fs"], c["fc"]) if (e.decoded or {}).get("protocol") == "ExpressLRS"]
    roles = [e.decoded["role"] for e in sorted(em, key=lambda e: e.start_us)]
    assert roles == ["control", "telemetry", "control", "telemetry", "control"]
    # the receiver's RC-shaped type-0 packet in slot 44 is settled by its timing (230 us off the handset's grid)
    d = sorted(em, key=lambda e: e.start_us)[3].decoded
    assert "off the handset's slot grid" in d["role_basis"]
