"""MAVLink at low SNR (research, synthetic; sik_lowsnr): SiK packets found and decoded far below the FSK path's
reach (coherent h ~ 2 detection, per-frame Chase checked by the radio CRC, Golay ECC=1 soft decoding), never a wrong
packet; ExpressLRS MAVLink link mode streams; MAVLink split over LoRa packets."""
import struct

import numpy as np
import pytest

from spectrum_intel.core import mavlink as MAV
from spectrum_intel.core.emission import Emission
from spectrum_intel.receivers.rc_link import detector as D, elrs as E, sik_lowsnr as SL, synth as S

from test_sik_telemetry import frames, FS, FC

R, OFS, B = 64e3, 512e3, 260e3
DATA = frames() + b"\x12\x34"
DATA_ECC = S.mavlink_frame(0, struct.pack("<IBBBBB", 5, 2, 3, 0x91, 4, 3), seq=1) + frames()[17:17 + 36] + b"\x12\x34"


def test_sik_crc16_and_golay_tables():
    assert SL.crc16_sik(b"123456789") == 0xBEEF                     # research 05 §2b
    # generator 0xC75: the SiK golay23.h encode table (checked on all 4096 entries)
    assert [int(SL.G_ENC[v]) for v in (1, 2, 0x800, 0xFFF)] == [0x475, 0x49F, 0x63A, 0x7FF]
    rng = np.random.default_rng(1)
    data = bytes(rng.integers(0, 256, 30, dtype=np.uint8))
    enc = b"".join(SL.golay_encode(data[i:i + 3]) for i in range(0, 30, 3))
    bits = np.unpackbits(np.frombuffer(enc, np.uint8)).astype(float) * 2 - 1
    for w in range(0, len(bits) // 24):                              # 3 errors in each 23-bit word
        for p in rng.choice(23, 3, replace=False):
            bits[24 * w + SL._WBIT[p]] *= -1
    dec, nfix, words = SL.golay_soft_decode(bits)
    assert dec == data and nfix == 3 * len(bits) // 24 and words == len(bits) // 24


def _slice(snr, seed, ecc=False, data=DATA):
    rng = np.random.default_rng(seed)
    cfo = rng.uniform(-0.2, 0.2) * R
    iq, _ = S.sik_burst(0x0019, data, rate=R, dev_hz=SL.DEV[R], cfo_hz=cfo, fs=OFS, rng=rng, ecc=ecc,
                        whitening=["pn9_lsb_first", "pn9_msb_first"][seed % 2])
    pad = int(0.002 * OFS)
    sig = np.r_[np.zeros(pad), iq, np.zeros(pad)].astype(np.complex64) * np.sqrt(10 ** (snr / 10) * B / OFS)
    return sig + ((rng.standard_normal(len(sig)) + 1j * rng.standard_normal(len(sig))) / np.sqrt(2)).astype(np.complex64)


@pytest.mark.parametrize("ecc,snr,data,min_full", [(False, 4.0, DATA, 5), (True, 0.0, DATA_ECC, 4)])
def test_decoder_low_snr_never_wrong(ecc, snr, data, min_full):
    """Plain SiK at 4 dB and Golay SiK at 0 dB (in-band over 260 kHz, 64 kb/s): whole packets with the right bytes;
    anything else is frames only, never a wrong packet. FSK path before: nothing whole below 8 dB."""
    full = 0
    for seed in range(6):
        r = SL.try_weak(_slice(snr, seed, ecc, data), OFS, R)
        if not r:
            continue
        d = r[0]
        if d.get("hw_crc_ok") or d.get("sik_crc_ok"):
            assert d["data_hex"] == data.hex() and d["netid"] == 0x19
            assert d["ecc"] is ecc
            full += 1
        else:
            assert d.get("frames_only") and all(f["crc_ok"] for f in d["mavlink_frames"])
    assert full >= min_full


def test_frame_chase_needs_the_radio_crc():
    """A bit error in a MAVLink frame is repaired by the frame's own Chase search only when the radio CRC then
    passes; an error in the NETID leaves the frames verified and the packet unverified (frames only)."""
    bits = S.sik_packet_bits(0x19, DATA)[80:].astype(float)
    soft = (bits * 2 - 1) * 3.0
    soft[8 * 40 + 3] *= -0.2                                         # a weak wrong bit inside GLOBAL_POSITION_INT
    d = SL.decode_soft(soft)
    assert d["hw_crc_ok"] and d["data_hex"] == DATA.hex() and d["bits_corrected"] == 1
    soft = (bits * 2 - 1) * 3.0
    soft[5] *= -0.2                                                  # NETID bit: no frame to search in
    d = SL.decode_soft(soft)
    assert not d["hw_crc_ok"] and d["frames_only"] and d["mavlink_crc_ok"] == 4


def test_random_bits_give_no_mavlink():
    """Random soft bits (a sync fired on noise): no MAVLink frame, Golay packet or corrected packet comes out; the
    only possible output is a radio-CRC-only packet (16 CRC hypotheses), which try_weak drops below
    HW_ONLY_SYNC_MIN."""
    rng = np.random.default_rng(7)
    for _ in range(1500):
        d = SL.decode_soft(rng.standard_normal(8 * 260))
        if d:
            assert d["hw_crc_ok"] and not d["mavlink_crc_ok"] and not d.get("ecc") and not d.get("bits_corrected")


def _capture(snr, seed):
    rng = np.random.default_rng(seed)
    n = 1 << 21
    x = ((rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)).astype(np.complex64)
    iq, _ = S.sik_burst(0x0019, DATA, rate=64e3, dev_hz=63.75e3, cfo_hz=rng.uniform(-5e3, 5e3), rng=rng)
    y, _ = S.embed(x, FS, FC, [dict(t0_us=3000.0, f_hz=433.92e6, iq=iq, bw_hz=260e3)], snr)
    return y


@pytest.mark.parametrize("snr,seed", [(5.0, 100), (3.0, 102)])
def test_weak_sik_in_capture(snr, seed):
    """rc_link detect on a 61.44 MHz block: the weak search finds the 17.5 ms packet, decodes it whole and replaces
    the energy pieces it was split into (FSK path before: ~150 nb_burst pieces at 7 dB, no decode below 9 dB)."""
    em = D.detect(_capture(snr, seed), FS, FC)
    sik = [e for e in em if e.label == "sik_telemetry"]
    assert len(sik) == 1, [e.label for e in em]
    d = sik[0].decoded
    assert d["lowsnr"] and d["hw_crc_ok"] and d["data_hex"] == DATA.hex() and d["role"] == "telemetry"
    assert abs(sik[0].start_us - 3000) < 50 and abs(sik[0].end_us - 3000 - 80 * 1e6 / 64e3 - 130 * 8 * 1e6 / 64e3) < 100
    assert not [e for e in em if e.label in D._SIK_PIECES and 433.85 < e.center_mhz < 434.0]


# ---------------------------------------------------------------- ExpressLRS MAVLink link mode
def _chunks(msg: bytes, n: int = 5):
    """Stubborn-sender chunks of one message: indices 1, 2, ... and 0 for the last."""
    parts = [msg[i:i + n] for i in range(0, len(msg), n)]
    parts[-1] = parts[-1] + bytes(n - len(parts[-1]))
    idx = list(range(1, len(parts))) + [0]
    return [(k, i, p) for k, (i, p) in enumerate(zip(idx, parts))]


def test_elrs_mavlink_mode_stream():
    """Receiver -> handset messages [0x12, count, raw MAVLink]: a frame split over two messages is rejoined and
    verified; the head and the frames' own direction agree with the telemetry slots."""
    raw = frames()
    m1, m2 = raw[:40], raw[40:80]
    ch = _chunks(bytes([0x12, len(m1)]) + m1) + [(100 + k, i, p) for k, i, p in _chunks(bytes([0x12, len(m2)]) + m2)]
    msgs = E.reassemble(ch, E.OTA4_MAX_INDEX["telemetry"])
    mv = E.mavlink_from_messages(msgs, "telemetry")
    assert mv["head_direction"] == "telemetry" and mv["head_agrees_with_slot_role"]
    names = [f["msg"] for f in mv["mavlink_frames"]]
    assert names[:2] == ["HEARTBEAT", "GLOBAL_POSITION_INT"]            # the second frame spans both messages
    assert all(f["agrees_with_slot_role"] for f in mv["mavlink_frames"])
    assert mv["mavlink"]["vehicle_type"] == "quadrotor"
    assert E.mavlink_from_messages(E.reassemble(_chunks(bytes([0xC8, 4, 0x08, 1, 2, 3])), 127), "telemetry") is None


def test_elrs_sync_link_mode():
    s = E._sync_fields(bytes([5, 40, 3, (6 << 1) | (1 << 5), 0x11, 0x22]), 4)
    assert s["ota_protocol"] == 1 and s["link_mode"] == "MAVLink"


# ---------------------------------------------------------------- MAVLink split over LoRa packets
def test_lora_mavlink_joined_over_packets():
    raw = frames()
    cuts = [raw[:30], raw[30:60], raw[60:]]                            # a 30-byte module packet size
    ems = []
    for k, p in enumerate(cuts):
        ems.append(Emission(family="lora", label="lora_sf9_bw125k", start_us=1000.0 + 300 * k, end_us=1250.0 + 300 * k,
                            f_lo_mhz=433.1375, f_hi_mhz=433.2625, center_mhz=433.2,
                            features=dict(modulation="lora", sf=9, bw_hz=125e3),
                            decoded=dict(complete=True, crc_ok=True, payload_hex=p.hex(), sync_word="0x12",
                                         implicit_header=False)))
    single = [f for p in cuts for f in MAV.scan(p) if f.get("crc_ok")]
    D._lora_mavlink_streams(ems)
    st = ems[0].decoded["mavlink_stream"]
    assert st["packets"] == 3 and st["mavlink_frames"] == 4 > len(single)
    assert st["vehicle_type"] == "quadrotor" and all(e.decoded["protocol"] == D.MAVLINK_LORA for e in ems)
