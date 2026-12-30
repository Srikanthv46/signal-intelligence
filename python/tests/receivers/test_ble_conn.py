"""Bluetooth LE connection packets (ble_conn.py, bench 2026-12-17): CRCInit recovery and joint verification."""
import numpy as np

from spectrum_intel.receivers.rc_link import ble_conn as BC
from spectrum_intel.receivers.rc_link import detector as D
from spectrum_intel.receivers.rc_link import synth as S

AA, INIT, CH, F = 0x50654AAD, 0xADF3B1, 9, 2422e6


def test_crc_init_round_trip():
    rng = np.random.default_rng(0)
    for _ in range(20):
        init = int(rng.integers(0, 1 << 24))
        pdu = rng.integers(0, 2, 16 + 8 * int(rng.integers(0, 30))).tolist()
        assert BC.crc_init(pdu, S._ble_crc_bits(pdu, init)) == init


def test_verify_links_needs_distinct_packets():
    a = dict(aa="50654AAD", crc_init_hex="ADF3B1", crc_init_alt_hex="000001", pdu_hex="0100", crc_ok=False)
    b = dict(a, pdu_hex="0500")
    c = dict(a, crc_init_hex="123456", crc_init_alt_hex="123457", pdu_hex="0900")
    assert [d["crc_ok"] for d in BC.verify_links([a, b, c])] == [True, True, False]
    assert [d["crc_ok"] for d in BC.verify_links([a, dict(a)])] == [False, False]   # same content twice
    assert BC.verify_links([None, a])[0] is None


def _scene(packets, seed=1, n=400_000):
    """packets: (t0_us, pdu kwargs) on data channel 9 at 2422 MHz."""
    fs, fc = S.FS, 2440e6
    rng = np.random.default_rng(seed)
    bursts = []
    for t0, kw in packets:
        iq, _ = S.ble_conn_burst(AA, INIT, CH, rng=rng, **kw)
        bursts.append(dict(iq=iq, f_hz=F, t0_us=t0, bw_hz=1e6))
    y, _ = S.embed(S.noise_capture(n, rng), fs, fc, bursts, 20)
    return y, fs, fc


def test_exchange_is_verified():
    # central empty PDU, T_IFS 150 us, peripheral reply (NESN toggled) with a 2-byte payload
    y, fs, fc = _scene([(1000.0, dict(nesn=0)), (1230.0, dict(nesn=1, llid=2, payload=b"\x12\x34"))])
    em = [e for e in D.detect(y, fs, fc) if e.label == "ble_connection"]
    assert len(em) == 2
    assert all(e.decoded["aa"] == "50654AAD" and e.decoded["crc_init_hex"] == "ADF3B1" and e.decoded["crc_ok"]
               for e in em)
    assert sorted(e.decoded["pdu_len"] for e in em) == [0, 2]


def test_single_packet_is_not_claimed():
    y, fs, fc = _scene([(1000.0, dict(nesn=0))])
    assert not any(e.label == "ble_connection" for e in D.detect(y, fs, fc))


def test_random_gfsk_is_not_claimed():
    fs, fc = S.FS, 2440e6
    for sd in range(6):
        rng = np.random.default_rng(50 + sd)
        bursts = [dict(iq=S.gfsk_burst(1e6, 250e3, n_bits=n, rng=rng)[0], f_hz=F, t0_us=t, bw_hz=1e6)
                  for t, n in ((800.0, 90), (1100.0, 120), (1500.0, 90))]
        y, _ = S.embed(S.noise_capture(300_000, rng), fs, fc, bursts, 20)
        assert not any(e.label == "ble_connection" for e in D.detect(y, fs, fc))


def test_pipeline_label():
    from spectrum_intel.analyze import analyze_iq
    from spectrum_intel.decode.registry import plugins
    y, fs, fc = _scene([(1000.0, dict(nesn=0)), (1230.0, dict(nesn=1))])
    a = analyze_iq(y, fs, fc, plugins=plugins(enable=["rc_link"]))
    sig = [s for s in a.signals if s.features.get("decoder") == "rc_link"]
    assert [s.label for s in sig] == ["Bluetooth LE connection (AA 50654AAD)"]
    f = sig[0].decoded["fields"]["ble_connection"]
    assert f["access_addresses"] == ["50654AAD"] and f["crc_inits"] == ["ADF3B1"] and f["packets"] == 2
