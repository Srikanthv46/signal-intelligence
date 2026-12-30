"""ExpressLRS Gemini (bench 2026-12-09, bench/elrs_gemini): a two-radio transmitter sends each packet on channel i and,
at the same instant, on (i + N/2) mod N. The twin is decoded on the decoded copy's SFD time (_elrs_gemini), both are
marked, and an FEC-clean packet no rule verifies is shown unverified (_elrs_unverified). Also: hop recovery no longer
fails on a preamble-only detection (no carrier) next to a SYNC packet."""
import numpy as np

from spectrum_intel.core.emission import Emission
from spectrum_intel.receivers.rc_link import detector as D, elrs as E, synth as S

RC = bytes.fromhex("340002f83f8078ab")        # bench 2440MHz_CONTROL_ONLY 131655_887, both copies


def _gemini_capture(seed=3):
    band, sf, bw, cw, pre, pl, hop, ival = D.ELRS_LORA["2g4_50hz"]
    rng = np.random.default_rng(seed)
    fs, fc = 46.08e6, 2439.4e6
    x = S.noise_capture(1 << 20, rng)
    sym = S.lora_li_symbols(RC, sf, cw)
    bursts = []
    for ch, snr in ((19, 18), (59, 12)):                 # the second radio 6 dB weaker, as on the bench
        f = (2400.4e6 + ch * 1e6) * (1 + 6.6e-6)
        iq, _ = S.lora_packet(sf, bw, n_pre=pre, payload=sym, sync_word=0x12, iq_invert=True,
                              cfo_hz=0.0, fs=fs, rng=rng, phase=0.0)
        bursts.append(dict(t0_us=2000.0, f_hz=f, iq=iq, bw_hz=bw))
    y, _ = S.embed(x, fs, fc, bursts, [18, 12])
    return y, fs, fc


def test_gemini_twin_found_when_the_blind_search_misses_it():
    y, fs, fc = _gemini_capture()
    X = np.fft.fft(y)
    ems = D.detect_lora(X, fs, fc)
    first = [e for e in ems if e.features.get("elrs_channel") == ("ISM2G4", 19) and D._elrs_ota_ok(e)]
    assert len(first) == 1
    # drop whatever the blind search found at the twin channel: the guided decode must recover it
    rest = [e for e in ems if abs(e.center_mhz - 2459.4) > 1.0]
    out = D._elrs_gemini(rest, X, fs, fc)
    twin = [e for e in out if e.features.get("elrs_channel") == ("ISM2G4", 59)]
    assert len(twin) == 1 and D._elrs_ota_ok(twin[0])
    assert abs(twin[0].center_mhz - 2459.4 * (1 + 6.6e-6)) < 0.01
    for e, other in ((first[0], 59), (twin[0], 19)):
        assert e.features["gemini_pair_channel"] == other and e.features["gemini_payload_match"] is True


def test_gemini_pair_decoded_and_marked_in_detect():
    y, fs, fc = _gemini_capture()
    em = [e for e in D.detect(y, fs, fc) if (e.decoded or {}).get("protocol") == "ExpressLRS"]
    assert sorted(e.features["elrs_channel"][1] for e in em) == [19, 59]
    for e in em:
        d = e.decoded
        # SF8 50 Hz is an SX1280 rate: since 2026-12-21 its IQ-polarity sign is measured, so one packet gets its role
        # (the bench capture is CONTROL_ONLY): odd slot -> control
        assert d["payload_hex"] == RC.hex() and d["crc_basis"] == "single" and d["crc_ok"] is None
        assert d["role"] == "control" and d["role_certainty"] == "high" and d["gemini"]["payload_match"] is True
        assert d["fields"]["kind"] == "RC data"


def test_unverified_type1_keeps_data_fields():
    e = Emission(family="rc_fhss", label="elrs_lora_sf8_bw812.5k", start_us=0, end_us=1, f_lo_mhz=0, f_hi_mhz=1,
                 center_mhz=2419.4, features=dict(modulation="lora", elrs_ota_candidates=[dict(
                     modes=["2g4_50hz"], payload_hex="01507f830d00a100", cr="4/8 LI", fec_corrected=0, init=0x2700,
                     bits=14)]))
    D._elrs_unverified([e], set())
    assert e.decoded["crc_basis"] == "unverified" and e.decoded["fields"]["kind"] == "data"


def test_hop_recovery_skips_preamble_only_detections(monkeypatch):
    seen = []
    monkeypatch.setattr(E, "recover_hops", lambda d, t, i, ival, hop, n, pk: seen.append(pk) or None)
    s = Emission(family="rc_fhss", label="elrs_lora_sf7_bw812.5k", start_us=0, end_us=1, f_lo_mhz=0, f_hi_mhz=1,
                 center_mhz=2419.4, decoded=dict(protocol="ExpressLRS", packet_type="SYNC", crc_ok=True),
                 features=dict(modulation="lora", sf=7, bw_hz=812.5e3, elrs_modes=["2g4_150hz"],
                               f_carrier_hz=2419.4e6))
    pre = Emission(family="rc_fhss", label="elrs_like_lora_preamble_sf7_bw812.5k", start_us=5, end_us=6,
                   f_lo_mhz=0, f_hi_mhz=1, center_mhz=2430.4,
                   features=dict(modulation="lora", sf=7, bw_hz=812.5e3, sfd_found=False))
    D._elrs_hops([s, pre])                               # raised KeyError: 'f_carrier_hz' before
    assert seen and all(pk == [] for pk in seen)
