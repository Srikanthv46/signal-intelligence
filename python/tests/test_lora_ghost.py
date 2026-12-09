"""LoRa chirp ghosts: a packet also correlates in the sub-bands up to one BW away (a chirp shifted in frequency is the
same chirp shifted in time); detector._dedup drops those copies (bench 2026-12-08, ELRS 2.4 GHz SF7 812.5 kHz)."""
import numpy as np

from spectrum_intel.core.emission import Emission
from spectrum_intel.receivers.rc_link import detector as D, synth as S

BW = 812.5e3


def _em(f_mhz, t0, t1, strength, preamble_only=False, sf=7, bw=BW):
    feats = dict(modulation="lora", sf=sf, bw_hz=bw)
    if preamble_only:
        feats.update(sfd_found=False, stage1_ratio=strength)
    else:
        feats.update(preamble_ratio=strength)
    return Emission(family="lora", label="lora", start_us=t0, end_us=t1, f_lo_mhz=f_mhz - bw / 2e6,
                    f_hi_mhz=f_mhz + bw / 2e6, center_mhz=f_mhz, features=feats)


def test_bench_ghosts_dropped():
    # the two ghosts of the bench capture: a walked copy at -BW/2 (10x weaker), a preamble copy at +BW (7x weaker)
    ems = [_em(2427.4106, 3133, 8529, 843), _em(2427.0033, 3527, 8607, 84),
           _em(2417.2270, 30089, 32137, 2637, True), _em(2418.0395, 30089, 31980, 375, True)]
    assert [e.center_mhz for e in D._dedup(ems)] == [2427.4106, 2417.2270]


def test_real_neighbours_kept():
    # similar strength within one BW (a collision, not a copy), a neighbour beyond 1.02 BW, another SF, other times
    ems = [_em(2427.41, 3000, 8500, 800), _em(2427.00, 3100, 8600, 400),
           _em(2428.40, 3000, 8500, 50),
           _em(2427.90, 3000, 8500, 50, sf=8),
           _em(2427.00, 20000, 25000, 50)]
    assert len(D._dedup(ems)) == 5


def test_synthetic_packet_one_detection():
    rng = np.random.default_rng(7)
    fs, fc = 7.68e6, 2440e6
    x = S.noise_capture(1 << 18, rng)
    iq, _ = S.lora_packet(7, BW, n_pre=12, n_payload=16, iq_invert=True, cfo_hz=10e3, fs=fs, rng=rng)
    y, _ = S.embed(x, fs, fc, [dict(t0_us=3000, f_hz=fc + 1.0e6, iq=iq, bw_hz=BW)], 10)
    ems = D.detect_lora(np.fft.fft(y), fs, fc, bws=[(BW, [7])])
    assert len(ems) == 1, [(e.label, e.center_mhz, e.features.get("preamble_ratio")) for e in ems]
    assert abs(ems[0].center_mhz - (fc + 1.0e6 + 10e3) / 1e6) < 0.05
