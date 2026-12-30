"""DJI DroneID at low SNR (bench/lowsnr programme, research/lowsnr/notes_dji.md): the ZC-pair matched filter +
two-root verifier detects a synthetic burst at -12 dB in-band and reports nothing on noise alone."""
import numpy as np
import pytest

from spectrum_intel.core import common as C
from spectrum_intel.receivers.dji import detector as D, synth as DS
from spectrum_intel.receivers.rc_link import synth as RS

FS, FC = 61.44e6, 2440e6


def run(snr_db, seed, burst=True):
    rng = np.random.default_rng(seed)
    f_hz = FC + rng.uniform(-20e6, 20e6)
    x = RS.noise_capture(1 << 21, rng)
    if burst:
        b = DS.upsample(DS.droneid_burst(9, rng), 4)
        x, _ = RS.embed(x, FS, FC, [dict(t0_us=5000, f_hz=f_hz, iq=b, bw_hz=9e6)], snr_db)
    ch = D._FastChannelizer(C.Channelizer(x.astype(np.complex128), FS, []))
    return f_hz, D.detect_droneid(ch, x, FS, FC, D._SNR(x, FS, FC), 28e6, decode=False)


@pytest.mark.parametrize("seed", [0, 1])
def test_droneid_minus12db(seed):
    f_hz, em = run(-12.0, seed)
    assert len(em) == 1, [(e.start_us, e.center_mhz) for e in em]
    e = em[0]
    assert abs(e.start_us - 5000) < 3 and abs(e.center_mhz - f_hz / 1e6) < 0.01
    assert e.features["sync"] == "zc_matched_filter"  # below the classic ZC test


@pytest.mark.parametrize("seed", [10, 11, 12])
def test_droneid_noise_only(seed):
    assert run(0.0, seed, burst=False)[1] == []
