"""Low-SNR drone video detection (research): a CP-OFDM link whose aggregate cyclic-prefix
evidence is confirmed over the whole capture but whose per-symbol bursts are below the segmentation floor (a far /
minimal-hardware drone) is reported as '... low SNR' instead of dropped. Guards digital_vtx/blind.emit_weak."""
import numpy as np

from spectrum_intel.receivers.digital_vtx import detector as D
from spectrum_intel.receivers.digital_vtx import plugin as P

FS, FC = 61.44e6, 5800e6


def _cpofdm(scs=30e3, bw=10e6, snr_db=20.0, dur=0.033, on_ms=1.5, off_ms=1.0, seed=0):
    rng = np.random.default_rng(seed)
    N = int(round(FS / scs)); cp = N // 16
    n = int(dur * FS); x = np.zeros(n, complex); k = 0
    use = np.abs((np.arange(N) - N // 2)) <= int(bw / scs) // 2
    while k < n - (N + cp):
        X = np.zeros(N, complex); X[use] = rng.choice([1, -1, 1j, -1j], use.sum())
        s = np.fft.ifft(np.fft.ifftshift(X)); s = np.concatenate([s[-cp:], s])
        x[k:k + len(s)] += s; k += len(s)
    on = ((np.arange(n) / FS) % ((on_ms + off_ms) * 1e-3)) < on_ms * 1e-3
    x *= on
    sig = np.sqrt(10 ** (snr_db / 10)) * x / np.sqrt(np.mean(np.abs(x[on]) ** 2) + 1e-12)
    noise = (rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)
    return (sig + noise).astype(np.complex64)


def test_strong_link_unchanged():
    # a clean CP-OFDM link (even at low SNR) still takes the normal path with resolved bursts
    em = [e for e in D.detect(_cpofdm(snr_db=6, seed=1), FS, FC) if e.family == "digital_vtx"]
    assert em and all(not e.features.get("low_snr") for e in em)
    assert em[0].features["n_bursts"] >= 3 and abs(em[0].features["scs_khz"] - 30) < 0.1


def test_weak_link_still_reported():
    # a link whose bursts segment no longer (-10 dB over the full 61.44 MHz, ~-2 dB in band) but whose CP evidence is
    # confirmed over the capture is still reported weak: its strong 1 ms windows vanish at lags 0.8-1.2 Tu
    # (blind.off_lag_evidence keeps it; it drops 'links' whose evidence is another emitter's envelope)
    em = [e for e in D.detect(_cpofdm(snr_db=-10, seed=9), FS, FC, {"herelink": False, "hdzero": False})
          if e.family == "digital_vtx"]
    low = [e for e in em if e.features.get("low_snr")]
    assert low and abs(low[0].features["scs_khz"] - 30) < 0.1


def test_noise_no_false_lowsnr():
    for s in range(4):
        r = np.random.default_rng(s)
        x = ((r.standard_normal(2_000_000) + 1j * r.standard_normal(2_000_000)) / np.sqrt(2)).astype(np.complex64)
        assert not any(e.features.get("low_snr") for e in D.detect(x, FS, FC) if e.family == "digital_vtx")


def test_lowsnr_label_and_technology():
    # the plugin renders a low_snr emission as a drone-video detection that says "low SNR"
    from spectrum_intel.api import contract as K
    from spectrum_intel.core.emission import Emission
    feats = dict(numerology="dji_o4_like", matches=[], role="drone", tu_us=33.33, symbol_us=35.68, cp_us=2.35,
                 cp_fraction=0.07, scs_khz=30.0, bw_mhz=1.4, carrier_mhz=5816.0, n_bursts=0, duty_cycle=None,
                 frame_period_ms=None, frame_contrast=0.0, symbol_grids=0, line_z=4.8, strong_windows=10,
                 acf_z=12.9, link_snr_db=13.1, cfo_frac_hz=0.0, low_snr=True,
                 tx_antennas={"tx_antennas": None}, system_candidates=[], band_context=None)
    e = Emission("digital_vtx", "ofdm_link_30kHz_lowsnr", 0.0, 32600.0, 5815.3, 5816.7, 5816.0, 13.1, 0.6,
                 features=feats)
    res = P.DigitalVtxDecoder().summarise([e], None)
    assert "drone video link-like" in res["label"] and res["label"].endswith("low SNR")
    assert K.technology(res["label"], "digital_vtx")[0] == "ofdm_data_link"


def test_strong_unsegmented_link_claims_no_role():
    # a whole-capture link at a high SNR that still has no burst segments (bench 2026-11-01: a Mini 4 Pro RC uplink
    # inside Wi-Fi ch 149 at 25.7 dB, a piece of a Microhard link at 34.6 dB): not "drone video, low SNR"
    from spectrum_intel.core.emission import Emission
    feats = dict(numerology="dji_o4_like", matches=[], role="drone", tu_us=33.28, symbol_us=35.72, cp_us=2.44,
                 cp_fraction=0.0732, scs_khz=30.05, bw_mhz=6.22, carrier_mhz=5745.4, n_bursts=0, duty_cycle=None,
                 frame_period_ms=None, frame_contrast=0.0, symbol_grids=0, line_z=20.7, strong_windows=17,
                 acf_z=15.5, link_snr_db=25.7, cfo_frac_hz=0.0, low_snr=True, unsegmented="short_or_hopping_bursts",
                 tx_antennas={"tx_antennas": None}, system_candidates=[], band_context=None)
    e = Emission("digital_vtx", "ofdm_link_30kHz_lowsnr", 0.0, 32600.0, 5742.3, 5748.5, 5745.4, 25.7, 0.45,
                 features=feats)
    res = P.DigitalVtxDecoder().summarise([e], None)
    assert res["label"].startswith("OFDM link-like (") and res["label"].endswith("short or hopping bursts")
    assert "video" not in res["label"]
