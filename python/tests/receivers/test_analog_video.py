#!/usr/bin/env python3
"""Line clock and low-SNR behaviour of the analog FM video field demodulator (analog_vtx FieldDemodulator).

  * line clock (H-PLL: every line's sync edge, robust straight-line fit): synthetic NTSC VTX
    (5.3 MHz deviation, an FPV-like picture, clock +2 ppm), the demodulator built 25 ppm off the
    true rate (a detector error / a drifted VTX): clean and 14 dB within 0.5 ppm, 6 dB within
    1 ppm, 3 dB within 3 ppm (the old fold-sharpness refit was 14-39 ppm off at any SNR);
  * noise: the sync-tip noise estimate grows as the SNR falls; the 3x3 median is on at 3 dB and
    off at 14 dB; at 0 dB colour is killed (color_killer "noise"), at 14 dB it is not;
  * the weak 1.2 GHz VTX (testdata/live/LIVE_ANALOG_VTX_1200MHz_weak): the line rate within 4 ppm of the
    detector's (the old refit: -31.9 for +2.1, a sheared picture), both fields; multipath equalised (sync-tip
    noise 0.81 -> ~0.11), median filtered, grey (its chroma is noise);
  * Wi-Fi bursts on a weak VTX (testdata/live/LIVE_ANALOG_VTX_PAL_5740MHz_wifi_burst): refilled, the hit lines from
    the other field; a weak VTX's field sync found by its level (LIVE_ANALOG_VTX_PAL_5740MHz_weak_level_vsync).

Usage: pytest -q tests/receivers/test_analog_video.py   (or run it as a script)
"""
from __future__ import annotations
import os

import numpy as np

from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.analog_vtx import detect, synth
from spectrum_intel.receivers.analog_vtx.video import NOISY, NOISY_COLOR, FieldDemodulator
from _data import DATA

FS = 61.44e6
FC = 1200e6
CLOCK_PPM = 2.0
WEAK = os.path.join(DATA, "live", "LIVE_ANALOG_VTX_1200MHz_weak", "LIVE_ANALOG_VTX_1200MHz_weak.sigmf-meta")


def _vtx(snr_db, seed, rate_err_ppm=0.0):
    rng = np.random.default_rng(seed)
    x, info = synth.synth_vtx(2_000_000, FS, 0.0, "ntsc", 5.3e6, CLOCK_PPM, rng=rng, return_info=True,
                              audio_hz=6.5e6)
    if snr_db is not None:
        half = info["bw99_hz"] / 2
        x = synth.embed(synth.awgn(len(x), rng), x, FS, FC, snr_db, (FC - half) / 1e6, (FC + half) / 1e6)[0]
    dm = FieldDemodulator(FC + info["mean_hz"], info["line_rate_hz"] * (1 + rate_err_ppm * 1e-6), "ntsc",
                          FC + info["sync_hz"], info["bw99_hz"])
    return dm.process(x, FS, FC)


def test_line_clock():
    for snr, tol in ((None, 0.5), (14.0, 0.5), (6.0, 1.0), (3.0, 3.0)):
        for seed in (1, 2, 3):
            fr = _vtx(snr, seed, rate_err_ppm=25.0)
            assert fr is not None, (snr, seed)
            err = fr.meta["line_rate_ppm"] - CLOCK_PPM
            assert abs(err) <= tol, (snr, seed, fr.meta)


def test_noise_and_killers():
    for seed in (1, 2):
        hi, mid, lo = (_vtx(s, seed) for s in (14.0, 3.0, 0.0))
        assert hi.meta["noise"] < mid.meta["noise"] < lo.meta["noise"], (seed, hi.meta, mid.meta, lo.meta)
        assert hi.meta["denoise"] is False and hi.meta["noise"] < NOISY, hi.meta
        assert mid.meta["denoise"] is True, mid.meta
        assert hi.rgb is not None and hi.meta.get("color_killer") is None, hi.meta
        assert lo.meta["noise"] > NOISY_COLOR and lo.rgb is None and lo.meta["color_killer"] == "noise", lo.meta


def test_weak_1200():
    x, fs, fc, _ = load_capture(WEAK)
    em = [e for e in detect(x, fs, fc) if e.family == "analog_vtx"]
    assert len(em) == 1 and em[0].label == "ntsc" and abs(em[0].center_mhz - 1199.84) < 0.5, em
    fr = FieldDemodulator.from_emission(em[0]).process(x, fs, fc)
    assert fr is not None and fr.meta["vsync"] and fr.image.shape == (480, 720), fr and fr.meta   # both fields
    assert abs(fr.meta["line_rate_ppm"] - em[0].features["line_rate_ppm"]) < 4, fr.meta
    # multipath on this weak VTX: the blind equaliser (EQ) takes the luma's sync-tip noise from 0.81 to ~0.11 (still
    # median filtered; its broad pulses sag above the line-sync tip: VBI_DEPTH); NTSC chroma comes from the slice as
    # received, still noise: grey (colour killer "noise")
    assert fr.meta["equalized"] is True and fr.meta["denoise"] is True and fr.meta["noise"] < 0.2, fr.meta
    assert fr.rgb is None and fr.meta["color_killer"] == "noise", fr.meta


def test_vbi_loose_and_dropout():
    """A field sync too noisy for the strict test (one half-line under 0.5) is found by the loose one;
    a long low run (the signal dropped out) is not a field sync."""
    import numpy as np
    from spectrum_intel.receivers.analog_vtx import video as V
    frac = np.zeros(600)
    frac[431:436] = [0.59, 0.5, 0.62, 0.58, 0.38]          # frame 4 of the 2026-12-01 PAL capture
    assert V.FieldDemodulator._vbi_loose(frac, 5) == [(215, 2)]
    frac[100:160] = 0.9                                      # a dropout: no quiet half-lines around any window
    assert V.FieldDemodulator._vbi_loose(frac, 5) == [(215, 2)]
    frac[300:305] = 0.3                                      # too weak
    assert V.FieldDemodulator._vbi_loose(frac, 5) == [(215, 2)]


def test_colour_hysteresis():
    """A colour VTX stays in colour on a weaker block once colour is on (BURST_HOLD), as a TV."""
    from spectrum_intel.receivers.analog_vtx import video as V
    rng = np.random.default_rng(1)
    x, info = synth.synth_vtx(2_000_000, FS, 0.0, "ntsc", 5.3e6, CLOCK_PPM, rng=rng, return_info=True, audio_hz=6.5e6)

    def demod():
        return FieldDemodulator(FC + info["mean_hz"], info["line_rate_hz"], "ntsc", FC + info["sync_hz"], info["bw99_hz"])
    fr = demod().process(x, FS, FC)
    assert fr.rgb is not None
    b = fr.meta["burst_field"]
    old = (V.BURST_MIN, V.BURST_HOLD)
    try:
        V.BURST_MIN, V.BURST_HOLD = b + 1.0, b - 1.0         # the same block, now "weak":
        dm = demod()
        assert dm.process(x, FS, FC).rgb is None             # off when colour was off,
        dm._color_on = True
        assert dm.process(x, FS, FC).rgb is not None         # on when colour was on
    finally:
        V.BURST_MIN, V.BURST_HOLD = old

TRAY = os.path.join(DATA, "live", "LIVE_ANALOG_VTX_PAL_5741MHz_blue_tray", "LIVE_ANALOG_VTX_PAL_5741MHz_blue_tray.sigmf-meta")


def test_pal_colour_truth():
    """A real PAL camera looking at a blue tray (top right) and orange objects (left): the V switch
    sign (ITU-R BT.470: +V on the lines whose burst is at +135 deg). With it inverted the tray was pink
    and the orange objects green, while the synthetic tests still passed (the synth had it inverted too)."""
    x, fs, fc, _ = load_capture(TRAY)
    em = [e for e in detect(x, fs, fc) if e.family == "analog_vtx"]
    assert len(em) == 1 and em[0].label == "pal", em
    fr = FieldDemodulator.from_emission(em[0]).process(x, fs, fc)
    assert fr is not None and fr.rgb is not None, fr and fr.meta
    tray = fr.rgb[60:180, 540:680].reshape(-1, 3).mean(0)
    orange = fr.rgb[150:240, 50:120].reshape(-1, 3).mean(0)
    assert tray[2] > 1.5 * tray[0] and tray[2] > 1.4 * tray[1], tray          # blue
    assert orange[0] > 1.5 * orange[2] and orange[1] > 1.5 * orange[2], orange  # orange/yellow: R, G >> B


WEAK_BURST = os.path.join(DATA, "live", "LIVE_ANALOG_VTX_PAL_5741MHz_weak_burst",
                          "LIVE_ANALOG_VTX_PAL_5741MHz_weak_burst.sigmf-meta")


def test_pal_weak_burst_swing():
    """A strong PAL VTX whose camera sends a half-amplitude burst behind a ringing sync edge: the field-burst
    ratio is 2.7 (grey before 2026-12-01), the PAL swing 0.87 keeps colour, and the tray (top left) is blue.
    A monochrome PAL VTX (synthetic, clean and noisy) has swing < 0.1 and stays grey."""
    x, fs, fc, _ = load_capture(WEAK_BURST)
    em = [e for e in detect(x, fs, fc) if e.family == "analog_vtx"]
    fr = FieldDemodulator.from_emission(em[0]).process(x, fs, fc)
    assert fr.meta["burst_swing"] > 0.6 and fr.rgb is not None, fr.meta   # field burst 2.7 (4.1 equalised)
    tray = fr.rgb[40:180, 160:300].reshape(-1, 3).mean(0)
    assert tray[2] > 1.4 * tray[0] and tray[2] > 1.2 * tray[1], tray
    for snr, seed in ((None, 1), (14.0, 2), (6.0, 3)):
        rng = np.random.default_rng(seed)
        x, info = synth.synth_vtx(2_000_000, FS, 0.0, "pal", 5.3e6, 2.0, rng=rng, return_info=True, color=False)
        if snr is not None:
            half = info["bw99_hz"] / 2
            x = synth.embed(synth.awgn(len(x), rng), x, FS, FC, snr, (FC - half) / 1e6, (FC + half) / 1e6)[0]
        fr = FieldDemodulator(FC + info["mean_hz"], info["line_rate_hz"], "pal", FC + info["sync_hz"],
                              info["bw99_hz"]).process(x, FS, FC)
        assert fr.rgb is None and fr.meta["burst_swing"] < 0.15, (snr, fr.meta)


RIPPLE = os.path.join(DATA, "live", "LIVE_ANALOG_VTX_PAL_5741MHz_ripple_sync", "LIVE_ANALOG_VTX_PAL_5741MHz_ripple_sync.sigmf-meta")


def test_strong_ripple_cancelled():
    """A strong drone DC-DC ripple (411 kHz) whose amplitude follows the load and which moves the camera's sync:
    before 2026-12-01 the canceller rejected it (peak-bin amplitude read low, blanking fit high), the ripple stayed
    on the sync tip, the noise read 0.17 and the 3x3 median blurred a clean picture. Now: cancelled, noise < 0.09."""
    x, fs, fc, _ = load_capture(RIPPLE)
    em = [e for e in detect(x, fs, fc) if e.family == "analog_vtx"]
    fr = FieldDemodulator.from_emission(em[0]).process(x, fs, fc)
    assert len(fr.meta["tones_hz"]) == 1 and abs(fr.meta["tones_hz"][0] - 411e3) < 1e3, fr.meta
    assert fr.meta["noise"] < NOISY and fr.meta["denoise"] is False and fr.rgb is not None, fr.meta


FLIGHT = os.path.join(DATA, "live", "LIVE_ANALOG_VTX_PAL_5740MHz_flight_multipath",
                      "LIVE_ANALOG_VTX_PAL_5740MHz_flight_multipath.sigmf-meta")


def test_flight_multipath_equalised():
    """A night flight block with multipath: the blind zero-phase equaliser engages (eq_db over EQ_GATE_DB) and the
    garish chroma (row-to-row colour swings of the road) drops by more than half; synthetic AWGN is left alone."""
    from scipy.ndimage import uniform_filter1d
    from spectrum_intel.receivers.analog_vtx import video as V
    x, fs, fc, _ = load_capture(FLIGHT)
    em = [e for e in detect(x, fs, fc) if e.family == "analog_vtx"]

    def bands(rgb):
        r, g, b = (rgb[300:540, 120:600, k].astype(float) for k in range(3))
        cr, cb = 0.5 * r - 0.419 * g - 0.081 * b, -0.169 * r - 0.331 * g + 0.5 * b
        m = np.stack([cr.mean(1), cb.mean(1)], 1)
        return float(np.sqrt(((m - uniform_filter1d(m, 61, axis=0, mode="nearest")) ** 2).sum(1).mean()))
    fr = FieldDemodulator.from_emission(em[0]).process(x, fs, fc)
    assert fr.meta["equalized"] is True and fr.meta["eq_db"] > 3, fr.meta
    assert fr.rgb is not None and fr.meta["denoise"] is False and fr.meta["vsync"], fr.meta
    try:
        V.EQ = False
        raw = FieldDemodulator.from_emission(em[0]).process(x, fs, fc)
    finally:
        V.EQ = True
    assert bands(fr.rgb) < 0.5 * bands(raw.rgb), (bands(fr.rgb), bands(raw.rgb))
    fr = _vtx(14.0, 1)
    assert fr.meta["equalized"] is False and fr.meta["eq_db"] < V.EQ_GATE_DB, fr.meta


WIFI = os.path.join(DATA, "live", "LIVE_ANALOG_VTX_PAL_5740MHz_wifi_burst", "LIVE_ANALOG_VTX_PAL_5740MHz_wifi_burst.sigmf-meta")
WEAK_LEVEL = os.path.join(DATA, "live", "LIVE_ANALOG_VTX_PAL_5740MHz_weak_level_vsync",
                          "LIVE_ANALOG_VTX_PAL_5740MHz_weak_level_vsync.sigmf-meta")


def test_wifi_burst_concealed():
    """Wi-Fi (channel 149) bursts 30-40 dB over a weak VTX: the hit samples are found (HIT_DB), refilled from 4 lines
    earlier and the hit lines left out of the frame; the bursts stay out of the equaliser's gate (its spread was 30 dB
    on the burst) and the field sync is found; the edges jitter ~2.4 us: the line rate is the detector's."""
    from spectrum_intel.receivers.analog_vtx import video as V
    x, fs, fc, _ = load_capture(WIFI)
    em = [e for e in detect(x, fs, fc) if e.family == "analog_vtx"]
    assert len(em) == 1 and em[0].label == "pal", em
    fr = FieldDemodulator.from_emission(em[0]).process(x, fs, fc)
    assert fr is not None and fr.meta["vsync"], fr and fr.meta
    assert 10 <= fr.meta["interference_lines"] <= 16, fr.meta
    assert fr.meta["eq_db"] < 10, fr.meta
    assert fr.meta["sync_jitter_us"] >= V.CLOCK_JIT_US, fr.meta
    assert abs(fr.meta["line_rate_ppm"] - em[0].features["line_rate_ppm"]) < 1, fr.meta


def test_weak_level_vsync():
    """A weak VTX whose field sync is seen only by its level (its blanking lines near sync level made the strict run
    test call it a dropout; the loose one wants quiet both sides): _vbi_level places the field; the line rate is
    the detector's (the free fit said -18 ppm against +22). The whole-pattern match (_vbi_match) finds it on its own.
    The equalised slice pulls its sync tip up to the porch: timed on the slice before the equaliser (was 1.9 us late:
    a dark frame, mean luma 0.13, the next sync on its right edge)."""
    from spectrum_intel.receivers.analog_vtx import video as V
    x, fs, fc, _ = load_capture(WEAK_LEVEL)
    em = [e for e in detect(x, fs, fc) if e.family == "analog_vtx"]
    assert len(em) == 1 and em[0].label == "pal", em
    fr = FieldDemodulator.from_emission(em[0]).process(x, fs, fc)
    assert fr is not None and fr.meta["vsync"] and fr.meta["field"] == 1, fr and fr.meta
    assert abs(fr.meta["line_rate_ppm"] - em[0].features["line_rate_ppm"]) < 1, fr.meta
    _bright(fr)
    old = V.FieldDemodulator._vbi_level
    try:
        V.FieldDemodulator._vbi_level = staticmethod(lambda lv, Lh: [])
        fr2 = FieldDemodulator.from_emission(em[0]).process(x, fs, fc)   # the whole-pattern match finds it alone
        assert fr2.meta["vsync"] and fr2.meta["field"] == 1, fr2.meta
    finally:
        V.FieldDemodulator._vbi_level = old
        V.VBI_MATCH = True


FLIGHT_WEAK = os.path.join(DATA, "live", "LIVE_ANALOG_VTX_PAL_5740MHz_flight_weak",
                           "LIVE_ANALOG_VTX_PAL_5740MHz_flight_weak.sigmf-meta")


def _bright(fr):
    """A weak frame timed right: not dark, and no next-line sync on its right edge."""
    im = fr.image.astype(float)
    assert im.mean() / 255 > 0.35, im.mean() / 255
    assert im[:, -40:].mean() > 0.6 * im[:, 300:400].mean(), (im[:, -40:].mean(), im[:, 300:400].mean())


def test_flight_weak():
    """A far VTX in flight, below the FM threshold (sync-tip noise ~0.5): the field sync from the whole pattern,
    5x5-median luma, grey, the line rate the detector's; the sync phase from the folded trailing edge (_sync_rise)
    does not move with noise (the leading-edge fit runs late below the threshold: synthetic noise on clean flight
    blocks, +0.53 us at 1 dB -> within 0.09 us). The equaliser pulls the sync tip up to the porch here: the line
    clock from the slice before it, checked by the blanking template (_blank_fit) (was 5 us late: mean luma 0.10)."""
    from spectrum_intel.receivers.analog_vtx import video as V
    x, fs, fc, _ = load_capture(FLIGHT_WEAK)
    em = [e for e in detect(x, fs, fc) if e.family == "analog_vtx"]
    assert len(em) == 1 and em[0].label == "pal", em
    fr = FieldDemodulator.from_emission(em[0]).process(x, fs, fc)
    assert fr is not None and fr.meta["vsync"] and fr.meta["field"] == 1, fr and fr.meta
    assert fr.meta["denoise"] and fr.rgb is None and fr.meta["noise"] > V.NOISY_HARD, fr.meta
    assert abs(fr.meta["line_rate_ppm"] - em[0].features["line_rate_ppm"]) < 1, fr.meta
    _bright(fr)
    # a weak picture, not noise; mid-grey as on a clean frame (the picture's 95th percentile at NOISY_WHITE_Q, not at
    # white: it was over-bright, mean 0.71, the sky clipped)
    assert fr.meta["picture_score"] > V.NO_PICTURE and "held_frame" not in fr.meta, fr.meta
    assert fr.image.mean() / 255 < 0.62, fr.image.mean()


def test_field_detail():
    """Picture or noise: the two fields' detail agrees on a picture (also with the parity one line off), not on
    noise; no second field -> None."""
    from spectrum_intel.receivers.analog_vtx import video as V
    rng = np.random.default_rng(5)
    N, W = 288, 720
    yy, xx = np.mgrid[0:2 * N, 0:W]
    img = 0.5 + 0.3 * np.sin(xx / 23.0) * np.cos(yy / 31.0) + 0.1 * (xx > 400)        # a frame, both fields
    fm = dict(pri=np.arange(N), sec=np.arange(N) + N)
    raster = np.r_[img[0::2], img[1::2]] + 0.15 * rng.standard_normal((2 * N, W))
    assert V._field_detail(raster, fm) > 0.5
    assert V._field_detail(raster, dict(pri=fm["pri"], sec=fm["sec"] + 1)) > 0.5     # parity one line off
    assert abs(V._field_detail(rng.standard_normal((2 * N, W)), fm)) < V.NO_PICTURE
    assert V._field_detail(raster, dict(pri=fm["pri"], sec=np.full(N, -1))) is None


def test_no_picture_hold():
    """No picture: the last frame held (HOLD_MAX in a row, marked), then the noise calmed to grey; a picture resets."""
    from spectrum_intel.receivers.analog_vtx import video as V
    dm = FieldDemodulator(5740e6, 15625.0, "pal")
    rng = np.random.default_rng(6)
    good = np.full((576, 720), 120, np.uint8)
    noise = lambda: rng.integers(0, 256, (576, 720)).astype(np.uint8)
    img, meta, _ = dm._no_picture(noise(), None, {"picture_score": 0.05})           # nothing to hold yet: calmed
    assert meta["held_frame"] is False and img.std() < 0.4 * 74 and abs(img.mean() - 127) < 3
    img, meta, _ = dm._no_picture(good.copy(), None, {"picture_score": 0.4})
    assert "held_frame" not in meta and (img == good).all()
    for _ in range(V.HOLD_MAX):
        img, meta, _ = dm._no_picture(noise(), None, {"picture_score": 0.05})
        assert meta["held_frame"] is True and (img == good).all()
    img, meta, _ = dm._no_picture(noise(), None, {"picture_score": 0.05})           # held long enough
    assert meta["held_frame"] is False
    dm._no_picture(good.copy(), None, {})                                           # clean frame (no score): kept
    img, meta, _ = dm._no_picture(noise(), None, {"picture_score": 0.05})
    assert meta["held_frame"] is True


def test_progressive_learnt_clean():
    """Interlaced or progressive is learnt only on clean blocks: two noisy field syncs of one parity on a weak
    block do not switch an interlaced VTX to progressive (2026-12-05 flight: stuck for the rest of the flight)."""
    dm = FieldDemodulator(5740e6, 15625.0, "pal")
    P12 = (dm.p["frame"] - 1) // 2
    dm._frame_map([(10, 1), (10 + P12, 2)], 600)
    assert dm._progressive is False
    fm = dm._frame_map([(10, 1), (10 + P12, 1)], 600, learn=False)
    assert dm._progressive is False and not fm["prog"]
    dm._frame_map([(10, 1), (10 + P12, 1)], 600)
    assert dm._progressive is True


def test_blank_fit():
    """A synthetic PAL line whose sync tip reads at the back porch (clicks far below the threshold), the clock 4.5 us
    late: the blanking template finds the line start; the sync trailing edge alone finds the porch's."""
    from spectrum_intel.receivers.analog_vtx import video as V
    ofs, T = 20e6, 64e-6
    t = np.arange(int(0.02 * ofs)) / ofs
    ph = (t - 10e-6) % T
    d = np.where(ph < 10.0e-6, -1.7e6, 0.3e6 + 1.0e6 * np.sin(ph * 2e5) ** 2)   # sync and porch at one level
    rng = np.random.default_rng(4)
    x = (d + rng.standard_normal(len(d)) * 0.8e6).astype(np.float32)
    sh = V.FieldDemodulator._blank_fit(x, ofs, 14.5e-6, T, 5.1e-6, 10.0e-6)
    assert sh is not None and abs(sh + 4.5e-6) < 0.2e-6, sh
    d2 = np.where(ph < 4.8e-6, -3.4e6, d)                                        # a real sync: it still finds it
    sh = V.FieldDemodulator._blank_fit((d2 + rng.standard_normal(len(d)) * 0.8e6).astype(np.float32), ofs, 11e-6, T,
                                       4.8e-6, 10.0e-6)
    assert sh is not None and abs(sh + 1e-6) < 0.1e-6, sh


def test_sync_rise_noise():
    """The folded sync trailing edge on a synthetic PAL line stays put under noise (the leading-edge fit drifts)."""
    from spectrum_intel.receivers.analog_vtx import video as V
    ofs, T = 20e6, 64e-6
    t = np.arange(int(0.02 * ofs)) / ofs
    ph = (t - 10e-6) % T
    d = np.where((ph >= 0) & (ph < 4.8e-6), -3.4e6, -1.7e6) + np.where(ph > 10.5e-6, 2.0e6 * np.sin(ph * 2e5) ** 2, 0)
    rng = np.random.default_rng(3)
    for sd in (0.0, 0.6e6, 1.2e6):
        r = V.FieldDemodulator._sync_rise((d + rng.standard_normal(len(d)) * sd).astype(np.float32), ofs, 10e-6, T)
        assert r is not None and abs(r[0] - 4.8e-6) < 0.1e-6, (sd, r)
    assert r[1] > V.RISE_GATE
    assert r[2] is not None and abs(r[2] - 10.5e-6) < 0.2e-6, r                   # the step into the picture


if __name__ == "__main__":
    test_line_clock(); test_noise_and_killers(); test_weak_1200(); test_vbi_loose_and_dropout(); test_colour_hysteresis()
    test_pal_colour_truth(); test_pal_weak_burst_swing(); test_strong_ripple_cancelled(); test_flight_multipath_equalised()
    test_wifi_burst_concealed(); test_weak_level_vsync(); test_flight_weak(); test_blank_fit(); test_sync_rise_noise()
    test_field_detail(); test_no_picture_hold(); test_progressive_learnt_clean()
    print("ok")
