"""False-unknown cleanup (2026-12-16; live testdata LIVE_FLRC_1M3_2440MHz / LIVE_FLRC_1M3_IDLE_2440MHz): receiver
copies of a strong signal (IQ image, 2nd-order product), sidebands / skirts / band-edge pieces absorbed by the
decoded signal, capture-end blips and band-edge noise to weak_detections."""
from spectrum_intel import analyze as A
from spectrum_intel.classify import rules
from spectrum_intel.detect import artifacts
from spectrum_intel.model import Box, Signal
from spectrum_intel.report.writer import is_weak

FC = 2440e6


def sig(f0, f1, snr, times, peak=None, decoder=None, status="not_possible", kind="burst"):
    s = Signal(bursts=[Box(t0, t1, f0, f1, peak if peak is not None else snr, snr, "coarse", kind=kind)
                       for t0, t1 in times], f0=f0, f1=f1, snr_db=snr)
    if decoder:
        s.features["decoder"] = decoder
    s.decoded = {"status": status, "reason": "", "method": "x" if status != "not_possible" else None,
                 "steps": [], "fields": {}}
    return s


BLE_T = [(1.9e-3, 2.24e-3), (24.47e-3, 24.8e-3)]


def test_second_order_products_and_image_of_a_strong_advert():
    ble = sig(2425.4e6, 2426.6e6, 60.2, BLE_T, decoder="rc_link", status="success")
    p_lo = sig(2411.2e6, 2412.8e6, 6.1, BLE_T)                                         # fc - 2 x 14 MHz
    p_hi = sig(2467.1e6, 2468.9e6, 7.2, BLE_T)                                         # its mirror
    dec = sig(2411.3e6, 2412.7e6, 9.4, BLE_T[:1], decoder="rc_link", status="success")  # CRC-decoded copy
    img = sig(2453.4e6, 2454.6e6, 23.5, BLE_T)
    other = sig(2412.0e6, 2413.0e6, 6.0, [(10e-3, 11e-3)])                            # other timing: real
    sigs = [ble, p_lo, p_hi, dec, img, other]
    changed = artifacts.flag_mirrors_and_products(sigs, FC, 29.18e6)
    assert {id(s) for s in changed} == {id(p_lo), id(p_hi), id(dec), id(img)}
    assert p_lo.features["intermod_order"] == 2 and p_hi.features["intermod_order"] == -2
    assert "iq_image" in img.flags and "receiver_intermod" in dec.flags and not other.flags
    rules.classify(p_lo)
    assert p_lo.label == "2nd-order product (receiver artifact)"


def test_edge_image_needs_only_8_db():
    wifi = sig(2401e6, 2423e6, 25.2, [(11.0e-3, 12.2e-3)], decoder="wifi_dsss", status="success")
    edge = sig(2468.9e6, 2470.7e6, 10.2, [(11.0e-3, 12.2e-3)])                           # 15 dB down, outer 10 %
    mid = sig(2456.9e6, 2458.7e6, 14.0, [(11.0e-3, 12.2e-3)])                            # 11 dB down, mid band
    artifacts.flag_mirrors_and_products([wifi, edge, mid], FC, 29.18e6)
    assert "iq_image" in edge.flags and not mid.flags


def test_sideband_skirt_and_edge_piece_are_absorbed():
    dwell = [(13.94e-3 + i * 1.057e-3, 13.94e-3 + i * 1.057e-3 + 0.93e-3) for i in range(4)]
    flrc = sig(2449.74e6, 2451.28e6, 35.0, dwell, decoder="rc_link", status="success")
    side = sig(2448.79e6, 2449.45e6, 10.6, [(13.9e-3, 18.1e-3)])
    weak_far = sig(2445.0e6, 2445.6e6, 10.6, [(13.9e-3, 18.1e-3)])                       # > one width away
    ble = sig(2425.39e6, 2426.66e6, 60.2, BLE_T, decoder="rc_link", status="success")
    skirt = Signal(bursts=[Box(1.75e-3, 2.55e-3, 2420.7e6, 2429.9e6, 65.2, 47.9, "coarse"),
                           Box(3.32e-3, 4.18e-3, 2422.1e6, 2429.0e6, 9.1, 0.4, "coarse"),
                           Box(24.27e-3, 25.87e-3, 2420.5e6, 2432.5e6, 65.3, 47.6, "coarse")],
                   f0=2420.71e6, f1=2429.89e6, snr_db=46.4)
    wifi = sig(2401e6, 2423e6, 25.2, [(11.02e-3, 12.17e-3), (21.26e-3, 22.41e-3)], decoder="wifi_dsss")
    piece = sig(2409.25e6, 2412.01e6, 21.0, [(11.0e-3, 12.1e-3), (21.2e-3, 22.4e-3)])
    piece.flags = ["truncated_at_capture_edge"]
    taken = A._absorb([flrc, ble, wifi], [side, weak_far, skirt, piece], 32.55e-3)
    got = {k: [id(e) for e in v] for k, v in taken.items()}
    assert got.get(0) == [id(side)] and got.get(1) == [id(skirt)] and got.get(2) == [id(piece)]


def _rep_sig(t0, t1, snr, kinds=("burst",), flags=()):
    return {"decoded": {"status": "not_possible"}, "detection": {"kinds": list(kinds)}, "flags": list(flags),
            "snr_db": snr, "t_start_s": t0, "t_end_s": t1}


def test_weak_rules():
    d = 32.552e-3
    assert is_weak(_rep_sig(32.0e-3, 32.53e-3, 6.3), d)                     # capture-end blip
    assert not is_weak(_rep_sig(10e-3, 10.5e-3, 6.3), d)                    # mid-capture: kept
    assert not is_weak(_rep_sig(32.0e-3, 32.53e-3, 9.5), d)                 # strong at the end: kept
    assert is_weak(_rep_sig(0, d, 4.8, ("continuous",), ["truncated_at_capture_edge"]), d)
    assert not is_weak(_rep_sig(0, d, 4.8, ("continuous",)), d)             # always-on inside the band: kept


def test_timed_piece_follows_the_frames_in_the_iq():
    """CDRF Anafi 2026-12-20: a clipped Wi-Fi channel cut at the capture edge leaves narrow boxes beside it whose
    fine-spectrogram times are smeared (0.1 ms frame -> 2.5 ms box). The IQ decides: a piece that is on only during
    the frames is the channel's; a narrowband emitter that also sends between them is not; a continuous box cut at
    the capture edge inside the channel is its occupancy."""
    import numpy as np
    fs, fc, n = 20e6, 2408e6, 600_000                       # 30 ms
    rng = np.random.default_rng(1)
    t = np.arange(n) / fs
    x = (rng.standard_normal(n) + 1j * rng.standard_normal(n)) * 0.01
    frames = [(2.0e-3 + i * 3.1e-3, 2.0e-3 + i * 3.1e-3 + 0.2e-3) for i in range(9)]       # 6 % on air
    on = np.zeros(n, bool)
    for a, b in frames:
        on |= (t >= a) & (t < b)
    wide = np.fft.ifft(np.where((np.abs(np.fft.fftfreq(n, 1 / fs) - 3.5e6) < 7.4e6), np.fft.fft(
        rng.standard_normal(n) + 1j * rng.standard_normal(n)), 0))
    x += np.where(on, wide / np.std(wide), 0)               # the frames, 2401-2416 MHz
    x += np.where(on, 0.02 * np.exp(2j * np.pi * -9.0e6 * t), 0)                  # 2399.0 MHz, only with frames
    other_on = (t >= 4.0e-3) & (t < 6.6e-3)                                        # covers the 5.1 ms frame
    x += np.where(other_on, 0.02 * np.exp(2j * np.pi * -7.5e6 * t), 0)             # 2400.5 MHz, independent
    wifi = sig(2401.1e6, 2415.9e6, 12.0, frames, decoder="wifi", status="success")
    piece = sig(2398.95e6, 2399.05e6, 15.0, [(4.6e-3, 7.1e-3)])                    # smeared over the 5.1 ms frame
    indep = sig(2400.45e6, 2400.55e6, 15.0, [(4.0e-3, 6.6e-3)])
    occ = sig(2406.6e6, 2418.0e6, 6.0, [(0.0, 30e-3)], kind="continuous")
    occ.flags = ["truncated_at_capture_edge"]
    assert not A._absorb([wifi], [piece, indep], 30e-3)                           # box times alone: neither
    taken = A._absorb([wifi], [piece, indep, occ], 30e-3, iq=x.astype(np.complex64), fs=fs, fc=fc)
    assert [id(e) for e in taken.get(0, [])] == [id(piece), id(occ)]
