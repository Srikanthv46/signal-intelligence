"""Receiver artifacts that look like signals: LO leakage at DC, IQ-imbalance
images, ADC clipping."""
from __future__ import annotations

import numpy as np

from ..core import spurs
from ..model import Signal

ADC_FULL_SCALE = 2048.0          # AD936x 12-bit, as written by signal-vault (raw counts)


def clipping(x: np.ndarray, full_scale: float = ADC_FULL_SCALE) -> dict:
    a = np.maximum(np.abs(x.real), np.abs(x.imag))
    peak = float(a.max())
    # raw counts if the peak is in the ADC range; else assume normalised [-1, 1]
    fs_ = full_scale if peak > 4 else 1.0
    # raw counts reach full_scale - 1 (2047); normalised samples reach ~1.0
    frac = float(np.mean(a >= 0.995 * (fs_ - 1 if fs_ > 1 else fs_)))
    rms = float(np.sqrt(np.mean(np.abs(x) ** 2)))
    return {"peak_abs": round(peak, 1), "full_scale": fs_, "clipped_fraction": frac,
            "clipping": frac > 1e-6,
            "rms_dbfs": round(20 * np.log10(rms / fs_ + 1e-12), 1)}


def flag_lo_leakage(sigs: list[Signal], fc: float, df_fine: float):
    for s in sigs:
        if s.bw <= 6 * df_fine + 1 and abs(s.fc - fc) <= 2 * df_fine:
            s.flags.append("lo_leakage")


def flag_receiver_spurs(sigs: list[Signal], lines: list[dict], fs: float, ppm: float | None,
                        max_bw: float = 25e3):
    """Mark detections of the receiver's own lines (core.spurs.receiver_lines): a narrow detection on a line is
    flagged receiver_spur; a wider one that contains a line only records it."""
    for s in sigs:
        if s.flags:
            continue
        on = [ln for ln in lines if s.f0 - 1e3 <= ln["freq_hz"] <= s.f1 + 1e3]
        if not on:
            continue
        ln = max(on, key=lambda x: x["peak_db"])
        if s.bw <= max_bw:
            s.flags.append("receiver_spur")
            s.features.update(spur_kind=ln["kind"], spur_freq_hz=ln["freq_hz"], spur_sample_rate_hz=fs)
            if ln["harmonic"]:
                s.features["spur_harmonic"] = ln["harmonic"]
            if ln["kind"] == "reference_locked":
                s.features["spur_receiver_ppm"] = round(float(ppm), 2)
        else:
            s.features["contains_receiver_spur_hz"] = [x["freq_hz"] for x in on]


def flag_iq_images(sigs: list[Signal], fc: float, min_rej_db: float = 15.0):
    """An image is the mirror (2fc - f) of a stronger signal with the same burst
    timing, at least min_rej_db weaker (AD936x image rejection is ~40-50 dB, so
    only very strong emitters leave visible images)."""
    for s in sigs:
        if "lo_leakage" in s.flags:
            continue
        m0, m1 = 2 * fc - s.f1, 2 * fc - s.f0
        for o in sigs:
            if o is s or o.snr_db - s.snr_db < min_rej_db:
                continue
            fov = max(0.0, min(m1, o.f1) - max(m0, o.f0))
            if fov < 0.6 * max(s.bw, 1.0):
                continue
            tov = sum(max(0.0, min(a.t1, b.t1) - max(a.t0, b.t0)) for a in s.bursts for b in o.bursts)
            if tov >= 0.7 * sum(b.t1 - b.t0 for b in s.bursts):
                s.flags.append("iq_image")
                s.features["image_of_f_center_hz"] = round(o.fc)
                break


def group_images(sigs: list[Signal]) -> list[Signal]:
    """One artifact entry per mirrored source instead of one per fragment."""
    keep, groups = [], {}
    for s in sigs:
        if "iq_image" in s.flags:
            groups.setdefault(s.features.get("image_of_f_center_hz"), []).append(s)
        else:
            keep.append(s)
    for src, g in groups.items():
        if len(g) == 1:
            keep.append(g[0])
            continue
        m = Signal(bursts=[b for x in g for b in x.bursts], f0=min(x.f0 for x in g), f1=max(x.f1 for x in g),
                   snr_db=max(x.snr_db for x in g))
        m.flags = ["iq_image"]
        m.features["image_of_f_center_hz"] = src
        m.features["n_fragments"] = len(g)
        m.detection = dict(g[0].detection, n_bursts=len(m.bursts),
                           description=f"{len(g)} energy fragments mirrored about the LO from the signal at "
                                       f"{src / 1e6:.3f} MHz, merged into one artifact entry")
        keep.append(m)
    return keep


# Final pass over every reported signal (receiver-defined and energy), bench 2026-12-16 (testdata/live/
# LIVE_FLRC_1M3_2440MHz, LIVE_FLRC_1M3_IDLE_2440MHz): a 60 dB BLE advert at -14 MHz from the LO left its IQ image
# (+14 MHz, ~38 dB down) and copies at -28 / +28 MHz (2 x its LO offset and that mirror, 48-54 dB down) with its
# burst timing; rc_link even CRC-decoded the -28 MHz copy as a second advert. A Wi-Fi ch1 burst at the band edge
# (-29.4 MHz) left a mirror only 11 dB down: image rejection falls off at the edge of the analog band.
IMAGE_REJ_DB = 15.0            # an IQ image is >= this much weaker than its source
IMAGE_REJ_EDGE_DB = 8.0        # ... within the outer EDGE_FRAC of the usable half band
EDGE_FRAC = 0.9
PRODUCT_REJ_DB = 25.0          # a 2nd-order product (2 x the source's LO offset, or its mirror) is >= this much weaker
PRODUCT_TIME_PAD_S = 60e-6


def _time_cover(s: Signal, o: Signal, pad: float = PRODUCT_TIME_PAD_S) -> float:
    on = sum(b.t1 - b.t0 for b in s.bursts)
    if on <= 0:
        return 0.0
    cov = sum(max(0.0, min(b.t1, x.t1 + pad) - max(b.t0, x.t0 - pad)) for b in s.bursts for x in o.bursts)
    return min(cov / on, 1.0)


def _each_overlaps(s: Signal, o: Signal, pad: float = PRODUCT_TIME_PAD_S) -> bool:
    """Every burst of s overlaps a burst of o: the weak copy's energy box smears each 0.34 ms advert copy into a
    0.5-2.4 ms burst (HOLI 2026-12-17), so its covered share can stay < 0.7 while every burst is the source's."""
    return bool(s.bursts) and all(_hits(b, o, pad) for b in s.bursts)


def _hits(b, o: Signal, pad: float = PRODUCT_TIME_PAD_S) -> bool:
    """Burst b overlaps a burst of o (+- pad)."""
    return any(min(b.t1, x.t1 + pad) > max(b.t0, x.t0 - pad) for x in o.bursts)


def flag_mirrors_and_products(sigs: list[Signal], fc: float, half_band: float) -> list[Signal]:
    """Mark the receiver's copies of a much stronger signal (same burst timing) among the reported signals:
    - IQ image (2fc - f), only on signals no decoder explained: >= IMAGE_REJ_DB weaker (IMAGE_REJ_EDGE_DB in the
      outer part of the band, where image rejection degrades);
    - 2nd-order product at fc + k x (f_src - fc), k = +2 / -2 (the baseband 2nd harmonic and its mirror), on any
      signal, decoded or not: >= PRODUCT_REJ_DB weaker, centre within max(half the source width, 0.3 MHz) of it.
    Returns the signals whose label must be redone (rules.classify)."""
    real = [o for o in sigs if not set(o.flags) & {"lo_leakage", "iq_image", "receiver_spur", "receiver_intermod"}]
    changed = []
    for s in sigs:
        if set(s.flags) & {"lo_leakage", "iq_image", "receiver_spur", "receiver_intermod", "lo_harmonic_response"}:
            continue
        if not s.bursts:
            continue
        best = None
        for o in real:
            if o is s or o.snr_db is None or s.snr_db is None:
                continue
            gap = o.snr_db - s.snr_db
            off = o.fc - fc
            # a receiver copy carries the source's packets, so it decodes as the same protocol: a packet decoded
            # (success) under another label is its own emitter (OLEE2 2026-12-17: AFHDS 2A and XN297 packets 1 MHz
            # off the k = -2 spot of a 1 ms-periodic ESB link, which every short packet overlaps in time)
            other = s.decoded.get("status") == "success" and o.label != "unknown" and s.label != o.label
            for k in (2, -2):
                if gap < PRODUCT_REJ_DB or abs(off) < 1e6 or other:
                    continue
                f_k = fc + k * off
                if abs(s.fc - f_k) <= max(0.5 * o.bw, 0.3e6) and s.bw <= 3 * o.bw + 0.5e6 \
                        and (_time_cover(s, o) >= 0.7 or _each_overlaps(s, o)):
                    if best is None or o.snr_db > best[0].snr_db:
                        best = (o, k)
            if best is None and s.decoded.get("status", "not_possible") == "not_possible" \
                    and not s.features.get("decoder"):
                rej = IMAGE_REJ_EDGE_DB if abs(s.fc - fc) >= EDGE_FRAC * half_band else IMAGE_REJ_DB
                m0, m1 = 2 * fc - s.f1, 2 * fc - s.f0
                fov = max(0.0, min(m1, o.f1) - max(m0, o.f0))
                # the weak mirror's energy box is often wider than the decoded source (HOLI 2026-12-17: 2.2 MHz box
                # mirroring a 1.05 MHz BLE advert): a mirrored centre on the source counts as for the products
                centred = abs(2 * fc - s.fc - o.fc) <= max(0.5 * o.bw, 0.3e6) and s.bw <= 3 * o.bw + 0.5e6
                if gap >= rej and (fov >= 0.6 * max(s.bw, 1.0) or centred) and \
                        (_time_cover(s, o) >= 0.7 or (centred and _each_overlaps(s, o))):
                    best = (o, -1)
        if best is None and s.decoded.get("status", "not_possible") == "not_possible" and not s.features.get("decoder"):
            # one image box can mirror several sources on the same channel (OLEE2 2026-12-17: a 44 dB ESB link and
            # 57 dB BLE adverts at 2426 MHz, one 2.5 MHz box at 2454 MHz): every burst overlaps one of theirs
            rej = IMAGE_REJ_EDGE_DB if abs(s.fc - fc) >= EDGE_FRAC * half_band else IMAGE_REJ_DB
            grp = [o for o in real if o is not s and o.snr_db is not None and s.snr_db is not None
                   and o.snr_db - s.snr_db >= rej and abs(2 * fc - s.fc - o.fc) <= max(0.5 * o.bw, 0.3e6)
                   and s.bw <= 3 * o.bw + 0.5e6]
            if len(grp) >= 2 and all(any(_hits(b, o) for o in grp) for b in s.bursts):
                best = (max(grp, key=lambda o: o.snr_db), -1)
        if best is None:
            continue
        o, k = best
        if k == -1:
            s.flags.append("iq_image")
            s.features["image_of_f_center_hz"] = round(o.fc)
        else:
            s.flags.append("receiver_intermod")
            s.features.update(intermod_of_f_center_hz=round(o.fc), intermod_order=k,
                              intermod_rejection_db=round(o.snr_db - s.snr_db, 1))
        changed.append(s)
    return changed
