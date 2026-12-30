"""One snapshot end to end: detect -> features -> decode -> classify -> report."""
from __future__ import annotations

import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .classify import rules
from .decode import registry
from .decode.base import DecodeContext, Decoder
from .core import spurs
from .core.bands_india import BANDS
from .detect import artifacts
from .detect.merge import merge_pulse_trains
from .detect.pipeline import DetectResult, detect
from .core import parallel
from .core.dsp import Channelizer
from .features import measure
from .io.sigmf import Capture, load
from .model import ARTIFACT_FLAGS, Signal
from .sweep import SweepContext


@dataclass
class Analysis:
    cap: Capture
    det: DetectResult
    signals: list[Signal]
    quality: dict
    label_check: dict | None                            # centre-frequency label check by a plugin (BLE adverts)
    timings: dict = field(default_factory=dict)
    extras: dict = field(default_factory=dict)          # report-level additions from plugins (e.g. emitters)
    plugins: list = field(default_factory=list)         # the plugins that ran (finalize_report hooks)


SHARE_MIN = 0.9            # a box whose above-floor power lies >= this share inside receiver signals is theirs
SHARE_MARGIN_HZ = 0.5e6    # band margin for a receiver signal's skirts


def _energy_share(e: Signal, receivers: list[Signal], C, floor_db, pad: float):
    """(receiver index, share) for a burst energy box: the share of its above-floor coarse-STFT power (its band, its
    burst frames) in cells inside some receiver signal's band (+- SHARE_MARGIN_HZ, +- its width when it is >= 15 dB
    stronger than the box) and burst times (+- pad), and the
    receiver holding most of it (first in list order per cell). HOLI 2026-12-17: the energy detector grew a 0.44 ms
    Wi-Fi frame into 3.8 ms boxes through the weak traffic after it, and merged a BLE advert with it into one box."""
    if C is None or not e.bursts:
        return None, 0.0
    fi = np.flatnonzero((C.f >= e.f0) & (C.f <= e.f1))
    if not len(fi):
        return None, 0.0
    tt = C.t + 0.5 * C.nfft / C.fs
    ti = np.zeros(len(tt), bool)
    for b in e.bursts:
        ti |= (tt >= b.t0) & (tt <= b.t1)
    ti = np.flatnonzero(ti)
    if not len(ti):
        return None, 0.0
    p = np.clip(C.P[np.ix_(ti, fi)].astype(np.float64) - 10 ** (np.asarray(floor_db)[fi] / 10), 0, None)
    tot = float(p.sum())
    if tot <= 0:
        return None, 0.0
    owner = np.full(p.shape, -1, np.int64)
    for k, r in enumerate(receivers):
        # a much stronger signal's skirts reach further: one signal width (OLEE2 2026-12-17: a 44 dB ESB 2 Mb/s link
        # left 7-10 dB skirts 1.5 MHz beyond its band, only during its 0.3 ms packets)
        strong = r.snr_db is not None and e.snr_db is not None and r.snr_db - e.snr_db >= SIDEBAND_REJ_DB
        mg = max(SHARE_MARGIN_HZ, r.bw) if strong else SHARE_MARGIN_HZ
        fm = (C.f[fi] >= r.f0 - mg) & (C.f[fi] <= r.f1 + mg)
        if not fm.any():
            continue
        tm = np.zeros(len(ti), bool)
        for x in r.bursts:
            tm |= (tt[ti] >= x.t0 - pad) & (tt[ti] <= x.t1 + pad)
        owner[(owner < 0) & np.outer(tm, fm)] = k
    held = np.bincount(owner[owner >= 0], weights=p[owner >= 0], minlength=len(receivers)) if (owner >= 0).any() \
        else np.zeros(len(receivers))
    if not held.any():
        return None, 0.0
    return int(np.argmax(held)), float(held.sum() / tot)


def _absorb(receivers: list[Signal], energy: list[Signal], cap_s: float, pad: float = 60e-6, C=None, floor_db=None,
            iq=None, fs: float = 0.0, fc: float = 0.0):
    """Assign energy detections to the receiver-defined signals that explain them.

    burst energy:      >= 50% of its band inside a receiver signal's span and >= 30%
                       of its on-time covered by that receiver's bursts; or the energy box
                       contains the receiver's whole band (centre inside it) and >= 60 % of
                       its on-time is covered: spectral regrowth / shoulders of that emitter
    continuous energy: in a CSMA band the 20th-percentile level is lifted by
                       aggregate traffic; it is explained when receiver spans cover
                       >= 60% of its band and those receivers are active >= 5% of
                       the capture. It is recorded as channel occupancy; also a continuous box cut at the
                       capture edge that lies >= 80 % inside one such receiver signal.
    timed piece (IQ):  a burst box left over, inside a receiver signal's band, or beside it (sideband geometry)
                       and >= TIMED_WEAKER_DB weaker in power density, whose band power in the IQ rises
                       >= TIMED_ON_OFF_DB while that signal's bursts are on air (_timed_piece)."""
    taken: dict[int, list[Signal]] = {}
    for e in energy:
        # an energy box cut at the capture edge is still an emission, but only a receiver that owns its band
        # (everything inside belongs to it) explains it; artifact boxes are never absorbed
        edge_cut = e.flags == ["truncated_at_capture_edge"]
        if e.flags and not edge_cut:
            continue
        on = sum(b.t1 - b.t0 for b in e.bursts)
        best, best_score = None, 0.0
        cont = any(b.kind == "continuous" for b in e.bursts)
        cov_f = 0.0
        for k, r in enumerate(receivers):
            fov = max(0.0, min(e.f1, r.f1) - max(e.f0, r.f0)) / max(e.bw, 1.0)
            cov = sum(max(0.0, min(b.t1, x.t1 + pad) - max(b.t0, x.t0 - pad))
                      for b in e.bursts for x in r.bursts) if not cont else 0.0
            if edge_cut and cont and not r.features.get("owns_band"):
                # a continuous box cut at the capture edge (a Wi-Fi channel the capture cuts, CDRF Anafi
                # 2026-12-20): the receiver signal's channel occupancy when it lies inside that signal
                on_r = sum(b.t1 - b.t0 for b in r.bursts) / cap_s
                if fov >= EDGE_CONT_FOV and on_r >= 0.05:
                    cov_f += fov
                    if fov > best_score:
                        best, best_score = k, fov
                continue
            if edge_cut and not r.features.get("owns_band"):
                # cut at the band edge: explained only by a receiver signal that contains it and whose bursts
                # cover it in time (bench 2026-12-16: the edge part of a Wi-Fi ch1 frame at -29 MHz)
                if not cont and fov >= 0.8 and on > 0 and cov / on >= 0.6 and fov > best_score:
                    best, best_score = k, fov
                continue
            if fov <= 0:
                if not cont and _sideband(e, r, on, cov) and SIDEBAND_SCORE > best_score:
                    best, best_score = k, SIDEBAND_SCORE
                continue
            on_r = sum(b.t1 - b.t0 for b in r.bursts) / cap_s
            if r.features.get("owns_band") and fov >= 0.8:
                score = fov                    # licensed carrier: everything inside its band is it
            elif cont:
                cov_f += fov if on_r >= 0.05 else 0.0
                score = fov * (on_r >= 0.05)
            else:
                score = fov if (fov >= 0.5 and on > 0 and cov / on >= 0.3) else 0.0
                if not score and on > 0 and e.f0 <= r.f0 and e.f1 >= r.f1:
                    stronger = r.snr_db is not None and e.snr_db <= r.snr_db
                    if (cov / on >= 0.6 and r.f0 <= e.fc <= r.f1) or (
                            stronger and abs(e.fc - r.fc) <= r.bw + 0.5e6 and _skirt_timed(e, r, pad)):
                        # receiver band inside a wider, time-aligned box. The skirts of a much stronger receiver
                        # signal make a wide box whose centre may sit just outside its band and whose coarse
                        # bursts are smeared to 2-5 x its packets (a 60 dB BLE advert made a 9 MHz box centred
                        # 0.7 MHz off it, bench 2026-12-16): then each strong burst of the box must overlap one
                        # of the receiver's
                        score = 0.5
                if not score and _sideband(e, r, on, cov):
                    score = SIDEBAND_SCORE
            if score > best_score:
                best, best_score = k, score
        if best is None and not cont and not edge_cut:
            k, share = _energy_share(e, receivers, C, floor_db, pad)
            if k is not None and share >= SHARE_MIN and (receivers[k].snr_db is None or e.snr_db is None
                                                         or e.snr_db <= receivers[k].snr_db):
                best = k
        if best is None and not cont and iq is not None:
            best = _timed_piece(e, receivers, iq, fs, fc, pad)
        owned = best is not None and receivers[best].features.get("owns_band")
        if best is not None and (owned or not cont or min(cov_f, 1.0) >= 0.6):
            taken.setdefault(best, []).append(e)
    _absorb_coincident(receivers, energy, taken)
    return taken


SIDEBAND_REJ_DB = 15.0     # a sideband / spectral line of a receiver signal is >= this much weaker,
SIDEBAND_COVER = 0.7       # >= this share of its on-time inside that signal's bursts,
SIDEBAND_SCORE = 0.3       # within one signal width (>= 1 MHz) of its band and no wider than it


SKIRT_PEAK_DB = 30.0       # box bursts more than this below the box's strongest burst are ignored (smear / noise)


def _skirt_timed(e: Signal, r: Signal, pad: float) -> bool:
    """Every strong burst of box e overlaps a burst of receiver signal r."""
    top = max(b.peak_snr_db for b in e.bursts)
    strong = [b for b in e.bursts if b.peak_snr_db >= top - SKIRT_PEAK_DB]
    return bool(strong) and all(any(min(b.t1, x.t1 + pad) > max(b.t0, x.t0 - pad) for x in r.bursts)
                                for b in strong)


def _sideband(e: Signal, r: Signal, on: float, cov: float) -> bool:
    """A weaker box beside a receiver signal with the same burst timing: its sideband or a spectral line of its
    modulation (bench 2026-12-16: an FLRC 1.3 Mb/s dwell has lines at +-1.30 MHz, 24 dB down, during the dwell)."""
    if r.snr_db is None or e.snr_db is None or r.snr_db - e.snr_db < SIDEBAND_REJ_DB or on <= 0:
        return False
    gap = max(r.f0 - e.f1, e.f0 - r.f1)
    return gap <= max(r.bw, 1e6) and e.bw <= max(r.bw, 0.5e6) and cov / on >= SIDEBAND_COVER


EDGE_CONT_FOV = 0.8        # a continuous box cut at the capture edge, this much inside a receiver signal
TIMED_ON_OFF_DB = 12.0     # a timed piece's band power while the signal is on air vs off (IQ, its own burst spans)
TIMED_WEAKER_DB = 3.0      # a timed piece beside the signal's band is this much weaker in power density
TIMED_MAX_S = 20e-3        # per box burst: at most this much IQ is read
TIMED_MIN_N = 32           # samples needed both on and off air


def _timed_piece(e: Signal, receivers: list[Signal], iq, fs: float, fc: float, pad: float):
    """Index of the receiver signal whose bursts box e follows, measured on the IQ, or None.

    The fine spectrogram (0.8 ms window at 20 MSps) smears a 0.1 ms frame into a 2.5 ms box, so burst cover from the
    box times fails; a clipped or edge-cut signal's spectral regrowth, its aliased channel edge and narrow peaks of
    its own spectrum make such boxes (CDRF Anafi 2026-12-20: 12 per block beside a clipped Wi-Fi channel, all 15-38
    dB up while the frames are on air and flat between them). Per burst of e (<= TIMED_MAX_S), its band and the
    signal's band are cut from the burst's spectrum; e is that signal's when its band power is >= TIMED_ON_OFF_DB
    higher inside the signal's bursts (+- pad) than outside them and, beside the band, its power density is
    >= TIMED_WEAKER_DB below the signal's. An independent emitter also has power between the frames."""
    best, best_ratio = None, TIMED_ON_OFF_DB
    for k, r in enumerate(receivers):
        if not r.bursts:
            continue
        fov = max(0.0, min(e.f1, r.f1) - max(e.f0, r.f0)) / max(e.bw, 1.0)
        gap = max(r.f0 - e.f1, e.f0 - r.f1)
        inside = fov >= 0.5
        if not inside and not (gap <= max(r.bw, 1e6) and e.bw <= max(r.bw, 0.5e6)):
            continue
        s_on = s_off = r_on = 0.0
        n_on = n_off = 0
        for b in e.bursts:
            a = max(0, int(b.t0 * fs))
            z = min(len(iq), int(min(b.t1, b.t0 + TIMED_MAX_S) * fs) + 1)
            if z - a < 2 * TIMED_MIN_N:
                continue
            seg = np.asarray(iq[a:z], np.complex128)
            F = np.fft.fft(seg)
            f = np.fft.fftfreq(len(seg), 1.0 / fs)
            pe = np.abs(np.fft.ifft(np.where((f >= e.f0 - fc) & (f <= e.f1 - fc), F, 0))) ** 2
            pr = np.abs(np.fft.ifft(np.where((f >= r.f0 - fc) & (f <= r.f1 - fc), F, 0))) ** 2
            t = (a + np.arange(len(seg))) / fs
            on = np.zeros(len(seg), bool)
            for x in r.bursts:
                if x.t1 + pad >= t[0] and x.t0 - pad <= t[-1]:
                    on |= (t >= x.t0 - pad) & (t <= x.t1 + pad)
            s_on += float(pe[on].sum()); s_off += float(pe[~on].sum()); r_on += float(pr[on].sum())
            n_on += int(on.sum()); n_off += int((~on).sum())
        if n_on < TIMED_MIN_N or n_off < TIMED_MIN_N or s_on <= 0:
            continue
        ratio = 10 * np.log10((s_on / n_on) / max(s_off / n_off, 1e-30))
        weaker = 10 * np.log10((r_on / max(r.bw, 1.0)) / (s_on / max(e.bw, 1.0)))
        if ratio >= best_ratio and (inside or weaker >= TIMED_WEAKER_DB):
            best, best_ratio = k, ratio
    return best


COINC_T_S = 20e-6          # pieces of one burst start and end together
COINC_MIN_N = 3            # a wideband burst split at fading notches leaves >= 3 pieces
COINC_MIN_SPAN_HZ = 8e6    # spanning >= 8 MHz together (a narrow hop / RC packet is one piece)
COINC_FOV = 0.8            # each piece >= 80 % inside the receiver signal's span


def _absorb_coincident(receivers: list[Signal], energy: list[Signal], taken: dict[int, list[Signal]]) -> None:
    """One wideband burst (an 802.11 PPDU the receiver could not decode, an OFDM burst) that the energy detector
    split at its fading notches: >= COINC_MIN_N burst-only pieces inside one receiver signal's span whose bursts
    start and end together, spanning >= COINC_MIN_SPAN_HZ, belong to that receiver's emitter."""
    used = {id(e) for v in taken.values() for e in v}

    def match(a, b):                    # every burst of a has a burst of b with the same start and end
        return all(any(abs(x.t0 - y.t0) <= COINC_T_S and abs(x.t1 - y.t1) <= COINC_T_S for y in b.bursts)
                   for x in a.bursts)
    for k, r in enumerate(receivers):
        inside = [e for e in energy if id(e) not in used and not e.flags and e.bursts
                  and not any(b.kind == "continuous" for b in e.bursts)
                  and max(0.0, min(e.f1, r.f1) - max(e.f0, r.f0)) >= COINC_FOV * max(e.bw, 1.0)]
        inside.sort(key=lambda e: -len(e.bursts))
        groups: list[list[Signal]] = []
        for e in inside:
            g = next((g for g in groups if match(e, g[0])), None)
            if g is None:
                groups.append([e])
            else:
                g.append(e)
        for g in groups:
            if len(g) >= COINC_MIN_N and max(e.f1 for e in g) - min(e.f0 for e in g) >= COINC_MIN_SPAN_HZ:
                taken.setdefault(k, []).extend(g)
                used.update(id(e) for e in g)


def analyze_iq(iq, fs: float, fc: float, t0=None, name: str = "live", plugins: list[Decoder] | None = None,
               gain_db: float | None = None, bandwidth_hz: float | None = None, ppm: dict | None = None) -> Analysis:
    """Analyse an in-memory block (e.g. a live receiver buffer); see analyze(). For the
    production entry point (validation, versioned JSON response) see spectrum_intel.api."""
    return analyze(Capture.from_iq(iq, fs, fc, t0=t0, name=name, gain_db=gain_db, bandwidth_hz=bandwidth_hz),
                   None, plugins, ppm=ppm)


def analyze(path: str | Path | Capture, sweep: SweepContext | None = None,
            plugins: list[Decoder] | None = None, ppm: dict | None = None) -> Analysis:
    """Analyse one snapshot (a SigMF path or a Capture) with the given plugins (default: every receiver found by
    decode.registry). If a plugin's decodes prove the capture's centre-frequency label
    wrong (e.g. CRC-verified BLE adverts, > 0.5 MHz off), analyse again at the corrected
    frequency and record both in label_check.

    ppm: the receiver's frequency error, {"ppm": float, "source": str}, when the caller
    knows it (calibration, GPS-disciplined clock); otherwise the sweep's calibration, if
    any, and otherwise receivers estimate it from the capture where they can (LTE PSS)."""
    plugins = registry.plugins() if plugins is None else plugins
    a = _analyze(path, sweep, plugins, ppm=ppm)
    chk = _label_check(a, plugins)
    if chk and chk["suspect"]:
        b = _analyze(path, sweep, plugins, fc_override=a.cap.fc - chk["offset_mhz"] * 1e6, ppm=ppm)
        b.label_check = {**chk, "status": f"corrected_by_{chk['plugin']}",
                         "fc_metadata_hz": float(a.cap.meta["captures"][0]["core:frequency"]),
                         "fc_used_hz": b.cap.fc}
        b.timings["first_pass_s"] = round(sum(v for v in a.timings.values() if isinstance(v, float)), 2)
        return b
    if chk:
        a.label_check = {**chk, "status": "consistent"}
    return a


BOX_PAD_S = 40e-6                   # quiet air at both ends of a box (receivers read fixed windows past a preamble)


def analyze_box(iq, fs: float, fc: float, f_lo: float, f_hi: float, t0=None, name: str = "box",
                plugins: list[Decoder] | None = None, gain_db: float | None = None,
                ppm: dict | None = None) -> Analysis:
    """Box mode: the receivers on one detection box instead of a block.

    A box is the IQ of one detection, mixed so that baseband 0 Hz is fc and band-limited to [f_lo, f_hi] (Hz,
    RF) by the caller, e.g. a detector plus extractor. It is short (microseconds to milliseconds) and holds no
    noise-only stretch, so the block front end (STFT energy detection, noise floor, energy signals, rules) is
    skipped: the box is the detection. Each receiver with a box mode (Decoder.box_signals) runs on the box with
    BOX_PAD_S of zeros at both ends (the quiet air a block has around a burst); the others are skipped. Times in
    the result are in the box (0 = its first sample)."""
    from .detect.pipeline import DetectResult
    plugins = registry.plugins() if plugins is None else plugins
    T: dict = {}
    t = time.time()
    x = np.asarray(iq, np.complex64)
    quality = artifacts.clipping(x)
    box = Capture.from_iq(x, fs, fc, t0=t0, name=name, gain_db=gain_db, bandwidth_hz=f_hi - f_lo)
    n_pad = int(round(BOX_PAD_S * fs))
    z = np.zeros(n_pad, np.complex64)
    cap = Capture.from_iq(np.concatenate([z, x, z]), fs, fc, name=name, gain_db=gain_db, bandwidth_hz=f_hi - f_lo)
    det = DetectResult(signals=[], coarse=None, floor_coarse_db=np.zeros(0), fine=None, floor_fine_db=np.zeros(0),
                       usable_hz=(float(f_lo), float(f_hi)), info={"mode": "box"})
    ctx = DecodeContext(cap, Channelizer(cap.iq, cap.fs, cap.fc), det)
    ctx.cache["box"] = {"f_lo_hz": float(f_lo), "f_hi_hz": float(f_hi), "pad_s": n_pad / fs, "n_pad": n_pad,
                        "duration_s": len(x) / fs}
    if ppm:
        ctx.cache["sweep_ppm"] = ppm
    T["box_setup_s"] = round(time.time() - t, 4)
    t = time.time()
    out: list[Signal] = []
    for dec in plugins:
        t_dec = time.time()
        try:
            got = dec.box_signals(ctx)
        except Exception as e:                              # noqa: BLE001 — a broken plugin must not kill the run
            T[f"{dec.name}_error"] = f"{type(e).__name__}: {e}"[:200]
            got = []
        T.setdefault("receiver_s", {})[dec.name] = round(time.time() - t_dec, 4)
        if got is None:
            T.setdefault("box_unsupported", []).append(dec.name)
            continue
        out += got
    dur = len(x) / fs
    for s in out:                                       # receivers report box time; keep it inside the box
        for b in s.bursts:
            b.t0 = min(max(b.t0, 0.0), dur)
            b.t1 = min(max(b.t1, b.t0), dur)
        s.features.update({k: v for k, v in measure.timing(s, dur).items()
                           if k not in s.features or k in ("n_bursts", "burst_period_s")})
        s.detection["description"] += "; box mode (one detection box, no block front end)"
        if quality["clipping"]:
            s.flags.append("adc_clipping_in_capture")
    out.sort(key=lambda s: (s.f0, s.t0))
    T["receivers_s"] = round(time.time() - t, 4)
    return Analysis(box, det, out, quality, None, T, {}, plugins)


def _label_check(a: Analysis, plugins: list[Decoder]) -> dict | None:
    for p in plugins:
        try:
            chk = p.frequency_label_check(a.signals)
        except Exception:                                   # noqa: BLE001
            chk = None
        if chk:
            return {**chk, "plugin": p.name}
    return None


def _analyze(path: str | Path | Capture, sweep: SweepContext | None, plugins: list[Decoder],
             fc_override: float | None = None, ppm: dict | None = None) -> Analysis:
    T = {}
    t = time.time()
    if isinstance(path, Capture):
        from dataclasses import replace
        cap = replace(path)                                 # never retune the caller's object
    else:
        cap = load(path)
    if fc_override:
        cap.fc = fc_override
    quality = artifacts.clipping(cap.iq)
    det = detect(cap, sweep.noise_model if sweep else None)
    T["detect_s"] = round(time.time() - t, 2)

    t = time.time()
    ch = Channelizer(cap.iq, cap.fs, cap.fc)
    energy = det.signals
    for s in energy:
        measure.extract(s, ch, cap.n, cap.duration, det.fine.df)
    energy, merged = merge_pulse_trains(energy)
    for s in merged:
        measure.extract(s, ch, cap.n, cap.duration, det.fine.df)
    T["features_s"] = round(time.time() - t, 2)

    # 1) receiver-defined signals absorb the energy signals they explain
    t = time.time()
    ctx = DecodeContext(cap, ch, det)
    cal = ppm or (sweep.ppm if sweep is not None else None)
    if cal:
        ctx.cache["sweep_ppm"] = cal                    # receiver frequency error (caller / sweep calibration)
    # lines from the receiver's own clocks (the caller's / sweep's ppm only: not a receiver's own estimate, so
    # the result does not depend on which receivers ran)
    lines = spurs.receiver_lines(ch.X, cap.fs, cap.fc, cal["ppm"] if cal else None, det.usable_hz)
    ctx.cache["receiver_lines"] = lines                 # receivers skip these (e.g. voice_fm)
    artifacts.flag_receiver_spurs(energy, lines, cap.fs, cal["ppm"] if cal else None)
    out = _capture_signals(ctx, plugins, T)
    for r in out:
        for b in r.bursts:
            b.t1 = min(b.t1, cap.duration)
    for dec in plugins:
        try:
            out = dec.arbitrate(out, ctx)
        except Exception as e:                              # noqa: BLE001
            T[f"{dec.name}_arbitrate_error"] = f"{type(e).__name__}: {e}"[:200]
    absorbed = _absorb(out, energy, cap.duration, C=det.coarse, floor_db=det.floor_coarse_db,
                       iq=cap.iq, fs=cap.fs, fc=cap.fc)
    for k, r in enumerate(out):
        eaten = absorbed.get(k, [])
        if eaten:
            r.detection["absorbed_energy_detections"] = [
                {"f_low_hz": round(e.f0), "f_high_hz": round(e.f1), "t_start_s": round(e.t0, 6),
                 "t_end_s": round(e.t1, 6), "snr_db": e.snr_db,
                 "kind": "channel occupancy (aggregate traffic)" if any(b.kind == "continuous" for b in e.bursts)
                 else "burst"} for e in eaten]
            r.detection["description"] += (f"; explains {len(eaten)} energy detection(s) "
                                           f"(STFT/CFAR) in the same band and time")
            r.snr_db = r.snr_db or max(e.snr_db for e in eaten)
            for key in ("envelope_cv", "cyclic_line_hz", "ofdm_scs_hz"):
                v = next((e.features.get(key) for e in eaten if e.features.get(key) is not None), None)
                if v is not None:
                    r.features.setdefault(key, v)
            energy = [e for e in energy if e not in eaten]
        r.features.update({key: v for key, v in measure.timing(r, cap.duration).items()
                           if key not in r.features or key in ("n_bursts", "burst_period_s")})
    T["receivers_s"] = round(time.time() - t, 2)

    t = time.time()
    extras: dict = {}
    for dec in plugins:
        try:
            extras.update(dec.postprocess(ctx, out))
        except Exception as e:                              # noqa: BLE001
            T[f"{dec.name}_postprocess_error"] = f"{type(e).__name__}: {e}"[:200]
    T["postprocess_s"] = round(time.time() - t, 2)

    # 2) per-signal decoders on what is left, then rules
    t = time.time()
    for s in energy:
        attempts = []
        if not s.flags:
            for dec in plugins:
                try:
                    if dec.capture_level or not dec.can_decode(s, ctx):
                        continue
                    r = dec.decode(s, ctx)
                except Exception as e:                      # noqa: BLE001
                    attempts.append(f"{dec.name}: error {type(e).__name__}: {e}"[:200])
                    continue
                attempts.append(f"{dec.name}: {r['status']}" + (f" ({r['reason']})" if r["reason"] else ""))
                if r["status"] in ("success", "partial"):
                    s.decoded = {k: r[k] for k in ("status", "reason", "method", "steps", "fields")}
                    if r.get("label"):
                        s.label, s.confidence = r["label"], r["confidence"]
                        s.modulation = r.get("modulation") or s.modulation
                        s.evidence = r.get("evidence") or ""
                    if r.get("span"):
                        s.features["decoder_span_hz"] = [round(v) for v in r["span"]]
                    break
        if s.decoded["status"] == "not_possible" or not s.decoded.get("method"):
            rules.classify(s)
            s.decoded = {"status": "not_possible", "reason": _why_not(s, attempts), "method": None,
                         "steps": attempts, "fields": {}}
        else:
            s.decoded["steps"] = attempts + s.decoded["steps"]
        out.append(s)
    T["decode_classify_s"] = round(time.time() - t, 2)

    # receiver copies of much stronger signals (IQ images, 2nd-order products), decoded or not
    for s in artifacts.flag_mirrors_and_products(out, cap.fc, det.usable_hz[1] - cap.fc):
        if s.decoded["status"] != "not_possible":
            s.decoded = {**s.decoded, "status": "not_possible",
                         "reason": "receiver artifact, not an emission: its content repeats the stronger signal's"}
        rules.classify(s)
    for s in out:
        _image_caution(s, cap.fc)
        if quality["clipping"]:
            s.flags.append("adc_clipping_in_capture")
    out.sort(key=lambda s: (s.f0, s.t0))
    return Analysis(cap, det, out, quality, None, T, extras, plugins)


def _image_caution(s: Signal, lo: float) -> None:
    """Single-block LO-harmonic hint (core.spurs): an unidentified signal outside the cellular bands that a 3rd or
    5th LO-harmonic image of a cellular downlink would explain gets a caution. A hint only: label and confidence
    stay (one block cannot prove it; the sweep's harmonic check and a second tuning can)."""
    if s.decoded["status"] != "not_possible" or set(ARTIFACT_FLAGS) & set(s.flags):
        return
    if spurs.in_strong_band(s.f0, s.f1, BANDS):
        return
    src = spurs.harmonic_image_sources(s.f0, s.f1, lo, BANDS)
    if not src:
        return
    s.flags.append("possible_lo_harmonic_image")
    s.features["lo_harmonic_image_sources"] = src
    s.evidence = ((s.evidence + "; ") if s.evidence else "") + "CAUTION possible LO-harmonic image of " + ", ".join(
        f"{c['source_low_hz'] / 1e6:.1f}-{c['source_high_hz'] / 1e6:.1f} MHz ({c['band']}, {c['n']} x LO"
        f"{', inverted' if c['inverted'] else ''})" for c in src) + " (no preselector: confirm with a second tuning)"


def _package(dec: Decoder) -> str:
    m = type(dec).__module__.split(".")
    return m[m.index("receivers") + 1] if "receivers" in m else dec.name


def _capture_signals(ctx: DecodeContext, plugins: list[Decoder], T: dict) -> list[Signal]:
    """Every plugin's capture_signals(), grouped by receiver package. Plugins of one
    package run in order; packages run concurrently, each on its own copy of the
    capture cache, which sees only what the packages named in a plugin's `after`
    published (e.g. nr after lte for the receiver ppm). That is exactly what the
    sequential registry order gave, so results do not depend on scheduling. The
    packages' caches are then merged into ctx.cache in registry order."""
    groups: dict[str, list[Decoder]] = {}
    for dec in plugins:
        groups.setdefault(_package(dec), []).append(dec)
    names = list(groups)
    base = dict(ctx.cache)
    caches: dict[str, dict] = {}
    results: dict[str, list[Signal]] = {}
    timings: dict[str, float] = {}
    errors: dict[str, str] = {}
    futures: dict = {}

    def run(name: str) -> None:
        deps = [d for dec in groups[name] for d in getattr(dec, "after", ()) if d in futures and d != name]
        cache = dict(base)
        for d in deps:
            futures[d].result()
            cache.update({k: v for k, v in caches[d].items() if k not in base})
        gctx = DecodeContext(ctx.cap, ctx.ch, ctx.det, cache)
        got: list[Signal] = []
        for dec in groups[name]:
            t_dec = time.time()
            try:
                got += dec.capture_signals(gctx)
            except Exception as e:                          # noqa: BLE001 — a broken plugin must not kill the run
                errors[dec.name] = f"{type(e).__name__}: {e}"[:200]
            timings[dec.name] = round(time.time() - t_dec, 2)
        caches[name], results[name] = cache, got

    n = min(parallel.threads(), len(names))
    if n <= 1:
        for name in names:
            futures[name] = _Done()
            run(name)
    else:
        # a package waits only on packages earlier in registry order; tasks start in
        # submission (FIFO) order, so whatever it waits on is already running or done
        with ThreadPoolExecutor(max_workers=n) as ex:
            for name in names:
                futures[name] = ex.submit(run, name)
            for f in futures.values():
                f.result()
    out: list[Signal] = []
    for name in names:
        out += results.get(name, [])
        ctx.cache.update({k: v for k, v in caches.get(name, {}).items() if k not in base})
    for dec in plugins:
        if dec.name in errors:
            T[f"{dec.name}_error"] = errors[dec.name]
        T.setdefault("receiver_s", {})[dec.name] = timings.get(dec.name, 0.0)
    return out


class _Done:
    @staticmethod
    def result():
        return None


def _why_not(s: Signal, attempts: list[str]) -> str:
    if {"lo_leakage", "iq_image", "receiver_intermod"} & set(s.flags):
        return "receiver artifact, not an emission"
    lab = s.label
    if lab.startswith("CW"):
        return "unmodulated carrier: no information content"
    if s.snr_db < 6:
        return f"insufficient SNR ({s.snr_db} dB) for demodulation"
    if "truncated_at_capture_edge" in s.flags:
        return "signal extends beyond the captured bandwidth (truncated)"
    known = {
        "LTE": "no LTE/NR decoder matched (PSS/SSS not found in this span)",
        "GSM": "GSM FCCH/SCH not present in this 32.5 ms window",
        "UMTS": "WCDMA decoding (scrambling-code search, P-CCPCH) not implemented",
        "DVB-T2": "DVB-T2 L1 decoding not implemented; 32 ms covers < 1 T2 frame",
        "PMR": "32.5 ms is too short for voice; digital PMR (DMR/TETRA) vocoder/encryption not handled",
        "TETRA": "TETRA air interface is typically encrypted (TEA); 32.5 ms covers < 1 multiframe",
        "radar": "pulsed radar carries no decodable payload; PRI/pulse width reported",
        "DME": "DME pulse pairs carry no payload; X/Y channel from pair spacing only",
        "Bluetooth": "classic BT / non-advertising BLE uses hopping + unknown access address",
        "ISM": "proprietary SRD protocol (OOK/FSK) — no decoder for the specific device",
    }
    for k, v in known.items():
        if k in lab:
            return v
    if lab == "unknown":
        return "unknown protocol: no decoder applicable"
    return "no decoder implemented for this signal class" + (f"; tried: {', '.join(attempts)}" if attempts else "")
