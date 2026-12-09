"""Pipeline plugin: GSM BCCH carriers as capture-level signals (owns its band)."""
from __future__ import annotations

import numpy as np
from spectrum_intel.core.bands_india import band_keys

from spectrum_intel.decode.base import Decoder, receiver_signal, result, searchable
from .sch import GSM_BANDS, OFS, SPS, _arfcn_freq, crc10_ok, demod_sch, find_fcch_cfo, sch_fields, viterbi
from . import uplink as UL

GSM_UL_BANDS = {"b8_ul", "b3_ul"}
UL_BURST_MIN_S, UL_BURST_MAX_S = 0.3e-3, 2.5e-3   # energy bursts: one normal burst (577 us) up to a few slots merged
UL_MAX_BURSTS = 12                                # bursts tested per ARFCN (latency)
UL_CFO_KNOWN, UL_CFO_UNKNOWN = 3e3, 30e-6         # carrier search: +-3 kHz with a known receiver ppm, else +-30 ppm

FCCH_PPM_KNOWN = 5.0                # tone search around a known receiver ppm (TCXO drift: 2-3 ppm seen)
FCCH_PPM_UNKNOWN = 30.0             # ... and without one
FCCH_PPM_AGREE = 1.5                # an FCCH tone off the capture's consensus by more is not an FCCH
FCCH_CLEAN = 0.8                    # purity of the tones that set the consensus


class GsmDecoder(Decoder):
    name = "gsm"
    after = ("lte",)                 # reads the receiver ppm the lte plugin measures (ctx.cache["ppm"])
    protocol = "GSM BCCH (FCCH/SCH)"
    capture_level = True

    def can_decode(self, sig, ctx):
        return bool(set(band_keys(sig.f0, sig.f1)) & (GSM_BANDS | GSM_UL_BANDS))

    @staticmethod
    def _arfcns(cand):
        for sig in cand:
            lo, hi = sig.f0 + 60e3, sig.f1 - 60e3
            if hi < lo:
                lo = hi = sig.fc
            for f in np.arange(np.ceil(lo / 200e3) * 200e3, hi + 1, 200e3):
                a, fr = _arfcn_freq(f)
                if a is not None:
                    yield sig, a, fr

    def capture_signals(self, ctx):
        # adjacent GSM carriers merge into one energy region, so every 200 kHz ARFCN inside
        # a GSM-band region up to 6 MHz wide is tried (LTE carriers are wider and excluded)
        cand = [s for s in ctx.det.signals if searchable(s, ctx.cap) and 100e3 <= s.bw <= 6e6 and s.snr_db >= 8
                and set(band_keys(s.f0, s.f1)) & GSM_BANDS]
        cal = ctx.cache.get("ppm") or ctx.cache.get("sweep_ppm")
        ppm = cal["ppm"] if cal else 0.0
        span_ppm = FCCH_PPM_KNOWN if cal else FCCH_PPM_UNKNOWN
        items, seen = [], set()
        for sig, a, fr in self._arfcns(cand):
            if a in seen:
                continue
            seen.add(a)
            y, ofs = ctx.ch.slice(fr * (1 + ppm * 1e-6), 110e3, OFS)
            fc = find_fcch_cfo(y, span_ppm * 1e-6 * fr + 2e3)
            items.append((sig, a, fr, y, ofs, fc, None if fc is None else ppm + fc[1] / fr * 1e6))
        # a GSM BTS clock is within 0.05 ppm, so every FCCH tone of one capture shows the same receiver error:
        # the median of the clean ones (purity >= 0.8, else all) is the reference, outliers are not FCCH
        hits = [(it[6], it[5][2]) for it in items if it[5] is not None]
        ref = None
        if hits:
            clean = [p for p, q in hits if q >= FCCH_CLEAN] or [p for p, _ in hits]
            ref = float(np.median(clean))
        out = []
        for sig, a, fr, y, ofs, fc, fppm in items:
            steps = [f"ARFCN {a} ({fr / 1e6:.1f} MHz) channelised at 4 samples/symbol, receiver "
                     f"{ppm:+.2f} ppm applied",
                     f"FCCH: strongest +67.708 kHz tone within +-{span_ppm:g} ppm on 0.4 ms STFT frames, then the "
                     "sliding fraction of power in that tone (142 zero bits, 546 us)"]
            fields = {"arfcn": a, "carrier_hz": round(fr)}
            if fc is not None and abs(fppm - ref) > FCCH_PPM_AGREE:
                steps.append(f"tone at {fppm:+.2f} ppm rejected: the capture's FCCH tones agree on {ref:+.2f} ppm "
                             f"(+-{FCCH_PPM_AGREE:g})")
                fc = None
            if fc is None and sig.bw > 400e3:
                continue                       # inside a multi-carrier region only FCCH-confirmed ARFCNs count
            if fc is None:
                steps.append("no FCCH in this 32.5 ms window (it repeats every 46 ms)")
                res = result("not_possible", "GSM FCCH/SCH receiver (this package)", steps, fields,
                             reason="no FCCH burst inside the capture (FCCH every 10 TDMA frames = 46 ms)",
                             label=f"GSM-like downlink ARFCN {a}", confidence=0.6,
                             modulation="GMSK 270.833 ksym/s", span=(fr - 100e3, fr + 100e3),
                             evidence=f"always-on ~{sig.bw / 1e3:.0f} kHz carrier on the GSM 200 kHz raster")
            else:
                s0, cfo, peak = fc
                # cfo = tone frequency minus 67.708 kHz = carrier offset after the ppm correction
                y2 = y * np.exp(-2j * np.pi * cfo * np.arange(len(y)) / ofs)
                steps.append(f"FCCH at {s0 / ofs * 1e3:.3f} ms, tone purity {peak:.2f}, residual CFO {cfo:+.0f} Hz "
                             f"(receiver {fppm:+.2f} ppm)")
                sch_start = s0 + int(round(1250 * SPS))         # 8 timeslots x 156.25 symbols later
                d = demod_sch(y2, sch_start)
                fields.update(fcch_time_s=round(s0 / ofs, 6), residual_cfo_hz=round(cfo),
                              receiver_ppm_fcch=round(fppm, 2))
                ok = False
                if d is not None:
                    soft, inf = d
                    bits = viterbi(soft)
                    ok = crc10_ok(bits[:25], bits[25:35])
                    steps.append(f"SCH one TDMA frame later: training sequence {inf['ts_match']}/64, Viterbi, "
                                 f"CRC-10 {'OK' if ok else 'failed'}")
                    if ok:
                        fields.update(sch_fields(bits[:25]))
                else:
                    steps.append("SCH training sequence not found one frame after the FCCH")
                if ok:
                    res = result("success", "GSM FCCH/SCH receiver (this package)", steps, fields,
                                 label=f"GSM BCCH ARFCN {a} BSIC {fields['ncc']}{fields['bcc']}", confidence=0.95,
                                 modulation="GMSK 270.833 ksym/s", span=(fr - 100e3, fr + 100e3),
                                 evidence=f"FCCH tone (purity {peak:.2f}) + SCH with valid CRC-10")
                else:
                    res = result("partial", "GSM FCCH/SCH receiver (this package)", steps, fields,
                                 reason="FCCH found (GSM BCCH carrier confirmed); SCH not decoded",
                                 label=f"GSM BCCH ARFCN {a}", confidence=0.9, modulation="GMSK 270.833 ksym/s",
                                 span=(fr - 100e3, fr + 100e3),
                                 evidence=f"FCCH frequency-correction burst (pure +67.7 kHz tone, purity {peak:.2f})")
            o = receiver_signal([(b.t0, b.t1) for b in sig.bursts], fr - 100e3, fr + 100e3, res, sig.snr_db,
                                self.name)
            o.features["owns_band"] = True
            for x, yb in zip(o.bursts, sig.bursts):
                x.kind = yb.kind
            out.append(o)
        return out + self._uplink(ctx, cal)

    @staticmethod
    def _uplink(ctx, cal):
        """GSM uplink normal bursts (bench 2026-12-08): every 200 kHz uplink ARFCN under a bursty energy signal in a
        GSM uplink band; each burst's training sequence by coherent correlation (uplink.tsc_match). An ARFCN counts
        when >= 2 bursts agree on one TSC, or one burst reaches 0.9."""
        cand = [s for s in ctx.det.signals if searchable(s, ctx.cap) and 60e3 <= s.bw <= 1.5e6 and s.snr_db >= 6
                and set(band_keys(s.f0, s.f1)) & GSM_UL_BANDS]
        ppm = cal["ppm"] if cal else 0.0
        per = {}
        for sig in cand:
            bursts = [b for b in sig.bursts if b.kind != "continuous" and UL_BURST_MIN_S <= b.t1 - b.t0 <= UL_BURST_MAX_S]
            if not bursts:
                continue
            fs_ = {UL.ul_arfcn(f) for f in np.arange(np.ceil((sig.f0 - 50e3) / 200e3) * 200e3, sig.f1 + 50e3 + 1, 200e3)}
            fs_ |= {UL.ul_arfcn(sig.fc)}
            for a in fs_ - {None}:
                per.setdefault(a, ([], sig))[0].extend(bursts)
        out, taken = [], []
        for (a, fr, fdl), (bursts, sig) in sorted(per.items(), key=lambda kv: kv[0][1]):
            bursts = sorted({(b.t0, b.t1) for b in bursts})[:UL_MAX_BURSTS]
            y, ofs = ctx.ch.slice(fr * (1 + ppm * 1e-6), 100e3, UL.OFS)
            cfo = UL_CFO_KNOWN if cal else UL_CFO_UNKNOWN * fr
            ms = [UL.tsc_match(y, ofs, (t0 + t1) / 2, (t1 - t0) / 2 + 20 / (1625e3 / 6), cfo) for t0, t1 in bursts]
            ok = [m for m in ms if UL.burst_passes(m)]
            if not ok:
                continue
            # a mobile keeps its timeslot every TDMA frame: test the frame-predicted times too (bursts merged with
            # other energy, or below the energy detector)
            ref = max(ok, key=lambda m: m["corr"])
            dur = len(y) / ofs
            for k in range(-int(dur / UL.TDMA_FRAME_S) - 1, int(dur / UL.TDMA_FRAME_S) + 2):
                t = ref["t_s"] + k * UL.TDMA_FRAME_S
                if not UL.BURST_S / 2 <= t <= dur - UL.BURST_S / 2 or \
                        any(abs(t - m["t_s"]) < UL.BURST_S / 2 for m in ms if m is not None):
                    continue
                m = UL.tsc_match(y, ofs, t, 30e-6, cfo)
                ms.append(m)
                if UL.burst_passes(m):
                    ok.append(m)
            tsc = max(set(m["tsc"] for m in ok), key=lambda k: sum(m["tsc"] == k for m in ok))
            good = sorted((m for m in ok if m["tsc"] == tsc), key=lambda m: m["t_s"])
            if len(good) < 2 and good[0]["corr"] < 0.9:
                continue
            taken.append((a, fr, fdl, tsc, good, len(ms), sig))
        # a strong burst leaks into the neighbouring ARFCN's 200 kHz slice: one ARFCN per burst, the best match
        keep = []
        for it in sorted(taken, key=lambda it: -np.mean([m["corr"] for m in it[4]])):
            if any(any(abs(m["t_s"] - k["t_s"]) < UL.BURST_S / 2 for m in it[4] for k in o[4]) and
                   abs(it[1] - o[1]) <= 400e3 for o in keep):
                continue
            keep.append(it)
        for a, fr, fdl, tsc, good, n_tested, sig in keep:
            dt = np.diff([m["t_s"] for m in good]) / UL.TDMA_FRAME_S
            frames_ok = bool(len(dt) == 0 or np.all(np.abs(dt - np.round(dt)) < 0.05))
            band = "GSM-1800" if a >= 512 and a < 1000 else "GSM-900"
            corr = [m["corr"] for m in good]
            fields = dict(arfcn=a, carrier_hz=round(fr), downlink_hz=round(fdl), link="uplink", tsc=tsc,
                          bursts=[dict(t_s=round(m["t_s"], 6), corr=round(m["corr"], 3), runner_up=round(m["runner_up"], 3),
                                       cfo_hz=round(m["cfo_hz"])) for m in good],
                          bursts_tested=n_tested, tdma_frame_spacing_ok=frames_ok, receiver_ppm=round(ppm, 2))
            steps = [f"uplink ARFCN {a} ({fr / 1e6:.1f} MHz) channelised at 4 samples/symbol, receiver {ppm:+.2f} ppm "
                     "applied",
                     "each energy burst: coherent correlation with the 8 GMSK-modulated training sequences (TS 45.002 "
                     f"set 1) over +-{cfo / 1e3:.1f} kHz; a burst counts at >= {UL.CORR_MIN} and >= {UL.MARGIN_MIN} over "
                     "the other seven",
                     "frame-predicted burst times (every 4.615 ms from the best burst) tested as well",
                     f"{len(good)} of {n_tested} bursts: TSC {tsc}" +
                     (", spaced by whole TDMA frames (4.615 ms)" if frames_ok and len(good) > 1 else "")]
            res = result("partial", "GSM uplink normal-burst receiver (this package)", steps, fields,
                         reason="uplink burst identified (training sequence); traffic / signalling payload not decoded "
                                "(interleaved, usually A5-ciphered)",
                         label=f"{band} uplink ARFCN {a} (TSC {tsc})", confidence=0.9 if len(good) > 1 else 0.8,
                         modulation="GMSK 270.833 ksym/s", span=(fr - 100e3, fr + 100e3),
                         evidence=f"GSM normal bursts: training sequence {tsc} matched (correlation "
                                  f"{min(corr):.2f}-{max(corr):.2f}) in {len(good)} burst(s); downlink {fdl / 1e6:.1f} MHz")
            o = receiver_signal([(m["t_s"] - UL.BURST_S / 2, m["t_s"] + UL.BURST_S / 2) for m in good],
                                fr - 100e3, fr + 100e3, res, sig.snr_db, "gsm")
            o.features["owns_band"] = True
            out.append(o)
        return out


PLUGINS = [GsmDecoder()]
