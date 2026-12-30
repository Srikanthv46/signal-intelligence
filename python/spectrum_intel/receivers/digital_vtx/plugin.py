"""Pipeline plugin: Herelink and unknown-OFDM digital video links (wraps .detector)."""
from __future__ import annotations

import re
from collections import Counter

from spectrum_intel.core.bands_india import (DIGITAL_LINK_GATE_BW, DIGITAL_LINK_GATED, DIGITAL_LINK_RANGES,
                                             DIGITAL_LINK_UNGATED, band_keys)
from spectrum_intel.decode.emission_adapter import EmissionReceiver, _clean, _in_ranges
from spectrum_intel.decode.base import result

CELLULAR = re.compile(r"^[bn]\d")    # LTE / NR band keys in core.bands_india
HERELINK_MIN_HZ = 2.400e9
UNKNOWN_HOP_LABEL = "unknown frequency-hopping link"
UNKNOWN_HOP_CONF = 0.5             # PLAN I3: an unknown hopping link (technology named, make unknown)
NAMED_HOP_SUFFIX = "-like hopping link (hop timing)"   # a hop train named from its timing only (catalog.hop_model)
UNKNOWN_HOP_EXPLAINED = 0.3        # a train with >= this share of its channels inside another receiver's signal is
                                   # that receiver's (Bluetooth, ELRS, DJI uplink, Wi-Fi): dropped          # below: LTE band 40 (same PHY), left to the LTE decoder
NUMEROLOGY_NAMES = {"lte_like": "LTE-like: DJI OcuSync / O3, CubePilot, Autel", "dji_like": "DJI OcuSync-like",
                    "autel_skylink_like": "Autel SkyLink-like", "herelink": "Herelink-like",
                    "dji_o4_like": "DJI O4-like", "lightbridge_like": "DJI Lightbridge / WiMAX-like",
                    "walksnail_like": "Walksnail / WiMAX-like", "pmp450_like": "Cambium PMP 450-like",
                    "hdzero_like": "HDZero-like"}


class DigitalVtxDecoder(EmissionReceiver):
    name = "digital_vtx"
    protocol = "Herelink / HDZero / unknown OFDM video link"
    key = "digital_vtx"
    after = ("analog_vtx",)          # reads the line-locked analog videos it found (ctx.cache["analog_vtx"])
    method = "receivers.digital_vtx (research receiver)"
    steps = ["Herelink: LTE PSS (ZC 25/29/34) fold on the 5 ms half-frame over the band, carrier search, "
             "SSS decode -> PCI, CP-phase CFO, subframe activity -> control / video / uplink",
             "HDZero (27 MHz mode): on each HDZero channel in the capture, 1024-FFT at 27 MSps slice, CP-fold symbol "
             "timing and fractional CFO, continual-pilot coherence vs the data carriers beside them over the integer "
             "carrier offsets -> channel, ppm, per-frame preamble -> video frame rate",
             "any other CP-OFDM link (Tu >= 10 us): coherent lag-Tu autocorrelation scan (time-AGC'd), symbol-rate "
             "line / per-window fold confirmation, CP cross-spectrum band, bursts on local symbol grids, TDD frame "
             "completion, band and burst extent from in-band power seeded by the CP evidence; numerology table -> "
             "drone family / infrastructure / unknown",
             "sync fingerprint (sync.py): per-symbol Zadoff-Chu test (constant second difference) on the contiguous / "
             "even / odd subcarriers on the link's symbol grid, clusters by u/L, exact length and root, cadence in the "
             "frame -> sync-signature table (catalog.SYNC_SYSTEMS) -> system and model-like",
             "hopping narrowband CP-OFDM (RC uplinks): windowed CP-fold scan at the capture's and the drone families' "
             "numerologies, envelope edges, on-vs-off band fit, CP-fold verification, frame-cadence tracking",
             "hopping links of any modulation (research, hoptrain.py): the energy detector's bursts grouped by width "
             "and on-time on >= 2 channels, hop period from the start-time lattice, matched to published hop timing "
             "(catalog.hop_model) -> '-like' model; unmatched trains with >= 6 hops on >= 3 channels, lattice fit >= 0.8 "
             "and no Bluetooth 625 us slot lattice -> 'unknown frequency-hopping link' (width, dwell, period, hop "
             "rate, span), dropped where another receiver explains them"]

    def run_detector(self, ctx):
        from .detector import detect
        if not self._triggered(ctx):
            return []
        fc = ctx.cap.fc
        video = [(e.f_lo_mhz * 1e6 - fc, e.f_hi_mhz * 1e6 - fc) for e in ctx.cache.get("analog_vtx") or ()]
        em = detect(ctx.cap.iq, ctx.cap.fs, fc, {"report_wifi": False, "analog_video": video})
        return em + self._hop_trains(ctx, em)

    @staticmethod
    def _triggered(ctx):
        """Cheap trigger (PLAN I2): a capture that touches only the gated ranges (UHF, 806-826 MHz, L 1.444-1.525
        GHz: mostly narrowband land-mobile traffic) is searched only if the energy detector saw an unflagged emission
        >= DIGITAL_LINK_GATE_BW wide inside them."""
        lo, hi = ctx.cap.fc - ctx.cap.fs / 2, ctx.cap.fc + ctx.cap.fs / 2
        if _in_ranges(lo, hi, DIGITAL_LINK_UNGATED):
            return True
        det = getattr(ctx, "det", None)
        return det is not None and any(
            not s.flags and s.f1 - s.f0 >= DIGITAL_LINK_GATE_BW and _in_ranges(s.f0, s.f1, DIGITAL_LINK_GATED)
            for s in det.signals)

    @staticmethod
    def _hop_trains(ctx, em):
        """Hopping links of any modulation from the energy bursts (hoptrain.py), named by their published hop
        timing; a train overlapping a blind OFDM hop is that path's (it is measured better there)."""
        from spectrum_intel.core.emission import Emission
        from .catalog import hop_model
        from spectrum_intel.core.bands_india import uav_link_band
        from .hoptrain import gate, hop_trains, refine_all, unknown_train_ok
        det = getattr(ctx, "det", None)
        if det is None:
            return []
        # coarse boxes gated (similar boxes on several channels), then re-measured from the IQ
        boxes = gate([(b.t0, b.t1, b.f0, b.f1, b.mean_snr_db) for s in det.signals if not s.flags
                      for b in s.bursts if b.kind != "continuous"])
        if len(boxes) < 4:
            return []
        boxes = refine_all(ctx.cap.iq, ctx.cap.fs, ctx.cap.fc, boxes)
        ofdm = [(e.start_us * 1e-6, e.end_us * 1e-6, e.f_lo_mhz * 1e6, e.f_hi_mhz * 1e6) for e in em
                if e.label.startswith("ofdm_hop")]
        out = []
        for tr in hop_trains(boxes, ctx.cap.duration):
            if tr["period_ms"] is None:                 # no hop lattice: bursty, not a hopping link
                continue
            if any(min(b[1], o[1]) > max(b[0], o[0]) and min(b[3], o[3]) > max(b[2], o[2])
                   for b in tr["bursts"] for o in ofdm):
                continue
            mb = hop_model(tr["bw_mhz"], tr["on_us"], tr["period_ms"])
            if not mb and not unknown_train_ok(tr):
                continue
            chs = tr["channels_mhz"]
            feats = dict(hop_bw_mhz=tr["bw_mhz"], hop_us=tr["on_us"], hop_period_ms=tr["period_ms"],
                         lattice_fit=tr["lattice_fit"], n_hops=len(tr["bursts"]), n_channels=tr["n_channels"],
                         hop_channels_mhz=chs, model=mb, train_id=round(tr["bursts"][0][0] * 1e6, 1))
            if mb:
                feats["role"] = "drone"
            if not mb:                                  # PLAN I3: unknown hopping link, measured only
                feats.update(hop_rate_per_s=round(1e3 / tr["period_ms"], 1),
                             hop_span_mhz=round(max(chs) - min(chs) + tr["bw_mhz"], 2),
                             band_context=uav_link_band((max(chs) + min(chs)) / 2 * 1e6))
            conf = (0.55 if len(mb["candidates"]) == 1 else 0.5) if mb else UNKNOWN_HOP_CONF
            for t0, t1, f0, f1, snr in tr["bursts"]:
                ch = min(chs, key=lambda c: abs(c - (f0 + f1) / 2e6))
                out.append(Emission("digital_vtx", "hop_train", round(t0 * 1e6, 1), round(t1 * 1e6, 1),
                                    round(f0 / 1e6, 3), round(f1 / 1e6, 3), round((f0 + f1) / 2e6, 3), round(snr, 1),
                                    conf, features=dict(feats, channel_mhz=ch)))
        return out

    def in_range(self, lo, hi):
        return _in_ranges(lo, hi, DIGITAL_LINK_RANGES)

    def keep(self, e):
        if e.family == "herelink":
            return e.center_mhz * 1e6 >= HERELINK_MIN_HZ and e.confidence >= 0.5
        if e.family == "hdzero":
            return True
        if e.family != "digital_vtx":
            return False
        # inside a licensed cellular band (e.g. LTE B40 TDD at 2300-2400 MHz) 15/30 kHz OFDM is
        # the operator's carrier: leave it to the lte/nr receivers and the classifier
        if any(CELLULAR.match(k) for k in band_keys(e.center_mhz * 1e6, e.center_mhz * 1e6)):
            return False
        # 802.11-family numerology at a scaled clock (12.8 us = 802.11a at 5 MHz) is the Wi-Fi receivers'
        return e.features.get("role") != "wifi"

    def group_key(self, e):
        if e.family in ("herelink", "hdzero"):
            return (e.family, "", round(e.center_mhz, 0))
        if e.label.startswith("ofdm_hop") or e.label == "hop_train":
            return (e.family, e.label, e.features.get("channel_mhz"))      # one signal per hop channel
        return (e.family, e.label, e.features.get("carrier_mhz"))

    def arbitrate(self, signals, ctx):
        """A blind OFDM link that a protocol receiver identified -- a DJI video link or Herelink of
        the same subcarrier spacing over more than half of its band -- is that receiver's signal:
        it is dropped and recorded on the host (explained_receiver_detections)."""
        signals = self._drop_explained_unknown_hops(signals)
        gen = [s for s in signals if s.features.get("decoder") == self.name
               and not s.label.startswith(("Herelink", "HDZero"))]
        if not gen:
            return signals
        hosts = []
        for s in signals:
            if s.features.get("decoder") == "dji":
                scs = {e.features.get("scs_khz") for e in s.features.get("_emissions", [])
                       if e.label != "uplink"} - {None}
            elif s.features.get("decoder") == self.name and s.label.startswith("Herelink"):
                scs = {15.0}
            elif s.features.get("decoder") == self.name and s.label.startswith("HDZero"):
                scs = {26.367}
            else:
                continue
            hosts.append((s, scs))
        # a blind hop that a DJI RC uplink hop covers (same time, same band) is the DJI receiver's; hops
        # that mostly sit inside a DJI video link's bursts and band are slices of that video
        ups = [s for s in signals if s.features.get("decoder") == "dji" and "uplink" in s.label]
        vids = [s for s in signals if s.features.get("decoder") == "dji" and "video" in s.label]
        keep = []
        for s in signals:
            if s in gen and s.decoded.get("fields", {}).get("hop_us") is not None:
                host = next((u for u in ups if min(u.f1, s.f1) - max(u.f0, s.f0) > 0.5 * min(u.bw, s.bw)
                             and any(min(a1, b1) - max(a0, b0) > 0 for a0, a1 in _times(u) for b0, b1 in _times(s))),
                            None)
                note = "the same hops found blind (numerology, band, timing): corroborates it"
                if host is None:
                    host = next((v for v in vids if min(v.f1, s.f1) - max(v.f0, s.f0) > 0.5 * s.bw and 2 * sum(
                        any(min(b1, a1) - max(b0, a0) > 0.5 * (b1 - b0) for a0, a1 in _times(v)) for b0, b1 in _times(s))
                        > len(_times(s))), None)
                    note = "narrowband slices of this link's bursts, found blind: part of it"
                if host is not None:
                    host.detection.setdefault("explained_receiver_detections", []).append(
                        {"decoder": self.name, "label": s.label, "f_low_hz": round(s.f0), "f_high_hz": round(s.f1),
                         "note": note})
                    continue
                keep.append(s)
                continue
            if s in gen:
                F = s.decoded.get("fields", {})
                host = next((h for h, scs in hosts if min(h.f1, s.f1) - max(h.f0, s.f0) > 0.5 * min(h.bw, s.bw)
                             and any(abs(F.get("scs_khz", 0) / v - 1) < 0.03 for v in scs)), None)
                if host is not None:
                    host.detection.setdefault("explained_receiver_detections", []).append(
                        {"decoder": self.name, "label": s.label, "f_low_hz": round(s.f0), "f_high_hz": round(s.f1),
                         "note": "the same OFDM link found blind (numerology, band, bursts): corroborates it"})
                    _carry_fingerprint(F, host)
                    continue
            keep.append(s)
        return keep

    def _drop_explained_unknown_hops(self, signals):
        """PLAN I3: an unknown hop train is dropped (recorded on the host) when another receiver's signal -- Bluetooth,
        ELRS / RC links, a DJI uplink, Wi-Fi, a blind OFDM link -- covers >= UNKNOWN_HOP_EXPLAINED of its channels
        (> half the hop width, overlapping in time): that receiver names it better. A train named only from its hop
        timing (catalog.hop_model, "... (hop timing)") is dropped the same way when the other receiver DECODED those
        hops (status success: CRC-verified), e.g. a Semtech FLRC link whose 0.93 ms x 1.35 MHz packets every 1.06 ms
        also fit the Autel SkyLink uplink timing (bench 2026-12-16, HOLI_20261215_121310_246)."""
        unk = [s for s in signals if s.features.get("decoder") == self.name and s.label.startswith(UNKNOWN_HOP_LABEL)]
        named = [s for s in signals if s.features.get("decoder") == self.name and s.label.endswith(NAMED_HOP_SUFFIX)]
        if not unk and not named:
            return signals
        others = [s for s in signals if s not in unk]
        decoded = [s for s in signals if s.features.get("decoder") != self.name
                   and (s.decoded or {}).get("status") == "success"]
        trains = {}
        for s in unk + named:
            trains.setdefault((s in named, s.features["_emissions"][0].features["train_id"]), []).append(s)
        drop = set()
        for (is_named, _), members in trains.items():
            hosts = decoded if is_named else others
            hits = []
            for s in members:
                host = next((o for o in hosts if min(o.f1, s.f1) - max(o.f0, s.f0) > 0.5 * min(o.bw, s.bw)
                             and any(min(a.t1, b.t1) > max(a.t0, b.t0) for a in o.bursts for b in s.bursts)), None)
                if host is not None:
                    hits.append((s, host))
            if len(hits) >= UNKNOWN_HOP_EXPLAINED * len(members):
                for s, host in hits[:1]:
                    host.detection.setdefault("explained_receiver_detections", []).append(
                        {"decoder": self.name, "label": s.label, "f_low_hz": round(min(m.f0 for m in members)),
                         "f_high_hz": round(max(m.f1 for m in members)),
                         "note": f"hopping bursts on {len(members)} channel(s), {len(hits)} inside this signal: "
                                 "the same transmitter"})
                drop.update(id(m) for m in members)
        return [s for s in signals if id(s) not in drop]

    def summarise(self, em, sig):
        e = max(em, key=lambda x: x.confidence)
        F = e.features
        labels = Counter(x.label for x in em)
        keys = ("pci", "nid1", "carrier_mhz", "cfo_hz", "cfo_ppm", "bw_mhz", "scs_khz", "tu_us", "cp_us",
                "symbol_us", "numerology", "frame_period_ms", "burst_us", "clock_ppm", "pss_instances", "role",
                "matches", "cp_fraction", "duty_cycle", "symbol_grids", "line_z", "strong_windows", "link_snr_db",
                "channel_mhz", "hop_bw_mhz", "hop_us", "n_hops", "n_channels", "hop_period_ms", "paired_link_mhz",
                "tx_antennas", "system_candidates", "channel", "bandwidth_mode", "fft_size", "sample_rate_msps",
                "used_subcarriers", "continual_pilots", "pilot_coherence", "data_coherence", "cp_fold_contrast",
                "lattice_fit", "hop_channels_mhz", "hop_rate_per_s", "hop_span_mhz",
                "n_symbols", "preamble_ms", "frame_symbols", "frame_rate_fps", "band_context", "sync", "system_id",
                "lte_pss", "system_like", "preamble_z", "found_by", "preamble_times_ms", "preamble_period_ms",
                "n_preambles", "preamble_carrier_mhz")
        fields = _clean({k: F.get(k) for k in keys if F.get(k) is not None})
        fields.update(n_bursts=len(em), labels=dict(labels))
        if e.label == "hop_train" and F.get("model"):
            fields["model"] = F["model"]
        if e.label.startswith("ofdm_hop"):            # model level from the hop timing (research, PLAN M6)
            from .catalog import hop_model
            mb = hop_model(F.get("hop_bw_mhz"), F.get("hop_us"), F.get("hop_period_ms"))
            if mb:
                fields["model"] = mb
        if F.get("system_candidates"):                # model level (research, PLAN M3 / M4)
            from .catalog import model_candidates
            mb = model_candidates(F["system_candidates"], F.get("carrier_mhz"), F.get("bw_mhz"),
                                  (F.get("tx_antennas") or {}).get("tx_antennas"))
            if mb:
                fields["model"] = mb
        if F.get("system_like"):                      # LTE PSS without SSS + numerology (inferred)
            from .catalog import MODELS
            from spectrum_intel.core.drone_models import model_block
            fam, ms = MODELS.get(F["system_like"], (F["system_like"], ()))
            p = F.get("lte_pss") or {}
            fields["model"] = model_block(fam, list(ms), [f"system {F['system_like']} (research catalog)",
                                          f"LTE PSS N_ID2 {p.get('nid2')} without SSS"], "inferred")
        sid = F.get("system_id")
        if sid:                                       # sync-sequence identification overrides the numerology catalog
            fields["model"] = sid["model"]
        if e.family == "hdzero":
            from .catalog import hdzero_model
            fields["model"] = hdzero_model(F.get("bandwidth_mode"))
            status = "partial"
            reason = ("HDZero PHY synchronised (symbol timing, carrier, pilots, video frame); the video samples are "
                      "mapped straight onto the subcarriers (JSCC) with no published format: not decoded")
            label = "HDZero digital FPV video link"
            mod = (f"OFDM {F.get('scs_khz')} kHz SCS (1024 FFT at 27 MSps), CP {F.get('cp_us')} us, "
                   f"{F.get('used_subcarriers')} subcarriers")
            fps = F.get("frame_rate_fps")
            ev = (f"HDZero continual pilots coherent on channel {F.get('channel')} ({F.get('carrier_mhz')} MHz, "
                  f"{F.get('cfo_ppm')} ppm): pilot coherence {F.get('pilot_coherence')} vs {F.get('data_coherence')} "
                  f"on the data carriers beside them over {F.get('n_symbols')} symbols, CP fold contrast "
                  f"{F.get('cp_fold_contrast')}, {F.get('bw_mhz')} MHz, SNR {F.get('link_snr_db')} dB"
                  + (f"; per-frame preamble every {F.get('frame_period_ms')} ms ({fps} fps)" if fps else
                     f"; preamble at {F.get('preamble_ms')} ms" if F.get("preamble_ms") else ""))
        elif e.family == "herelink":
            pci = F.get("pci")
            status = "partial"
            reason = ("LTE-like PHY synchronised (PSS" + ("+SSS -> PCI" if pci is not None else "") +
                      "); video payload is proprietary/encrypted")
            label = "Herelink (CubePilot) drone video/control link"
            mod = "OFDM 15 kHz SCS (LTE Rel-8 DL PHY)"
            cm = F.get("carrier_mhz") or e.center_mhz
            ism = "2.4 GHz" if cm < 3000 else "5.8 GHz" if cm >= 5650 else "5 GHz"
            ev = (f"LTE PSS at {F.get('carrier_mhz')} MHz in the {ism} band with Herelink TDD subframe "
                  f"rhythm ({dict(labels)})" + (f", PCI {pci}" if pci is not None else ""))
        elif e.label == "hop_train" and not F.get("model"):
            status = "not_possible"
            reason = ("a frequency-hopping link of unidentified modulation whose hop timing matches no published "
                      "model (encrypted military / proprietary links hop like this); measured, nothing to demodulate")
            label = f"{UNKNOWN_HOP_LABEL} ({F.get('hop_bw_mhz')} MHz hops, {F.get('hop_rate_per_s')} hops/s)"
            if F.get("band_context"):
                label += " in the " + F["band_context"].split(" (")[0]
            mod = f"hopping bursts {F.get('hop_bw_mhz')} MHz x {F.get('hop_us')} us (modulation not identified)"
            ev = (f"energy bursts grouped by width and on-time: {F.get('n_hops')} bursts of {F.get('hop_us')} us x "
                  f"{F.get('hop_bw_mhz')} MHz on {F.get('n_channels')} channels {F.get('hop_channels_mhz')} MHz "
                  f"(span {F.get('hop_span_mhz')} MHz), hop period {F.get('hop_period_ms')} ms "
                  f"({F.get('hop_rate_per_s')} hops/s, lattice fit {F.get('lattice_fit')}); no published hop timing "
                  "matches")
            if F.get("band_context"):
                ev += f"; band: {F['band_context']}"
        elif e.label == "hop_train":
            mb = F["model"]
            names = " / ".join(mb["candidates"])
            status = "not_possible"
            reason = ("a hopping link of unpublished modulation, identified only by its published hop timing "
                      "(research: third-party measurements, one unit per model); nothing to demodulate")
            label = f"{names}-like hopping link (hop timing)"
            mod = f"hopping bursts {F.get('hop_bw_mhz')} MHz x {F.get('hop_us')} us (modulation not identified)"
            ev = (f"energy bursts grouped by width and on-time: {F.get('n_hops')} bursts of {F.get('hop_us')} us x "
                  f"{F.get('hop_bw_mhz')} MHz on {F.get('n_channels')} channels {F.get('hop_channels_mhz')} MHz, hop "
                  f"period {F.get('hop_period_ms')} ms (lattice fit {F.get('lattice_fit')}); "
                  + "; ".join(mb.get("evidence", [])))
        elif e.label.startswith("ofdm_hop"):
            status = "partial"
            scs = F.get("scs_khz", 0)
            sc = f"{scs:.2f}".rstrip("0").rstrip(".")
            num, role = F.get("numerology"), F.get("role")
            hopping = (F.get("n_channels") or 0) >= 2
            kind = "hopping" if hopping else "narrowband burst"
            if sid:                                   # identified by its preamble (walksnail.py)
                label = f"{sid['system']}-like goggle / VRX uplink (preamble)"
            elif role == "drone":
                label = f"OFDM {'hopping ' if hopping else ''}RC uplink-like ({NUMEROLOGY_NAMES.get(num, num)} numerology, {sc} kHz SCS)"
            elif role == "infrastructure":
                label = f"OFDM fixed-wireless uplink-like ({NUMEROLOGY_NAMES.get(num, num)} numerology, {sc} kHz SCS)"
            else:
                label = f"unknown OFDM {kind} link ({sc} kHz SCS)"
            reason = (f"narrowband CP-OFDM bursts ({'hopping between channels' if hopping else 'on one channel'}), "
                      "found and measured blindly; no protocol receiver identified them")
            mod = f"OFDM {sc} kHz SCS, CP {F.get('cp_us')} us, ~{F.get('hop_bw_mhz')} MHz hops"
            pl = F.get("paired_link_mhz") or []
            ev = (f"blind CP-OFDM hops: Tu {F.get('tu_us')} us, CP {F.get('cp_us')} us, {len(em)} hop(s) on this "
                  f"channel ({F.get('channel_mhz')} MHz), {F.get('n_hops')} hops on {F.get('n_channels')} channel(s) in "
                  f"the capture, {F.get('hop_us')} us x {F.get('hop_bw_mhz')} MHz each, hop period "
                  f"{F.get('hop_period_ms')} ms" + (f"; same numerology as the OFDM link at {pl} MHz" if pl else ""))
            if sid:
                reason = (f"identified by its sync sequence ({sid['sequence']}); the payload is proprietary / "
                          "encrypted")
                ev = (f"matched preamble search: {F.get('n_hops')} burst(s) of {F.get('hop_us')} us x "
                      f"{F.get('hop_bw_mhz')} MHz at {F.get('channel_mhz')} MHz, preamble z {F.get('preamble_z')}, "
                      f"burst period {F.get('hop_period_ms')} ms; OFDM Tu {F.get('tu_us')} us, CP {F.get('cp_us')} us "
                      "(bench numerology)")
        else:
            status = "partial"
            scs = F.get("scs_khz", 0)
            sc = f"{scs:.2f}".rstrip("0").rstrip(".")
            role, num = F.get("role"), F.get("numerology")
            hop_like = F.get("unsegmented") == "short_or_hopping_bursts"   # strong but unsegmented: role unknown
            if sid and sid.get("label"):                   # identified by a fixed preamble (lightbridge.py)
                label = sid["label"]
            elif sid:
                mdl = sid["model"].get("model")
                label = f"{sid['system']} video link" + (f" ({mdl})" if mdl else "")
            elif F.get("system_like"):                      # LTE PSS without SSS + numerology: inferred, "-like"
                from .catalog import MODELS
                label = (f"{MODELS.get(F['system_like'], (F['system_like'],))[0]}-like drone video link "
                         f"(LTE-like PSS without cell id, {sc} kHz SCS)")
            elif hop_like and role in ("drone", "infrastructure"):
                label = f"OFDM link-like ({NUMEROLOGY_NAMES.get(num, num)} numerology, {sc} kHz SCS)"
            elif role == "drone":
                label = f"OFDM drone video link-like ({NUMEROLOGY_NAMES.get(num, num)} numerology, {sc} kHz SCS)"
            elif role == "infrastructure":
                label = f"OFDM fixed-wireless link-like ({NUMEROLOGY_NAMES.get(num, num)} numerology, {sc} kHz SCS)"
            else:
                label = f"unknown OFDM {'TDD ' if F.get('frame_period_ms') else ''}link ({sc} kHz SCS)"
            if hop_like:
                label += ", short or hopping bursts"
            elif F.get("low_snr"):                          # confirmed over the whole capture but below the burst floor
                label += ", low SNR"
            if F.get("band_context") and not (sid and sid.get("label")):   # outside the ISM / FPV bands (PLAN G8)
                label += " in the " + F["band_context"].split(" (")[0]
            reason = (f"CP-OFDM link found blindly and identified by its sync sequence ({sid['sequence']}); the "
                      "payload is proprietary / encrypted" if sid else
                      "CP-OFDM link found and measured blindly; the numerology resembles a known system but no "
                      "protocol receiver identified it" if role in ("drone", "infrastructure") else
                      "CP-OFDM link found and measured blindly; numerology unknown, no protocol to decode")
            mod = f"OFDM {sc} kHz SCS, CP {F.get('cp_us')} us"
            if hop_like:
                bursts = ("CP confirmed over the whole capture at a high SNR, but no burst could be segmented: short "
                          "or hopping bursts (e.g. an RC uplink) or a piece of a stronger signal; role not claimed")
                tail = (f"symbol-rate line z {F.get('line_z')}, {F.get('strong_windows')} strong 1 ms windows, "
                        f"ACF z {F.get('acf_z')}, SNR {F.get('link_snr_db')} dB")
            elif F.get("low_snr"):
                bursts = ("CP confirmed over the whole capture but each burst is below the per-symbol floor "
                          "(far / minimal-hardware drone)")
                tail = (f"symbol-rate line z {F.get('line_z')}, {F.get('strong_windows')} strong 1 ms windows, "
                        f"ACF z {F.get('acf_z')}, SNR {F.get('link_snr_db')} dB")
            else:
                bursts = f"{len(em)} burst(s), duty {F.get('duty_cycle')}, frame period {F.get('frame_period_ms')} ms"
                tail = (f"symbol-rate line z {F.get('line_z')}, {F.get('strong_windows')} strong 1 ms windows, "
                        f"SNR {F.get('link_snr_db')} dB")
            ev = (f"blind CP-OFDM: Tu {F.get('tu_us')} us, CP {F.get('cp_us')} us ({F.get('cp_fraction')} Tu), "
                  f"{F.get('bw_mhz')} MHz at {F.get('carrier_mhz')} MHz, {bursts}, {tail}")
            if F.get("found_by") == "lightbridge_preamble":   # below the CP floor: found by its preamble only
                reason = (f"identified by its fixed preamble ({sid['sequence']}) in a matched search below the CP "
                          "floor; the video payload is proprietary / encrypted")
                ev = (f"matched preamble search: {F.get('n_preambles')} preamble(s) at {F.get('preamble_times_ms')} ms, "
                      f"z {F.get('preamble_z')}, period {F.get('preamble_period_ms')} ms, carrier "
                      f"{F.get('preamble_carrier_mhz')} MHz, SNR {F.get('link_snr_db')} dB; numerology from the "
                      f"template: Tu {F.get('tu_us')} us, CP {F.get('cp_us')} us, {F.get('used_subcarriers')} "
                      f"subcarriers, {F.get('bw_mhz')} MHz")
            elif F.get("preamble_z") is not None and sid:
                ev += (f"; Lightbridge preamble: {F.get('n_preambles')} at {F.get('preamble_times_ms')} ms, z "
                       f"{F.get('preamble_z')}, period {F.get('preamble_period_ms')} ms")
            if F.get("band_context"):
                ev += f"; band: {F['band_context']}"
            tx = F.get("tx_antennas") or {}
            if tx.get("tx_antennas") == 2:                  # inferred from the data statistics: "-like"
                scheme = "STBC" if tx["verdict"] == "2tx_stbc_like" else "SFBC"
                label = label[:-1] + f", 2-TX {scheme}-like)" if label.endswith(")") else label + f" (2-TX {scheme}-like)"
                mod += f", 2 transmit antennas ({scheme}-like)"
            if tx.get("verdict"):
                ev += f"; transmit streams: {tx['verdict']}" + (f" ({tx['note']})" if tx.get("note") else "")
            if F.get("sync"):
                ev += "; sync: " + ", ".join(_seq_text(q) for q in F["sync"][:3])
            if F.get("lte_pss"):
                p = F["lte_pss"]
                ev += (f"; LTE PSS N_ID2 {p['nid2']} (root {p['root']}) at {p['carrier_mhz']} MHz, window SNR "
                       f"{p['window_snr_db']} dB, {p['pss_instances']}/{p['pss_total']} on the 5 ms grid, no SSS "
                       "(cell id): not an LTE cell / Herelink")
            sc = F.get("system_candidates") or []
            if sc and not sid:
                ev += (f"; most like {sc[0]['system']} (research catalog, matched {', '.join(sc[0]['matched'])}"
                       + (f"; conflicts {', '.join(sc[0]['conflicts'])}" if sc[0]['conflicts'] else "") + ")")
        return result(status, self.method, self.steps, fields, reason, label=label,
                      confidence=e.confidence, modulation=mod, evidence=ev,
                      span=(min(x.f_lo_mhz for x in em) * 1e6, max(x.f_hi_mhz for x in em) * 1e6))


def _seq_text(q):
    """One sync sequence as text: 'ZC-601 root 155 (contiguous, 6 symbols, burst position 0)'."""
    name = f"ZC-{q['length']} root {q['root']}" if q.get("root") is not None else f"ZC u/L {q['u_over_l']}"
    return f"{name} ({q['mapping']}, {q['n_symbols']} symbols, burst position {q['burst_position']})"


def _carry_fingerprint(F, host):
    """A blind link dropped in favour of a protocol receiver's signal hands it its sync fingerprint: the system
    (and model-like) it identifies, which the protocol receiver may not resolve (DJI O4 / O4+ / O2 generation)."""
    sid = F.get("system_id")
    if not F.get("sync") and not sid:
        return
    hf = host.decoded.setdefault("fields", {})
    hf["sync"] = F.get("sync")
    if not sid:
        return
    hf["system_id"] = sid
    mb = hf.get("model")
    if not mb or mb.get("model") is None:
        hf["model"] = sid["model"]
    mdl = sid["model"].get("model")
    tag = f" ({sid['system']}" + (f", {mdl}" if mdl else "") + ")"
    if tag not in host.label:
        host.label += tag
    host.evidence += f"; sync fingerprint (digital_vtx): {sid['sequence']} -> {sid['system']}"


def _times(s):
    return [(e.start_us, e.end_us) for e in s.features.get("_emissions", [])]


PLUGINS = [DigitalVtxDecoder()]
