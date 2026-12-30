"""Pipeline plugin: LTE cells as capture-level signals (owns its band)."""
from __future__ import annotations

from spectrum_intel.core.bands_india import band_keys, lte_earfcn_dl

from types import SimpleNamespace

import numpy as np

from spectrum_intel.decode.base import Decoder, receiver_signal, result, searchable
from .cellsearch import (LTE_BANDS, OCC, OFS, ROOTS, WEAK_EXCESS_DB, WEAK_MAX_RASTERS, bandwidth_from_energy,
                         raster_grid, search_cells, sss_decisive, weak_regions, wide_ppm_search)
from . import network as NET


# energy SNR of a candidate: the PSS correlates over many symbols, so a carrier only a few dB over the floor in
# energy still gives a decisive PSS/SSS (B28 at 760.5 MHz: 3.6 dB energy, PSS z 77)
CAND_SNR_DB = 3.0
WEAK_ENERGY_MIN_DB = 0.0             # energy signals 0-3 dB: searched after the weak regions (bench 2026-12-23),
WEAK_ENERGY_MAX_RASTERS = 24         # with their own raster budget


class LteDecoder(Decoder):
    name = "lte"
    protocol = "3GPP LTE (E-UTRA) downlink"
    capture_level = True

    def can_decode(self, sig, ctx):
        return bool(set(band_keys(sig.f0, sig.f1)) & set(LTE_BANDS))

    @staticmethod
    def _weak(ctx):
        """Weak-carrier regions (cellsearch.weak_regions) inside LTE bands and the usable band, as pseudo energy
        signals (continuous over the block, SNR from the mean excess)."""
        lo, hi = getattr(ctx.det, "usable_hz", (ctx.cap.fc - 0.475 * ctx.cap.fs, ctx.cap.fc + 0.475 * ctx.cap.fs))
        out = []
        for f0, f1, edb in weak_regions(ctx.det, lo, hi):
            if not set(band_keys(f0, f1)) & set(LTE_BANDS):
                continue
            snr = float(10 * np.log10(max(10 ** (edb / 10) - 1, 1e-3)))
            out.append(SimpleNamespace(f0=f0, f1=f1, fc=(f0 + f1) / 2, bw=f1 - f0, snr_db=snr, weak=True,
                                       bursts=[SimpleNamespace(t0=0.0, t1=ctx.cap.duration, kind="continuous")]))
        return out

    def _ppm(self, ctx, cand):
        if "ppm" in ctx.cache:
            return ctx.cache["ppm"]
        cal = ctx.cache.get("sweep_ppm")
        if cal is None and cand:
            top = sorted(cand, key=lambda s: -s.snr_db)[:3]
            cal = wide_ppm_search(ctx.ch, [round(s.fc / 100e3) * 100e3 for s in top])
            if cal:
                cal["source"] = "this capture: strongest PSS, +-500 kHz search"
        ctx.cache["ppm"] = cal
        return cal

    def capture_signals(self, ctx):
        # Continuous carriers >= 6 dB (energy) are searched as always. Bursty or weaker energy is searched too
        # (a lightly loaded downlink carries little more than its reference signals, so its energy detection
        # is split into bursts; the PSS gains over many symbols), but there only an SSS-resolved cell counts.
        inb = [s for s in ctx.det.signals
               if searchable(s, ctx.cap) and s.snr_db >= CAND_SNR_DB and s.bw >= 1.0e6 and self.can_decode(s, ctx)]
        base = [s for s in inb if s.snr_db >= 6 and any(b.kind == "continuous" for b in s.bursts)]
        extra = sorted((s for s in inb if s not in base), key=lambda s: -s.bw)
        # the mean-power regions (WEAK_MAX_RASTERS rasters), then weak energy (0 dB <= SNR < CAND_SNR_DB, strongest
        # first; WEAK_ENERGY_MAX_RASTERS rasters): searched last, only SSS-resolved cells count
        wen = sorted((s for s in ctx.det.signals if searchable(s, ctx.cap) and s.bw >= 1.0e6
                      and WEAK_ENERGY_MIN_DB <= s.snr_db < CAND_SNR_DB and self.can_decode(s, ctx)),
                     key=lambda s: -s.snr_db)
        weak = self._weak(ctx)
        if not inb and not weak and not wen:
            return []
        cal = self._ppm(ctx, base or inb)
        ppm = cal["ppm"] if cal else 0.0
        out, seen, done = [], set(), set()
        budget = {"weak": WEAK_MAX_RASTERS, "weak_energy": WEAK_ENERGY_MAX_RASTERS}
        for sig, strict in ([(s, False) for s in base] + [(s, True) for s in extra] + [(s, "weak") for s in weak]
                            + [(s, "weak_energy") for s in wen]):
            trigger = None
            if strict in budget:
                trigger = (f"trigger: no energy signal; the 34 ms mean power rises >= {WEAK_EXCESS_DB:g} dB over the "
                           f"floor across {(sig.f0 + 0.55e6) / 1e6:.2f}-{(sig.f1 - 0.55e6) / 1e6:.2f} MHz (weak carrier)"
                           if getattr(sig, "weak", False) else
                           f"trigger: weak energy signal {sig.f0 / 1e6:.2f}-{sig.f1 / 1e6:.2f} MHz ({sig.snr_db:.1f} dB, "
                           f"below the {CAND_SNR_DB:g} dB candidate gate)")
                # a carrier's PSS sits at the centre of its raised band: a wide region is narrowed around its
                # centre to the rasters left in the budget
                if budget[strict] <= 0:
                    continue
                new = [r for r in raster_grid(sig) if int(round(r / 100e3)) not in done]
                if len(new) > budget[strict]:
                    h = (budget[strict] - 1) / 2 * 100e3 + 50e3
                    sig = SimpleNamespace(f0=sig.fc - h - 0.55e6, f1=sig.fc + h + 0.55e6, fc=sig.fc, bw=2 * h + 1.1e6,
                                          snr_db=sig.snr_db, bursts=sig.bursts)
                    new = [r for r in raster_grid(sig) if int(round(r / 100e3)) not in done]
                budget[strict] -= len(new)
            cells = search_cells(ctx, sig, ppm, done if strict else None, ppm_known=cal is not None,
                                 require_sss=strict)
            if not strict:
                done.update(int(round(c / 100e3)) for c in raster_grid(sig))
            for c in cells:
                s = c["sss"]
                if self._band(c["raster_hz"]) == "?":
                    continue                     # an LTE downlink carrier lies in an LTE band (Herelink at 2.41 GHz)
                key = (round(c["raster_hz"] / 100e3), c["nid2"])
                if key in seen:
                    continue
                seen.add(key)
                out.append(self._signal(ctx, sig, c, s, cal, trigger))
        return out

    @staticmethod
    def _system_info(ctx, c):
        """PBCH -> MIB, then PCFICH / PDCCH (SI-RNTI) / PDSCH -> SIB1 (pbch.py, sib1.py). Returns (mib, sib1 result,
        note): a cell that cannot be decoded (extended CP, no complete subframe 0 / 5 in the block, no PSS timing, a
        reserved bandwidth code, a SIB1 needing segmentation) gets a note and never costs the block its other cells.
        Timing values stay out of the report (they vary run to run)."""
        from . import pbch as M, sib1 as S
        if c["sss"]["cp"] != "normal":
            return None, None, "PBCH: extended cyclic prefix not supported"
        try:
            g6, _ = M.front_end(ctx.ch, c)
        except (ValueError, IndexError) as e:
            return None, None, f"PBCH front end: {e}"
        mib = M.decode_mib(g6)
        if not mib:
            return None, None, "PBCH: no CRC-valid MIB in the block"
        if mib.get("dl_bandwidth_n_rb") is None:
            return None, None, "MIB: reserved dl-Bandwidth code"
        cap = ctx.cap
        raw = abs(round(cap.fs / 15e3) * 15e3 - cap.fs) <= 1e-3        # fs a multiple of 15 kHz: grid from the IQ
        try:
            r = S.decode_sib1(ctx.ch, c, mib, g6, iq=(cap.iq, cap.fs, cap.fc) if raw else None)
        except (ValueError, IndexError) as e:
            return mib, None, f"SIB1: {e}"
        return mib, r, None

    @staticmethod
    def _band(raster):
        ea = lte_earfcn_dl(raster)
        return f"B{ea[0]}" if ea else next((v for k, v in LTE_BANDS.items() if k in band_keys(raster, raster)), "?")

    def _signal(self, ctx, sig, c, s, cal, trigger=None):
        steps = [f"carrier hypotheses: 100 kHz EARFCN raster inside {sig.f0 / 1e6:.2f}-{sig.f1 / 1e6:.2f} MHz, "
                 f"receiver error {cal['ppm']:+.2f} ppm applied ({cal['source']})" if cal else
                 "carrier hypotheses: 100 kHz EARFCN raster (receiver ppm unknown, 0 assumed)",
                 "PSS: 3.84 MSps slice, 3 roots, 0 Hz (receiver error known, < 3 kHz residual) or +-5 kHz, "
                 "normalised correlation folded on 5 ms; z >= 15",
                 f"PSS N_ID2 {c['nid2']} z {c['pss_z']:.1f} over {len(c['inst'])} half-frames; CFO refined +-3 kHz",
                 "SSS: 168 N_ID1 x {SF0,SF5} at FDD/TDD x normal/extended CP, maximum-ratio combined with the PSS "
                 "channel estimate (smoothed over 225 kHz), accumulated over half-frames"]
        if trigger:
            steps.insert(0, trigger)
        raster = c["raster_hz"]
        ea = lte_earfcn_dl(raster)
        band = self._band(raster)
        bw = bandwidth_from_energy(ctx.det, c["carrier_hz"])
        half = (OCC[bw] if bw else 1.08e6) / 2
        fields = {"carrier_hz": round(c["carrier_hz"]), "raster_carrier_hz": round(raster),
                  "earfcn": ea[1] if ea else None, "band": band, "nid2": c["nid2"], "pss_fold_z": round(c["pss_z"], 1),
                  "n_half_frames": len(c["inst"]), "pss_isolation": round(c["pss_isolation"] or 0, 2),
                  "receiver_freq_error_hz": round(c["err_hz"]),
                  "receiver_freq_error_ppm": round(c["err_hz"] / raster * 1e6, 2),
                  "channel_bandwidth_hz_from_energy": bw}
        ok = sss_decisive(s)
        mib = r1 = note = None
        if ok:
            mib, r1, note = self._system_info(ctx, c)
        if ok:
            pci = 3 * s["nid1"] + c["nid2"]
            # subframe 0 among the PSS instances found (none when they all fall on subframe-5 half-frames)
            p0 = next((p for k, p in c["inst"] if (k + s["parity"]) % 2 == 0), None)
            sf0 = round(p0 / OFS, 6) if p0 is not None else None
            fields.update(pci=pci, nid1=s["nid1"], duplex=s["duplex"], cyclic_prefix=s["cp"],
                          sss_z=round(s["z"], 1), sss_z_runner_up=round(s["z2"], 1),
                          subframe0_time_s=sf0)
            steps.append(f"SSS N_ID1 {s['nid1']} ({s['duplex']}, {s['cp']} CP): z {s['z']:.1f} vs runner-up "
                         f"{s['z2']:.1f} -> PCI {pci}")
            lab = (f"LTE {band} {s['duplex']} downlink PCI {pci}" + (f" EARFCN {ea[1]}" if ea else "") +
                   (f" {bw / 1e6:g} MHz" if bw else ""))
            ev = (f"LTE PSS (root {ROOTS[c['nid2']]}) every 5 ms z {c['pss_z']:.1f}; SSS N_ID1 {s['nid1']} "
                  f"z {s['z']:.1f} vs {s['z2']:.1f}; carrier on EARFCN raster within {c['err_hz'] / 1e3:+.1f} kHz")
            status, reason, method = ("partial", "physical cell identity decoded; PBCH (MIB) not decoded in this block",
                                      "LTE PSS/SSS cell search (this package)")
            anomalies = []
            if note and not mib:
                steps.append(note)
            if mib:
                nrb = mib["dl_bandwidth_n_rb"]
                fields.update(mib={"dl_bandwidth_n_rb": nrb, "dl_bandwidth_hz": {6: 1.4e6, 15: 3e6, 25: 5e6, 50: 10e6,
                                                                                  75: 15e6, 100: 20e6}[nrb],
                                   "n_tx_ports": mib["n_ports"], "phich_duration": mib["phich_duration"],
                                   "phich_resource": mib["phich_resource"], "sfn": mib["sfn"],
                                   "frames_combined": mib["frames_combined"]})
                steps.append(f"PBCH: CRS channel estimate, SFBC combining, descrambling (4 frame offsets), "
                             f"tail-biting Viterbi, CRC-16 with the antenna mask -> MIB: {nrb} RB, "
                             f"{mib['n_ports']} TX ports, SFN {mib['sfn']}")
                half = 15e3 * 12 * nrb / 2 + 7.5e3
                if not bw:
                    lab += f" {fields['mib']['dl_bandwidth_hz'] / 1e6:g} MHz"
                status, reason, method = ("partial", "MIB decoded; SIB1 not decoded in this block",
                                          "LTE cell search + PBCH / MIB (this package)")
                sib = (r1 or {}).get("sib1")
                occ = (r1 or {}).get("occasions") or []
                if sib:
                    p0 = (sib.get("plmn_identity_list") or [{}])[0]
                    op = NET.operator(p0.get("mcc"), p0.get("mnc"))
                    chk = NET.checks(sib, band)
                    anomalies = [k for k in chk if k["result"] == "anomaly"]
                    fields.update(mcc=p0.get("mcc"), mnc=p0.get("mnc"), operator=op,
                                  plmns=[f"{q['mcc']}-{q['mnc']}" for q in sib.get("plmn_identity_list") or []],
                                  tac=sib.get("tracking_area_code"), cell_identity=sib.get("cell_identity"),
                                  enb_id=sib.get("enb_id"), cell_id_in_enb=sib.get("cell_id_in_enb"),
                                  cell_barred=sib.get("cell_barred"), q_rx_lev_min_dbm=sib.get("q_rx_lev_min_dbm"),
                                  freq_band_indicator=sib.get("freq_band_indicator"),
                                  tdd_config=sib.get("tdd_config"), si_window_length_ms=sib.get("si_window_length_ms"),
                                  system_info_value_tag=sib.get("system_info_value_tag"),
                                  sib_schedule=[dict(period_frames=q["si_periodicity_rf"], sibs=q["sibs"])
                                                for q in sib.get("scheduling_info_list") or []],
                                  sib1_source="combined" if not any(o.get("crc24a_ok") for o in occ) else "single",
                                  network_checks=chk)
                    good = next((o for o in occ if o.get("crc24a_ok")), None)
                    steps.append("SIB1: PCFICH (CFI), PDCCH common search space DCI 1A / 1C with SI-RNTI, PDSCH "
                                 "(QPP turbo, 8 iterations, CRC-24A)" +
                                 (f": CFI {good['cfi']}, DCI {good['dci'].get('format', '')} TBS {good['tbs']}, "
                                  f"RV {good['rv']}" if good else f": {len(occ)} transmissions soft-combined") +
                                 f" -> PLMN {p0.get('mcc')}-{p0.get('mnc')}"
                                 f"{' (' + op + ')' if op else ''}, TAC {sib.get('tracking_area_code')}, "
                                 f"cell identity {sib.get('cell_identity')}")
                    status, reason, method = ("success", "", "LTE cell search + PBCH / MIB + PDCCH / PDSCH SIB1 "
                                              "(this package, 3GPP TS 36.211 / 212 / 213 / 331)")
                    lab += f" {op or 'PLMN ' + str(p0.get('mcc')) + '-' + str(p0.get('mnc'))}"
                    ev += (f"; SIB1 CRC-24A valid: PLMN {p0.get('mcc')}-{p0.get('mnc')}, TAC "
                           f"{sib.get('tracking_area_code')}, cell identity {sib.get('cell_identity')}")
                    for k in anomalies:
                        ev += f"; NETWORK CHECK {k['check']}: {k['detail']}"
                else:
                    why = note or next((o.get("fail") for o in occ if o.get("fail")), "no SIB1 occasion in the block")
                    steps.append(f"SIB1: {len(occ)} occasion(s) (subframe 5, even SFN); {why}")
                    reason = f"MIB decoded; SIB1: {why}"
            res = result(status, method, steps, fields, reason=reason,
                         label=lab, confidence=0.97 if status == "success" else 0.95,
                         modulation="OFDMA 15 kHz SCS (PSS/SSS sync)", evidence=ev,
                         span=(c["carrier_hz"] - half, c["carrier_hz"] + half))
        else:
            steps.append("SSS not decisive" + (f" (best z {s['z']:.1f} vs {s['z2']:.1f})" if s else ""))
            res = result("partial", "LTE PSS/SSS cell search (this package)", steps, fields,
                         reason="LTE PSS found but SSS ambiguous: N_ID1 not resolved",
                         label=f"LTE {band} downlink (PSS N_ID2 {c['nid2']})", confidence=0.85,
                         modulation="OFDMA 15 kHz SCS", span=(c["carrier_hz"] - half, c["carrier_hz"] + half),
                         evidence=f"LTE PSS root {ROOTS[c['nid2']]} every 5 ms (z {c['pss_z']:.1f})")
        tdd = ok and s["duplex"] == "TDD"
        bursts = [(b.t0, b.t1) for b in sig.bursts] if tdd else [(0.0, ctx.cap.duration)]
        out = receiver_signal(bursts, res["span"][0], res["span"][1], res, sig.snr_db, self.name)
        for b in out.bursts:
            b.kind = "continuous" if not tdd else "burst"
        out.features["owns_band"] = True
        if ok and fields.get("network_checks") and any(k["result"] == "anomaly" for k in fields["network_checks"]):
            out.flags.append("lte_network_anomaly")
        return out


PLUGINS = [LteDecoder()]
