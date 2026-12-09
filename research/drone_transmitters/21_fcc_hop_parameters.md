# 21 — FCC test-report RF parameters (Skydroid, SIYI, Autel)

Retrieved 2026-11-28. The fccid.io index pages and the report PDFs (exhibit URL + `.pdf`) were readable through
WebFetch. Text was extracted with `pdftotext -layout`. Page numbers are PDF page numbers.

Tags: **[D]** = stated in the document. **[derived]** = my arithmetic, shown in full. **[U]** = inference.
**NOT IN DOC** = the filing does not give this value.

**Caveat for every table.** The labs test in a forced engineering mode: continuous TX, a fixed channel, or
"duty > 98 %". Burst timing from these tests describes the test mode, not normal linked operation. The exception
is the FHSS dwell tests (§15.247(a)(1)), which measure the radio while it hops. No filing below makes its
Operational Description public (it is listed as metadata only), so the hop sequence and frame structure are never
public.

---

## 1. Skydroid T12 / R12 (FCC ID 2ATGZQZYZT12)

Source: *DXX REPORT* (GTS report GTS201905000091F01, 26 pp., 2019-06-05).
URL: https://fccid.io/2ATGZQZYZT12/Test-Report/DXX-REPORT-4320219.pdf

The grant is filed as Part 15.249 (DXX, low-power), not 15.247. Because of that, the report has **no hopping,
dwell or separation tests**.

| Parameter | Value | Tag / source |
|---|---|---|
| Product name in the filing | "2.4G video transmitter", TX T12 / RX R12, only T12 tested | [D] p.1, p.5 |
| Band | 2420–2480 MHz | [D] p.5 |
| Channels | 31 "independent channels"; "**each radio system uses 12 different channels**; by using various switch-on times, hopping scheme and channel frequencies…" | [D] p.5 remark 4 |
| Channel spacing | The EUT description says "Channel Separation: 1MHz", but the channel table lists 2420, 2422 … 2480, which is **2 MHz**. The 2 MHz table is the consistent one. | [D] p.5 / p.6 (internal conflict) |
| Modulation | GFSK | [D] p.5 |
| 20 dB bandwidth | 1.622–1.645 MHz (module 1), 1.623–1.633 MHz (module 2) | [D] p.23 |
| 99 % OBW | NOT IN DOC | — |
| Antennas | 2, "can synchronous transmission only" (both modules always TX together), 2.0 dBi | [D] p.5 |
| Field strength | 91.85–93.76 dBuV/m @ 3 m (axis scan). This is about −1.5 dBm EIRP (93.76 − 95.2). | [D] p.6; EIRP [derived] |
| Test duty cycle | "> 98 %" (forced continuous TX) | [D] p.6 |
| Dwell / hop rate / burst on-time / period | **NOT IN DOC** (not required under 15.249) | — |
| Video bandwidth modes | **NOT IN DOC**. The only emission tested is 1.6 MHz GFSK, so the "video" in the product name must use this narrow GFSK link or be untested. | [U] |

## 2. Skydroid H12 (2ATGZQZYZH12), 2.4 GHz FHSS link

Sources:
- *Test report 2.4G part 1* (GTSL202105000265F03): https://fccid.io/2ATGZQZYZH12/Test-Report/Test-report-2-4G-part-1-5323582.pdf
- *Test report 2.4G part 2*, its appendix: https://fccid.io/2ATGZQZYZH12/Test-Report/Test-report-2-4G-part-2-5323583.pdf

| Parameter | Value | Tag / source |
|---|---|---|
| Band / channels | 2420–2480 MHz, 31 channels (2420 + 2k MHz) | [D] part 1 p.5 |
| Modulation | **QPSK** (T10 and T12 state GFSK) | [D] part 1 p.5 |
| Spacing | 2.000 MHz | [D] part 2 p.12 |
| Hopping channels | 31 | [D] part 2 p.13 |
| 20 dB BW | 1.455–1.561 MHz | [D] part 2 p.1 |
| 99 % OBW | 1.483–1.495 MHz | [D] part 2 p.5 |
| Pulse (burst) on-time | 0.334 ms (ANT1), 0.350 ms (ANT2) | [D] part 2 p.15 |
| Dwell test | 474 pulses (ANT1) / 434 (ANT2) on one channel in a 14 s window, giving a dwell of 158.3 / 151.9 ms | [D] part 2 p.15 |
| Per-channel revisit | 14 s / 474 = **29.5 ms** (ANT1); 14 / 434 = 32.3 ms (ANT2) | [derived] |
| Aggregate hop interval if all 31 channels are used equally | 29.5 / 31 = **0.95 ms** | [derived, U] |
| Aggregate hop interval if a 10-channel set is used | 29.5 / 10 = 2.95 ms | [U]. T12 states 12 channels per system. |
| Conducted power | −2.4 to −0.6 dBm per antenna, SISO | [D] part 2 p.5–6 |
| Antennas | 2 × 1.0 dBi, "SISO mode only" | [D] part 1 p.5 |

Other H12 grants (index page): DTS 2402–2480 MHz at 1.2 mW (BLE); U-NII 5745–5825 MHz at 4.7 mW with
20/40/80 MHz modes (Wi-Fi 802.11a/n/ac, report F04).

## 3. Skydroid T10 (2ATGZQZYZT10), 2.4 GHz FHSS link

Sources:
- *Test report 2.4G part 1* (GTS202107000017F03): https://fccid.io/2ATGZQZYZT10/Test-Report/Test-report-2-4G-part-1-5372611.pdf
- *part 2*: https://fccid.io/2ATGZQZYZT10/Test-Report/Test-report-2-4G-part-2-5372612.pdf

| Parameter | Value | Tag / source |
|---|---|---|
| Band / channels / spacing | 2420–2480 MHz, 31 channels, 2 MHz | [D] part 1 p.5 |
| Modulation | GFSK | [D] part 1 p.5 |
| Measured separation | 2008–2017 kHz | [D] part 2 p.12 |
| Hopping channels | 31 | [D] part 2 p.16 |
| 20 dB BW | 1.442–1.457 MHz | [D] part 2 p.1 |
| 99 % OBW | 1.447–1.452 MHz | [D] part 2 p.5 |
| Pulse on-time (Ton) | 0.3333–0.3500 ms | [D] part 2 p.18 |
| Pulses per channel | **62 per second**. The formula on the page: dwell = Ton × 62 × 0.4 s × 31 = 256.24 ms | [D] part 2 p.18 |
| Per-channel revisit | 1 / 62 = **16.1 ms** | [derived] |
| Aggregate hop interval if all 31 channels are used | 16.1 / 31 = **0.52 ms**. This is barely longer than the 0.33 ms Ton, giving a duty of about 64 %. | [derived, U] |
| Power / antennas | −1.18 to −0.93 dBm conducted; 2 × 2.0 dBi, SISO | [D] part 2 p.5–6; part 1 p.5 |

## 4. Skydroid G12 (2ATGZQZYZG12): "SRD" video/data link, OFDM, *not* FHSS

Sources:
- *Test report15.247 2.4G SRD* (GTSL2025020052F02): https://fccid.io/2ATGZQZYZG12/Test-Report/Test-report15-247-2-4G-SRD-8113116.pdf
- *Appendix 2.4G SRD 10M v1*: https://fccid.io/2ATGZQZYZG12/Test-Report/Appendix-2-4G-SRD-10M-v1-8113117.pdf
- *Appendix 2.4G SRD 20M v1*: https://fccid.io/2ATGZQZYZG12/Test-Report/Appendix-2-4G-SRD-20M-v1-8113118.pdf
- *15.407 5.8G SRD* (F06): https://fccid.io/2ATGZQZYZG12/Test-Report/15-407-5-8G-SRD-8113150.pdf
- *Appendix 5.8G SRD 10M*: https://fccid.io/2ATGZQZYZG12/Test-Report/Appendix-5-8G-SRD-10M-8113151.pdf

| Parameter | 2.4 GHz | 5.8 GHz | Tag / source |
|---|---|---|---|
| Channels | 6: 2411 / 2422 / 2433 / 2444 / 2455 / 2466 MHz (11 MHz raster) | 5750 / 5780 / 5800 / 5820 MHz (the text says 5 channels; the table lists 4) | [D] 2.4G p.5; 5.8G p.5 |
| Modulation | OFDM, SISO/MIMO | OFDM, SISO/MIMO | [D] p.5 |
| BW modes | 10 / 20 MHz | 10 / 20 MHz | [D] p.5 |
| 99 % OBW | 10M: 9.35–9.49 MHz; 20M: 18.65–18.81 MHz | 10M: 9.37–9.43 MHz | [D] app. p.11; 5.8G app. p.14 |
| Duty cycle | 29.9 %, "1/T = 0.35 kHz" (same for 10M and 20M) | 29.5–29.9 %, 1/T = 0.35–0.36 kHz | [D] app. p.2 |
| Burst on-time | T = 1 / 0.35 kHz = **2.86 ms** | 2.78–2.86 ms | [derived] (assumes the "1/T" column means 1/T_on, as in this lab's other reports) |
| Burst period | 2.86 / 0.299 = **9.6 ms** | ≈ 9.5 ms | [derived, U] |
| Power | MIMO 16.6–18.0 dBm (10M) | grant: 35 mW SISO / 61 mW MIMO | [D] app. p.6; index page |
| Antennas | 2 × 3.9 dBi | 2 × 2.73 dBi | [D] p.5 |
| Hopping / dwell | NOT IN DOC (tested as DTS / U-NII, fixed channel) | same | — |

## 5. Skydroid H16 (2ATGZQZYZH16): 2.4 GHz video link

Source: *GTS202010000110F05*: https://fccid.io/2ATGZQZYZH16/Test-Report/GTS202010000110F05-5022116.pdf

| Parameter | Value | Tag / source |
|---|---|---|
| Band / raster | 2410–2470 MHz, 13 channels at 5 MHz spacing | [D] p.5 |
| Modulation (as filed) | "Direct Sequence Spread Spectrum (DSSS)". This is a DTS boilerplate label; a ~18 MHz wide link is most likely OFDM. | [D] p.5; [U] |
| −6 dB BW | 17.99–18.08 MHz | [D] p.15 |
| Burst on-time / period (test mode) | T_on 1.00–1.01 ms, period 10.0 ms, duty 10 % | [D] p.13 |
| Conducted power | 18.1–20.4 dBm (grant: 110 mW) | [D] p.13 |
| Antenna | 1 × 3.0 dBi integral, SISO | [D] p.5–6 |

H16 also has 2.4 GHz Wi-Fi, BT/BLE and U-NII 5180–5240 / 5745–5825 MHz grants (Wi-Fi 802.11a/n/ac, report F03).
The H16 filing contains no FHSS RC test.

## 6. Skydroid H30 (2ATGZQZYZH30) — index only

Grants (index page https://fccid.io/2ATGZQZYZH30): DTS 2404–2476.5 MHz at 6.8 mW (likely the proprietary link,
since its raster is not Wi-Fi or BT); Wi-Fi 2412–2462 MHz; BT 2402–2480 MHz; U-NII 5745–5825 MHz at 14 mW.
I did not read the reports (Test Report 1–6). Raster, bandwidth and timing: NOT READ.

---

## 7. SIYI (grantee 2AZBB)

FCC IDs on file (https://fccid.io/2AZBB): MK15TX, MK15RX, HM30, SYMK32, VD32T/R. **There is no FCC filing for
MK15E, MK32E, MK32's 2.4 GHz link or FT24.** Every SIYI link grant is U-NII 5745–5825 MHz.

### MK15 transmitter (2AZBB-MK15TX), 5.8 GHz

Source: *Test Report*: https://fccid.io/2AZBB-MK15TX/Test-Report/Test-Report-5485574.pdf (appendices only, 26 pp.)

| Parameter | Value | Tag / source |
|---|---|---|
| Band | 5745–5825 MHz; tested at 5745 / 5785 / 5825 MHz | [D] grant; app. A1 p.1 |
| Test mode | "11A" (20 MHz OFDM engineering mode) | [D] app. A1 p.1 |
| 26 dB EBW | 19.0–21.4 MHz | [D] p.1 |
| 99 % OCB | 17.05–17.75 MHz | [D] p.5 |
| 6 dB EBW | 15.8–17.6 MHz | [D] app. A3 |
| Burst duration / period / duty (test mode) | 5745 MHz: 1.79 / 5.03 ms (35.6 %) and 1.79 / 2.65 ms (67.6 %); 5785 MHz: 1.99 / 3.33 ms (59.8 %) and 1.01 / 2.51 ms (40.2 %); 5825 MHz: 1.99 / 3.56 ms (55.9 %) | [D] app. F p.23 |
| Antennas | 2 (Ant1/Ant2 both measured) | [D] |
| Conducted power | 68.1 mW (grant) | [D] index page |
| Hop channels / dwell / narrowband RC hop | **NOT IN DOC** | — |

### HM30 (2AZBB-HM30), 5.8 GHz

Source: *Test Report* (report no. 18220WC10285001): https://fccid.io/2AZBB-HM30/Test-Report/Test-Report-5671654.pdf

| Parameter | Value | Tag / source |
|---|---|---|
| Band / test mode | 5745–5825 MHz, "11A" | [D] |
| 26 dB EBW | ≈ 20.0 MHz | [D] p.1 |
| 99 % OCB | 17.75–17.86 MHz | [D] p.5 |
| 6 dB EBW | 11.6–16.1 MHz | [D] app. A3 |
| Burst / period / duty (test mode) | 1.31–1.32 ms / 1.36 ms / 96–97 % | [D] app. E p.24 |
| Conducted power | 21.3 mW (grant) | [D] index |
| Hop / dwell | **NOT IN DOC** | — |

### MK32 (2AZBB-SYMK32)

The only test report is the ground station's **802.11a Wi-Fi**: 5745–5825 MHz, 5 × 20 MHz channels, OFDM
(report LCSA041423008EA, p.6), at 4.7 mW. **The MK32 link radio (2.4 GHz FHSS + video) is not in the FCC
filing.**

---

## 8. Autel

### Smart Controller SE V2 (2AGNTEF62), the "image transmission" link

Sources:
- *2.4G image transmission – FCC ID Test report* (ZKT-240801L9141E-4, 36 pp.): https://fccid.io/2AGNTEF62/Test-Report/2-4G-image-transmission-FCC-ID-Test-report-7883703.pdf
- *Appendix IV-2.4G 1.4M RF Test Report*: https://fccid.io/2AGNTEF62/Test-Report/Appendix-IV-2-4G-1-4M-RF-Test-Report-7883586.pdf

| Parameter | 1.4 MHz mode | 10 MHz | 20 MHz | Tag / source |
|---|---|---|---|---|
| Centre range | 2403.5–2475.5 MHz | 2407.5–2471.5 MHz | 2412.5–2462.5 MHz | [D] report p.9 |
| Channels | 73 | 65 | 51 | [D] p.9 |
| Channel raster | 1 MHz | 1 MHz | 1 MHz | [D] p.9 |
| Modulation | QPSK & 16QAM (no subcarrier count, FFT size or sample rate stated) | same | same | [D] p.9 |
| Equipment class | DTS (15.247(a)(2)), **not FHSS** | | | [D] grant |
| 99 % OBW | **1.100–1.109 MHz** | — | — | [D] app. p.6 |
| 6 dB BW | 1.121–1.125 MHz | — | — | [D] app. p.10 |
| Test duty cycle | T_on 100 ms / period 100 ms, i.e. 100 % (forced continuous) | | | [D] app. p.2 |
| Power | MIMO 25.5–26.5 dBm average conducted (EIRP ≤ 28.9 dBm) | | | [D] app. p.14 |
| Antennas | 2 (2.4 / 2.3 dBi), MIMO | | | [D] p.9 |

The 1.4 / 10 / 20 MHz modes on a 1 MHz raster look like LTE-like SC-FDMA/OFDM numerology [U]. The 1.4 MHz mode is
the narrow link our catalog sees. The filing also has 900 MHz modes (904–926 MHz; 1.4 / 10 / 20 MHz) and
5.7 GHz modes (5728–5847 MHz). Those appendices were not read.

### EVO II V3 (2AGNTMDC240958A) and EVO Lite (2AGNTMDXM2409A)

EVO II V3 grant (index page): DTS 904–926 MHz (520 mW) and 2403.5–2475.5 MHz (176 mW); U-NII 5728–5847 MHz
(537 mW). The grant note says "1.4 MHz, 10 MHz and 20 MHz bandwidth modes". These are the same plan and centre
range as the SE V2 controller [D] (index page). I did not read the 7 report parts. The EVO Lite was not read.

---

## 9. Check against our catalog rows

| Catalog row | Catalog (BW × on-time / period) | FCC says | Verdict |
|---|---|---|---|
| Skydroid H12 | 6.06 MHz × 0.25 ms / 2.97 ms | FHSS 31 × 2 MHz, 99 % OBW 1.49 MHz [D]; pulse 0.334 ms [D]; per-channel revisit 29.5 ms [derived] | **BW does not match** (1.5 vs 6.06 MHz). On-time is close (0.33 vs 0.25 ms). 2.97 ms × 10 channels = 29.7 ms ≈ the 29.5 ms revisit, so a ~10-channel active set fits [U]. The 6.06 MHz measurement is likely not this FHSS emission, or is several hops merged. |
| Skydroid T10 | 5.27 MHz × 0.27 ms / 2.91 ms | FHSS 31 × 2 MHz GFSK, 99 % OBW 1.45 MHz [D]; Ton 0.333 ms [D]; 62 pulses/s/channel → 16.1 ms revisit [derived] | **BW does not match.** 16.1 / 2.91 = 5.5 channels would be the implied active set, which is implausible [derived]. If all 31 channels are used, the hop interval is 0.52 ms, not 2.91 ms. |
| Skydroid T12 | — | GFSK, 20 dB BW 1.63 MHz, 31 ch @ 2 MHz, "12 channels per system" [D] | No timing in the doc (15.249 filing). |
| SIYI MK15E | 3.32 MHz × 1.55 ms / 4.99 ms | **No FCC filing for MK15E.** The MK15 (5.8 GHz) filing shows only a 17.6 MHz 99 % OCB OFDM test mode with 1.0–2.0 ms bursts in 2.5–5.0 ms periods [D]. | Cannot verify the 3.32 MHz hop. The MK15 5.8 GHz test bursts (1.79 ms / 5.03 ms) resemble the 1.55 / 4.99 ms timing, but the bandwidth differs. |
| SIYI MK32E | 7.23 MHz × 0.47 ms / 5.01 ms | **No link filing** (MK32 FCC covers its 802.11a Wi-Fi only) | Cannot verify. |
| Autel (SkyLink) | 1.2 MHz × 0.8 ms | 1.4 MHz mode: 99 % OBW 1.10 MHz, 6 dB 1.12 MHz, 73 centres on a 1 MHz raster, DTS, MIMO [D] | **BW consistent.** 0.8 ms on-time: NOT IN DOC (the test was 100 % continuous). |

## 10. What remains unknown

- **Skydroid T12:** dwell, hop rate, the 12-channel set, burst timing. The only route is a bench capture; the
  filing's Operational Description is confidential.
- **Skydroid H12 / T10:** the hop sequence and the active-set size. The documents give per-channel pulse counts
  only. The ~6 MHz emissions in our catalog are not described in any Skydroid FHSS filing.
- **SIYI:** no FCC filing for any 2.4 GHz link (MK15E, MK32/MK32E, FT24). For MK15 / HM30 5.8 GHz, the documents
  give only the 20 MHz OFDM test mode: there is no RC-hop raster, no dwell and no subcarrier numerology. Not
  searched in this pass: CE/RED reports, ISED REL and Chinese sources (思翼 MK15 带宽 信道).
- **Autel:** on-time, hop/frame timing, and OFDM numerology (FFT size, SCS, sample rate) are not in any report read.
  Not read: the EVO II V3 report parts 1–7, EVO Lite, and the SE V2 900 MHz and 5.7 GHz appendices.
