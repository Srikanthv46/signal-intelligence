# Indian defence drones: makers, radio links, and what the library can detect / decode (research 2026-12-07)

Scope (user, 2026-12-07): every Indian maker building drones for defence (Army, IAF, Navy, CAPF / MHA), plus foreign
types built or flown in India, so that the library can **detect** them and **decode where possible**. Public sources
only. Tag: `research`.

This file is the summary and the action list. The evidence is in three detail files (tables, notes, numbered
references; every fact tagged):
- `22a_india_defence_platforms.md`: DRDO / ADE, HAL, Tata, Adani-Elbit, Solar, Johnnette, NewSpace, IAI Heron /
  Searcher / Harop, Elbit SkyStriker, MQ-9B, Warmate, V-BAT (63 refs);
- `22b_india_tactical_drones.md`: ideaForge, Asteria, IG Drones, InsideFPV, Adani Agnikaa, Army-built FPVs, Zuppa,
  Dhaksha, Throttle, Garuda, plus the CRPF / MHA / Army **buyer specifications** (51 refs);
- `22c_india_datalinks_spectrum.md`: Indian datalink makers (HAL, DRDO DEAL, BEL, Bharati Exicom, FleetRF, iWave),
  foreign mesh radios (Silvus, Persistent MPU5, Mobilicom, Elsight), Indian delicensed bands, tender band
  requirements, the Chinese-component ban (58 refs).

**Evidence tags** (as in those files): **[D]** datasheet, official page, tender or filing; **[P]** credible press;
**[W]** weak (reseller, idrw, blog, wiki); **[U]** inference. File refs are cited as a-[n], b-[n], c-[n].

---------------------------------------------------------------------------------------------------------------------
## 1. Main findings (plain language)
1. **Indian defence drones radiate five kinds of signal.** No Indian maker publishes its waveform, but the bands are
   known from buyer specifications and a few datasheets:
   - **Hobby FPV links** on Army-built and emergency-bought FPV / kamikaze drones: ExpressLRS-type control at 2.4 GHz
     (and 868 / 915 MHz) and analog 5.8 GHz video. The Army's GeM bids name RadioMaster (137 bids in 2026), SpeedyBee,
     RunCam and other Chinese FPV parts. 580 of 689 tenders for Chinese drone parts came from the Army [P] b-[22,24],
     c-[57]. One Army bid buys "915 MHz ELRS" modules, although 902–928 MHz is not delicensed in India [W] c-[39].
     IG Drones JAGA uses 2.4 GHz ExpressLRS [W] b-[16]. InsideFPV's Army kamikaze uses 2.4 GHz control and 1200 TVL
     5.8 GHz video, so the video is analog [W/U] b-[18].
   - **Licence-free 2.4 / 5.x GHz frequency-hopping links** on the small ISR drones (ideaForge SWITCH / NETRA,
     Asteria, CAPF drones). The DDP pages for SWITCH and NETRA V4 state "frequency hopping & auto channel selection"
     [D] b-[1,4]. Resellers give SWITCH as 2.4 GHz with AES-128 [W] and NETRA V4 as "2.4 or 5 GHz" [W]. CRPF / MHA
     specifications require the S / C band (2–6 GHz), preferably licence-free 2.4 / 5.8 GHz, with ≥ 128-bit AES and
     NavIC; the mapping UAV must hop over ≥ 4 channels [D] b-[37–43], c-[43–46]. ideaForge Q6 V2: in-house IF5064 C2
     at 2.4–2.48535 GHz [D-tc], from file 20.
   - **Military-band links on medium and large drones:**
     - HAL UDLU 1000A: UHF 450–500 MHz, TDD / FDD, **DSSS**, ≤ 5 Mb/s, AES-256, 5 / 20 W [D] a-[18].
     - HAL CDLS: **C-band FDD**, DSSS uplink, 10 uplink / 5 downlink channels, downlink ≤ 16 Mb/s, AES-256, 250 km
       [D] a-[17].
     - DRDO DEAL: a C-band LOS link (TAPAS, trials in 2025) [W] a-[3,16], and an **L-band 2×2** compact link for small
       UAVs, loitering munitions and swarms (in development, Oct 2026) [W] a-[15].
     - IAI ELK-1882 suite (Heron): wideband C-band LOS, plus UHF / L / S backup links with **frequency hopping and
       spread spectrum** [D] a-[26].
     - MQ-9B: C-band LOS [D] a-[44].
     - Shield AI V-BAT (Army, 2026): MPU5 or C-band radio [W] a-[59].
     - The Army's GeM bid for 101 EW-resistant drones (28 Nov 2026) asks for a **sub-GHz FHSS link at ≥ 100 hops/s**
       [W] b-[44].
   - **Cooperative emitters:** MQ-9B carries TCAS / ADS-B / IFF [D] a-[44,47], so it appears at 1030 / 1090 MHz. Its
     Inmarsat backup uplink is in the L band (1626.5–1660.5 MHz) [D] a-[44].
   - **Nothing at all:** fibre-optic FPVs (Army bid for 290; the CRPF draft has a fibre mode) and fibre-tethered drones
     (Throttle) emit no RF [D/W] b-[28,43,45]. Satcom on Heron, TAPAS and MQ-9B is Ku / X / Ka, above 6 GHz.
2. **Loitering munitions publish no band at all.** This covers Nagastra-1 / 1R / 2, ALS-50, SkyStriker / NIBE, JM-1,
   Warmate and the Tata / NIBE order for 840 long-range munitions. The vendor menus are IAI ELTA LOS C / S / UHF plus
   5G [D] a-[36], Elbit S or C [D, snippet] a-[42] and DEAL L-band [W] a-[15]. Small Indian munitions (Nagastra, JM-1;
   5–15 km operator range) may use COTS ISM modems, but no source says so [U].
3. **No public source puts Silvus, Doodle Labs, Microhard, Persistent MPU5, Herelink or SIYI on an Indian military
   drone** (b note 4, c §B.1). The exceptions are V-BAT (MPU5 in US variants) and an Israeli ISR drone for an Indian
   project with Mobilicom SkyHopper [P] c-[25]. Elsight Halo (bonded 4G / 5G) is used by Indian makers [P] c-[26];
   it appears as an ordinary LTE / NR phone uplink and cannot be identified by its PHY [U].
4. **Indian datalink makers give the band, rate, duplex and "DSSS / FHSS" claims, never the numerology.** Bharati
   Exicom claims UHF / L / S / C SDR mesh links, adaptive FHSS and LPI, and says it equips "most unmanned platforms
   flying in India" [W] c-[13]. iWave FPS 8408: 806–826 / 1428–1448 MHz, 8 MHz channels, AES-128 [D] b-[34]. FleetRF
   (Army anti-jam link contract, Nov 2025): band unknown [P] c-[14].
5. **None of these links can be decoded.** Every military link is encrypted (AES-128 / 256, COMSEC / TRANSEC), and
   no PHY is published. Decoding is possible only for the hobby links (ELRS packets, analog video picture) and the
   cooperative emitters (Mode S / ADS-B). For everything else the reachable goal is: **detect**, **measure** (band,
   width, duplex, DSSS chip rate, hop width / dwell / period, OFDM numerology, MIMO), **give band context**, and
   later **fingerprint** the unit (carrier ppm, as for the DJI O4).

---------------------------------------------------------------------------------------------------------------------
## 2. Maker → emission → library coverage
Coverage: **D** = detected and labelled today; **Dec** = decoded today; **d** = detected only as a generic / unknown
emission; **gap** = missed or mislabelled today (see §3). Bands are from the files above; "?" = unpublished.

| Maker / platform | Service | What it radiates (best evidence) | Library today |
|---|---|---|---|
| Army-built FPV kamikaze; InsideFPV; Adani Agnikaa VTOL-1 (?); Army emergency FPV buys | Army | ELRS 2.4 GHz / 868 / 915 MHz control; analog 5.8 GHz video [W/U] | **Dec** ELRS packets (`expresslrs`), **Dec** analog picture (`analog_fpv_video`); Crossfire / FrSky / FlySky **D** (`rc_link`) |
| IG Drones JAGA | Army | ELRS 2.4 GHz [W] | **Dec** (`expresslrs`); video link unknown |
| ideaForge SWITCH 1.0 / V2, NETRA V4 / V4+ / 5, Q6 V3, ZOLT | Army, CAPF, police | in-house FHSS + auto channel selection, 2.4 (5) GHz, AES-128 [D/W]; hop width / dwell ? | **d** energy bursts; hop train **not reported** unless it matches a catalogued model (**gap I3**); OFDM part, if any, **D** blind CP-OFDM (`ofdm_data_link`) |
| ideaForge Q6 V2 | civil / police | IF5064 2.4–2.48535 GHz [D-tc] | as above |
| Asteria AT-15, A200 | Army / CAPF (marketed) | licence-free "digital MIMO" link, AES-128 [W] | **D** blind CP-OFDM if OFDM; else **d** |
| Zuppa Ajeet (> 500), Dhaksha logistics, Garuda defence, Marut | Army | ? (Garuda's agri line uses Skydroid H12) | Skydroid / SIYI hops **D** (`drone_hopping_link`, timing match); others **d** |
| HAL UDLU 1000A (UAVs / helicopters) | ? | UHF 450–500 MHz, DSSS, TDD / FDD, ≤ 5 Mb/s [D] | **gap I1 / I2** (no DSSS detector; UHF not in the blind-link ranges) |
| HAL CDLS; DRDO DEAL C-band LOS (TAPAS, Archer-NG?); IAI Heron Mk I / II, Searcher; MQ-9B; V-BAT C-band | IAF, Army, Navy | C-band LOS (4.4–5.1 GHz assumed [U]); CDLS FDD, DSSS uplink, wide downlink [D] | OFDM downlink **D** (blind, 4.4–6 GHz, band context "4.4–4.9 GHz government"); DSSS **gap I1**; 4.9–5.15 GHz (incl. 5030–5091 UAS CNPC) gets no military / UAS band context (**gap I2**) |
| IAI ELK-1882 backup links (Heron), DRDO UHF command links | IAF, Army | UHF / L / S narrowband, FHSS + DSSS [D] | **gap I1 / I3** |
| DRDO DEAL L-band compact link (small UAVs, LMs, swarms); iWave FPS 8408; Silvus L | development | L-band 2×2 (MIMO OFDM likely [U]); iWave 1428–1448 MHz, 8 MHz | 1.35–1.444 GHz **D** (blind OFDM, "1.4 GHz UAV band" context); 1.444–1.525 GHz **gap I2** |
| Bharati Exicom SDR / MANET | claimed widely | UHF / L / S / C, adaptive FHSS, COFDM (Condor Lite) [W] | COFDM in the 2–6 GHz ranges **D**; UHF **gap I2** |
| Silvus / MPU5 / Mobilicom (V-BAT, Israeli ISR drone) | Army (V-BAT) | MIMO COFDM 1.25–20 MHz; L / S 2200–2500 / C 4400–5000 / 5725–5875; Mobilicom 1.275–2.65 GHz [D] | **D** blind CP-OFDM in 1.35–1.444, 1.6–2.53, 4.4–6 GHz; 300–450 / 663–698 / 902–928 / 1444–1525 / 2530–2650 MHz **gap I2**; make not identifiable (numerology unpublished) |
| Army EW-resistant drones (GEM/2026/B/8237446) | Army | sub-GHz FHSS ≥ 100 hops/s [W] | inside 433 / 865–867 MHz: `rc_link` FSK / LoRa **D**; elsewhere in sub-GHz **gap I3** |
| Loitering munitions (Nagastra, ALS-50, SkyStriker / NIBE, JM-1, Warmate, Harop) | Army, IAF | ? (vendor menus: C / S / L / UHF) | depends on waveform: OFDM **D** in-range; DSSS / FHSS **gap I1 / I3** |
| MQ-9B transponder / TCAS | Navy | 1030 / 1090 MHz Mode S / ADS-B [D] | **Dec** (`mode_s_adsb`, `ssr_interrogation`): ICAO address, position if ADS-B out |
| MQ-9B Inmarsat backup | Navy | L-band 1626.5–1660.5 MHz uplink [D] | band context only (`core/bands_india.py` "mss_ul"); signal work blocked (signal_gaps S2) |
| Elsight Halo-equipped drones | makers | LTE / NR UE uplink [U] | not identifiable |
| Fibre / tethered drones | Army, CAPF | none | **undetectable by RF** (state this in the README limitations) |

---------------------------------------------------------------------------------------------------------------------
## 3. Gaps → PLAN batch I (India defence links)
All items are vendor-independent, built from first principles, validated on synthetic signals (and real captures
when available), tagged `research`. They detect and measure, and give band context. **None of them claims a make or
model**: a make needs a bench capture of the real link (§4).

| # | Item | What it adds | Notes |
|---|---|---|---|
| I1 | **blind DSSS link detector** | Wideband, flat, noise-like signals with a chip-rate cyclostationary line: the |x|² / x² spectral line at the chip rate (and its absence on OFDM), chip rate, bandwidth, duplex pair (FDD uplink / downlink in one block); label "DSSS data link-like" (unknown modulation, encrypted) | HAL UDLU / CDLS uplink, IAI backup links, DRDO command links. Gate: only flat-topped wide emissions not claimed by Wi-Fi / GNSS / cellular. Synthetic: BPSK / QPSK DSSS at 1–20 Mchip/s, SNR sweep |
| I2 | **band context for Indian military / UAS bands** | Extend `DIGITAL_LINK_RANGES` / `_UAV_LINK_BANDS` (and the C++ copy): UHF 300–380 / 400–512 MHz (HAL UDLU 450–500, Silvus UHF), 806–826 MHz (iWave), L 1444–1525 MHz (Silvus L, iWave 1428–1448), S 2530–2700 MHz (Mobilicom), C 4900–5150 MHz incl. **5030–5091 MHz UAS CNPC** (in the FPV range today, so never given UAS context) | Evidence only ("band used by military / UAS links"), never an identity. Check the latency cost of the wider blind search (gate on the energy detector first) |
| I3 | **unknown frequency-hopping links** | Today a hop train with a hop lattice is dropped unless `hop_model` matches a catalogued model. Report it as "unknown frequency-hopping link" with hop width, dwell, period, hop rate and hop set span (confidence by train length), and run hoptrain in sub-GHz (non-ISM) and L / S as well | ideaForge FHSS, the Army ≥ 100 hops/s sub-GHz links, the FHSS modes of Exicom / FleetRF / IAI. Check the false-alarm rate on bursty Wi-Fi / BLE / LTE TDD on testdata before reporting |
| I4 | **FDD pair association** | Two simultaneous links in one block (wide downlink + narrow uplink, fixed offset) → one "FDD data link pair" emission | HAL CDLS, C-band LOS links. Needs a dual-LO or 56 MHz block that spans both: often impossible on one Pluto block (C-band duplex gap ?), so this stays evidence across snapshots (`emitters` association) |
| I5 | **India FPV defaults** | ELRS 915 MHz in India: keep detecting it (902–928 is not delicensed, so a 915 MHz ELRS link is a notable finding) → add the band note to the ELRS output | Already detected; documentation + finding text only |
| I6 | **README limitations** | Fibre-optic / tethered drones are RF-silent; satcom above 6 GHz; encrypted military links are detected and measured, never decoded | docs |

Order: I6, I5 (docs) → I2 (small) → I3 (largest value: the most common Indian military small-drone link is FHSS)
→ I1 → I4.

---------------------------------------------------------------------------------------------------------------------
## 4. Bench captures that would turn "-like" into make / model
Per CLAUDE.md, a make-level label needs a real capture. The user's organisation may have access to some of these.
Each goes to `testdata/live/<NAME>` with a `testdata/README.md` row.

| Priority | Target | LOs (MHz) | What to measure |
|---|---|---|---|
| 1 | **ideaForge SWITCH / NETRA V4 / Q6** (link up, video on) | 2420, 2460 (+ 5180–5800 if NETRA "5 GHz") | modulation, hop width / dwell / period / hop set, video OFDM numerology, TDD frame; unit ppm across power cycles → `hop_model` / catalog row "ideaForge-like" |
| 2 | Army FPV kit (RadioMaster + ELRS + analog VTX) | 915, 2440, 5800 | confirms the existing ELRS / analog path on the Indian kit; 915 MHz ELRS regulatory note |
| 3 | Asteria AT-15 / A200, Zuppa Ajeet, IG Drones JAGA video | 2440, 5800 | MIMO OFDM numerology → catalog |
| 4 | HAL UDLU 1000A (if available on a test bench) | 450–500 (3 LOs) | DSSS chip rate, TDD / FDD, validates I1 |
| 5 | Any C-band LOS link (CDLS, Heron GDT, MQ-9B) | 4400–5150 sweep | downlink numerology / DSSS, uplink, duplex offset; never record these without authorisation |
| 6 | Silvus / MPU5 / Mobilicom radio | its band | MN-MIMO numerology (unpublished) → first non-ISM mesh-radio catalog row |

---------------------------------------------------------------------------------------------------------------------
## 5. Open questions (research could still answer)
1. Exact C-band sub-bands used in India (4.4–5.0 vs 5.03–5.09 GHz) for Heron / TAPAS / CDLS: no public source. NFAP
   2022 treatment of 5030–5091 MHz for UAS was not found (c §C.1).
2. ideaForge link: no WPC ETA number or FCC filing found; the DGCA type-certificate PDFs that name the C2 equipment
   are not indexed (b note 2). Opening the certificates by hand (digitalsky.dgca.gov.in) is the cheapest next step.
3. The Army's replacement for Chinese radios after the Aug 2023 ban: no public name (c §C.3).
4. NewSpace swarms, CATS Warrior / Hunter / ALFA-S, RUAV-200, Lakshya telemetry, Drishti-10 band: nothing public
   (a note 9).
5. MHA / CRPF PDFs returned 403: their wording comes from search snippets (c refs 43–46). Read them by hand before
   quoting.
