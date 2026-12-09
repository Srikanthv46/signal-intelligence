# Indian defence drone datalinks and Indian drone spectrum (public sources)

Compiled 2026-12-07 for the passive RF library (300 MHz–6 GHz, India). Adds to
`research/drone_transmitters/04_telemetry_remoteid.md` (rows: Microhard, Doodle Labs, Silvus, Herelink) and
`20_non_dji_links.md` §2.8 / PHY table. It does not repeat those rows.

Tags: [D] datasheet / official / filing (incl. MoD DDP product pages, government tender text seen via search snippet),
[P] credible press, [W] weak (promotional, aggregator, single coaching-site), [U] inference. Numbers in [n] = references.
"unknown" means no public source was found.

Bottom line for detection: almost no Indian datalink publishes its PHY (numerology, frame). What is public is the band,
the data rate, the duplexing (TDD/FDD), and DSSS or FHSS claims. Tactical small drones in Indian service use COTS hobby
and commercial links (ELRS, 2.4 / 5.8 GHz video, Chinese-origin parts). The larger ones use L / S / C-band links (HAL, BEL,
DRDO DEAL) and imported links (Heron: IAI LOS + SATCOM).

---------------------------------------------------------------------------------------------------------------------

## A. Indian datalink makers and products

### A.1 Table

| Maker / product | Band | Rate / BW | Waveform / duplex | Anti-jam / crypto | Platforms | Tag / ref |
|---|---|---|---|---|---|---|
| **HAL (designed by SLRDC) UDLU 1000A KUV1 UHF Datalink** | **UHF 450–500 MHz**, user selectable; "can be extended to L and C band" | up to 5 Mb/s; UL 200 kb/s (C&C + audio), DL 2 Mb/s (TM + audio); 10 km with video, 100 km TM | **TDD or FDD** full duplex, FEC; H.264/H.265 video; Tx 5 W / 20 W | **DSSS (TRANSEC)**, AES-256 (COMSEC) | UAVs, helicopters, fixed wing | [D][1] |
| **HAL (SLRDC) C-Band Data Link System (CDLS)** | **C-band** (exact range not given) | DL ≤ 16 Mb/s, UL ≤ 1 Mb/s, 250 km LOS | **FDD**, full duplex, P2P air-air / air-ground; 10 UL / 5 DL channel programs; PAL / HD-SDI video, H.264; 5 W / 20 W | **DSSS on the uplink**, "Conventional and ECCM modes", AES-256 | UAVs, rotary / fixed wing | [D][2] |
| **DRDO DEAL Compact Data Link System (CDLS, small UAV)** | **L-band** RF head (range unknown) | unknown | **2 Tx + 2 Rx ports → MIMO or spatial diversity**; 28 V, ~28 W; < 2.3 kg | "secure" (details unknown) | small UAVs, loitering munitions, swarms | [P][3] (Oct 2026, DRDO released no specs) |
| DRDO DEAL "jam resistant data links for UAVs and AEW&C" | unknown | unknown | unknown | jam resistant | UAVs | [D][4] |
| DRDO Tapas-BH-201 (Rustom-II) LOS link (DEAL) | **C-band LOS** (250 km), **Ku SATCOM** BLOS (one source) | unknown | unknown | unknown | Tapas (programme closed as mission-mode project, Jan 2024) | [W][5][6] |
| BEL "Ground Control Station and Datalink for UAV", "Data Link Airborne" | unknown (page unreachable: TLS error) | unknown | unknown | unknown | BEL UAVs, Tapas (BEL supplied avionics + data-link systems for first 5 Tapas) | [D][7][8] |
| **BEL SDR-AR** airborne SDR (DRDO programme) | HF 3–30 MHz, V/UHF **30–512 MHz**, **L 960–1240 MHz** (50 W tactical data channel) | unknown | narrow + wideband waveforms, SCA 2.2.2 | TRANSEC-ECCM, COMSEC | manned aircraft (Dornier trial); not a UAV link | [D][9] |
| **BEL SDR-Tac** (DRDO) | V/UHF 30–512 MHz, **L 960–1240 MHz**; MANET waveforms in UHF and L | unknown | 4-channel, MANET | unknown | ships; SDR-MP / SDR-HH specs not public | [D][10][11] |
| IAF Secure Data Link-II (SDL-II) | unknown | unknown | **FHSS** "thousands of hops/s" | encrypted hop pattern | AWACS / fighters (not drones) | [W][12] |
| **Bharati Exicom** SDR / MANET radio | **UHF, L, S, C** options | mesh ≤ 80 Mb/s; UxV link 1–150 km | MANET, multi-waveform, dual-band | wideband adaptive **FHSS**, split Tx/Rx frequencies, LPI/LPD, AES-256 (SAG crypto planned) | claims "most unmanned platforms flying in India" | [W][13] (CEO op-ed) |
| **FleetRF** (Delhi) drone comm system — Army tender win Nov 2025 | unknown | unknown | unknown | "dynamic frequency hopping", encryption, adaptive power control | quadcopters to logistics UAVs | [P][14] |
| **ideaForge** SWITCH UAV V1/V2 (in-house link) | **2.4 GHz** with auto-tracking directional antenna (one third-party source); band not on MoD page | — | — | **"Frequency hopping & auto channel selection"**, jam resistance [D]; AES-128 [W] | SWITCH (Army) | [D][15], [W][16] |
| ideaForge NETRA 5 (Aero India 2025) | unknown | 80 km range | — | **frequency hopping** anti-jam | Army | [P][17] |
| ideaForge IF5064 | unknown (no public source) | | | | | — |
| **Zuppa** Ajeet series (NavGati autopilot, C-DAC processor) | unknown | | | "cyber-secure", STQC certified; 500+ delivered Apr 2026; no link specs public | Army | [P][18][19] |
| Data Patterns, Astra Microwave, Centum, Kalyani/BFL, TASL, Tata Elxsi, Sanlayan, Tonbo, Vehant, Coral Digital, Ample | **unknown** — no UAV datalink product with RF specs found. Astra makes S-band FM telemetry Tx/Rx, S-band transponders, airborne data + video telemetry Tx, L-band telemetry Rx (general, no drone named) [P][20]; Astra-Rafael Comsys builds BNET-AR SDR for IAF [P][20]. Tata Elxsi–Garuda MoU (Aero India 2025) mentions "secured communication" only [P][21]. | | | | | |
| iDEX datalink winners, IIT spin-offs | none found with a drone datalink product | | | | | — |

### A.2 Notes
- The two HAL links are the only Indian UAV datalinks with public RF specs. Both use **DSSS**, not hopping, and the CDLS is
  FDD (separate UL / DL frequencies in C-band). For detection: a C-band continuous downlink (≤ 16 Mb/s) plus a narrower
  DSSS uplink; UDLU: a 450–500 MHz TDD or FDD carrier, ≤ 5 Mb/s [U].
- DEAL's new small-UAV link is **L-band, 2×2** (MIMO or diversity) [P][3]. Waveform unknown; 2×2 suggests OFDM [U].
- Hopping claims (ideaForge, FleetRF, Exicom) give no band, rate or hop set.
- **unknown:** numerology, frame, hop rate of every Indian link above.

---------------------------------------------------------------------------------------------------------------------

## B. Foreign COTS datalinks marketed to / used by Indian drones

### B.1 Indian links found
| Radio | India link | Tag / ref |
|---|---|---|
| Silvus StreamCaster | **none found** (no Indian partner or Indian drone named) | — |
| Doodle Labs Mesh Rider / Helix | **none found** (an Indian marketplace lists Mesh Rider radios; no distributor named) | [W][22] |
| Persistent MPU5 / Wave Relay | **none found** in India. Martin UAV's V-BAT used MPU5 / Embedded Module (L / S / C / BAS modules) before Shield AI [P][23]. **Indian Army selected Shield AI V-BAT** (with Hivemind, local production) [P][24] → V-BAT's current radio in Indian service unknown | [P][23][24] |
| **Mobilicom SkyHopper PRO / PRO Lite + Maxi Controller PRO** | design win: an Israeli drone maker integrates them into a **new ISR drone for a project in India**, with the customer's Indian partner (names not disclosed) | [P][25] |
| **Elsight Halo** (cellular 4G/5G + RF + SATCOM bonding) | works with "several drone manufacturers and operators in India"; supports ePlane's Amber Wings; selected for India–Israel DRISTI programme | [P][26] |
| Microhard pDDL / pMDDL | none found for India | — |
| Herelink | none found in Indian defence; see file 04 | — |
| IAI Heron Mk I / Mk II (Army, IAF) | Mk II: digital **LOS datalink + wideband SATCOM** (250 km LOS / > 1,000 km BLOS); earlier Army Herons had LOS only. Bands not public in these sources (C-band LOS is the common IAI choice [U]) | [D][27], [P][28] |

### B.2 PHY facts useful for detection (new beyond files 02/04/20)

**Silvus StreamCaster 4200 Enhanced Plus (SC4240 / SC42A0, AN/PRC-169)** [D][29]:
- Waveform MN-MIMO (COFDM), 2×2: spatial multiplexing, STC, Tx/Rx eigen-beamforming; ≤ 100 Mb/s; 7 ms latency at 20 MHz.
- Channel BW **20 / 10 / 5 MHz (2.5 / 1.25 optional)**; −99 dBm at 5 MHz. Tx 1 mW–4 W (10 W SC42A0).
- Encryption DES56 standard, AES256 optional (FIPS 140-3 L2).
- Spectrum Dominance 2.0: MAN-SA spectrum analyser, MAN-IA interference avoidance (moves channel), MAN-IC, MAN-PC,
  MAN-PW protected waveform (ITAR), "dual frequency link", LPI/LPD.
- **Band codes (MHz):** UHF 300–380, 400–450, 663–698; 902–928; L 1350–1390, 1350–1440, 1452–1492, 1492–1525,
  1790–1805, 1790–1850; Broadcast 2025–2110; **S 2200–2300, 2200–2500**; 2400–2500; **C 4400–4940, 4400–5000**;
  public safety 4940–5300; 5150–5250; **5725–5875**. Dual-band options.
- Numerology (FFT, SCS, CP) and frame: **unpublished** (as in file 02).

**Persistent Systems MPU5 / Embedded Module (Wave Relay)** [P/D-table][30][31]:
- MANET MIMO OFDM; BW **5 / 10 / 20 MHz**; ≤ 150 Mb/s at 20 MHz; 6 W (10 W at S).
- Modules: L 1350–1390, BAS 2025–2145, S 2200–2507, lower C 4400–5000 (RF-4100: 4435–4980), upper C 5100–6000;
  RF-2150 2412–2462 (Boston Dynamics Spot kit).
- Numerology unpublished.

**Mobilicom SkyHopper** [W/P][32][33]: PRO Micro 2.3–2.7 GHz, **OFDM, TDD** (aggregator). SkyHopper MultiBand SDR
(Mar 2026): **1.275–2.65 GHz** continuous, anti-jam. BW / numerology unknown.

**Elsight Halo** [P][26]: bonds 4G/5G LTE, MANET/RF, private cellular and SATCOM. In India it appears as ordinary
LTE/NR UE uplink on Indian operator bands (no own PHY) [U].

**Doodle Labs / Microhard:** nothing new; see file 20 §2.8 (Doodle Labs: 802.11-based COFDM 3/5/10/20/40 MHz;
Microhard: 802.11n at an 11 MHz clock, measured).

---------------------------------------------------------------------------------------------------------------------

## C. Indian spectrum for drones

### C.1 Civil / delicensed (drone links in India must hold WPC ETA for delicensed bands, or a WPC licence otherwise)
| Band | Instrument | Notes | Tag / ref |
|---|---|---|---|
| **2400–2483.5 MHz** | GSR 45(E) (2005) | delicensed | [D][34] |
| **5150–5350 MHz** | GSR 46(E) (2005); GSR 1048(E) (2018) | low-power WAS / RLAN | [D][34][35] |
| 5470–5725 MHz | GSR 1048(E) | low-power WAS / RLAN | [D][35] |
| **5725–5875 MHz** | GSR 1048(E) (and earlier 5.825–5.875) | delicensed | [D][34][35] |
| **865–867 / 865–868 MHz** | GSR 564(E); SRD Exemption Rules 2021 (10 Dec 2021) | SRD: 25 mW e.r.p. 1 % duty, or FHSS ≤ 50 kHz × ≥ 58 channels; 2 W e.r.p. tracking / data-acquisition class; 2018 ETA clarification: 1 W Tx / 4 W ERP / 200 kHz in 865–867 | [D][34][36][37] |
| **5925–6425 MHz** | delicensed Jan 2026 (draft 16 May 2025) | low-power indoor + very-low-power outdoor | [P][38] |
| 433 MHz | not confirmed in sources found | | unknown |
| **902–928 MHz** | **not delicensed in India** (only 865–867/868) [U from delicensed list]; yet an Army GeM bid (GEM/2026/B/7122942) lists "915 MHz RC Transmitter Module JR TX ELRS" + 915 MHz receiver | [U], [W][39] |
| 5030–5091 MHz (UAS CNPC, ITU 5.443C/D) | NFAP-2022 treatment for UAS **not found**; NFAP-2022 revision WG-2 (1–6 GHz) papers exist | unknown | [D][40] |

Regulatory: Drone Rules 2021 (25 Aug 2021); Certification Scheme for UAS (26 Jan 2022): manufacturer obtains **WPC ETA**
(delicensed bands) or a WPC licence (licensed bands) [D][41][42]. No DoT drone-specific frequency notification found
(a 2021 NFAP WG circular notes one contribution "to make provision for drone device"; outcome unknown) [D][34].

### C.2 Government / defence requirements seen in tenders and specs
| Document | Datalink requirement | Tag / ref |
|---|---|---|
| **MHA Micro UAV spec (Apr 2025)** | **S/C band (2–6 GHz) data link**, ≥ 128-bit AES; navigation includes **NavIC** | [D-snippet][43] |
| MHA / CRPF small UAV for ISR (90 min) | operate on S and C bands, **preferably licence-free 2.4 GHz or 5.8 GHz**; multi-GNSS incl. NavIC | [D-snippet][44] |
| MHA Mini UAV (Feb 2021) | licence-free 2.4 or 5.8 GHz preferred; ≥ 128-bit encryption | [D-snippet][45] |
| CRPF/MHA small UCAV draft QR (Mar 2026) | **S-band or C-band** UL/DL; frequency hopping checked practically | [D-snippet][46] |
| Army drone-based FOPEN radar RFI (DDP) | "Data Link as per **S/C Band (2–6 GHz)** with 256-bit AES?" | [D-snippet][47] |
| **Army 101 EW-resistant drones, GEM/2026/B/8237446** (832 Fd Wksp Coy, Bikaner, 28 Nov 2026) | **sub-GHz FHSS link, ≥ 100 hops/s**, EW environment; multi-GNSS | [P][48][49] |
| Army Northern Command GEM/2026/B/8159574 (Oct 2026) | 274 data link systems; bands not in summary | [P][50] |
| Army C-UAS philosophy (May 2025) | RF detection **100–8,000 MHz**; jam/spoof ≤ 3 km | [P][51] |
| Defence bands commonly reported for Army UAV links (1.3, 1.4–1.6, 2.2–2.5, 4.4–5.0 GHz) | **not confirmed** by any Indian public source found; these match the Silvus / MPU5 band codes above (US federal bands) | [U] |

### C.3 Chinese-component restriction and what replaced it
- **Aug 2023 (Reuters):** military tenders bar Chinese parts in domestic military drones — cameras, **communications,
  radio transmission**, operating software; sub-components from "countries sharing land borders with India" not
  accepted [P][52][53].
- **2025:** intelligence agencies flagged Chinese electronics in Army-procured drones; an order for 200 Dhaksha logistics
  drones put on hold; framework for risk analysis of comms / sensors / GPS / software components [P][54][55].
- Feb 2022 DGFT drone import ban (security forces only by authorisation); Army, CRPF, BSF, ITBP still use DJI (The Ken,
  Jul 2026) [P][56].
- **Nov 2026 (DFI):** 689 GeM tenders (Mar 2021–Nov 2026) specify Chinese drones/parts, 580 by Army; 328 in 2026.
  Parts: motors, FCs, ESC stacks, **receivers, cameras, video transmission**; brands EMAX, RunCam, SpeedyBee,
  **RadioMaster**, T-Motor, GEPRC, HGLRC. AASHVAST lab inaugurated 14 Aug 2026 [P][57][58].
- **Replacement:** no public source names a specific replacement radio. Candidates in sources: HAL UDLU / CDLS, DEAL
  L-band CDLS, Bharati Exicom SDR, FleetRF, in-house links (ideaForge, Zuppa) [U].
- **Detection consequence [U]:** Army FPV / small-drone fleets in 2024–2026 likely radiate ELRS (2.4 GHz and 900 MHz,
  incl. 915 MHz per GeM), RadioMaster / ELRS RC and analog / digital 5.8 GHz video — already covered by the library's
  hobby-link receivers.

---------------------------------------------------------------------------------------------------------------------

## References
1. DDP/MoD, HAL UHF Datalink UDLU 1000A KUV1: https://www.ddpmod.gov.in/hi/node/12452
2. DDP/MoD, HAL C-Band Data Link System (CDLS): https://www.ddpmod.gov.in/hi/node/12454
3. Indian Defence News, DRDO compact data link (2 Oct 2026): https://www.indiandefensenews.in/2026/10/drdo-advances-indigenous-compact-data.html ; also https://idrw.org/drdo-compact-tactical-data-link-small-uavs/
4. DRDO DEAL citizen's charter: https://drdo.gov.in/labs-establishment/citizen-charter/defence-electronics-application-laboratory-deal
5. Vajiram & Ravi, Tapas UAV: https://vajiramandravi.com/current-affairs/tapas-uav/
6. Wikipedia, TAPAS-BH-201: https://en.wikipedia.org/wiki/TAPAS-BH-201
7. BEL, Data Link Airborne: https://bel-india.in/product/data-link-airborne/
8. BEL, unmanned systems: https://bel-india.in/unmanned-systems/
9. DDP/MoD, BEL SDR-AR: https://www.ddpmod.gov.in/hi/node/6851
10. BEL, SDR-Tac: https://bel-india.in/product/sdr-tac/
11. PIB, SDR-Tac contract (Feb 2021): https://pib.gov.in/PressReleasePage.aspx?PRID=1696177
12. IDRW, SDL-II (2 Jun 2026): https://idrw.org/?p=407805
13. The Pioneer, Bharati Exicom op-ed (25 Aug 2026): https://dailypioneer.com/news/the-invisible-backbone-data-links-in-the-age-of-unmanned-warfare
14. Indian Defence News, FleetRF (10 Nov 2025): https://www.indiandefensenews.in/2025/11/fleetrf-secures-indian-army-tender-for.html
15. DDP/MoD, ideaForge SWITCH: https://www.ddpmod.gov.in/hi/node/7158
16. MAV Drones, ideaForge Switch: https://mavdrones.com/?p=13775
17. The Week, NETRA 5 (Feb 2025): https://www.theweek.in/news/defence/2025/02/07/game-changer-netra-5-drone-is-here-this-ai-powered-military-uav-can-defy-jamming-operate-in-extreme-conditions.amp.html
18. Janes, Ajeet series: https://www.janes.com/defence-intelligence-insights/defence-news/defence/indian-army-receives-ajeet-series-uavs-for-surveillance-roles
19. Devdiscourse, Zuppa 500 Ajeet: https://www.devdiscourse.com/article/headlines/3871952-zuppa-empowers-indian-army-with-cyber-secure-ajeet-drones
20. FORCE, SDR-based data-links (Astra): https://forceindia.net/?p=12751 ; Monch, BNet SDR: https://monch.com/?p=335772
21. Tata Elxsi–Garuda MoU: https://www.tataelxsi.com/news-and-events/tata-elxsi-and-garuda-aerospace-sign-mou-at-aero-india-2025-to-establish-centre-of-excellence-for-indigenised-uav-unmanned-aerial-vehicle-design-and-development
22. IndustryBuying listing: https://www.industrybuying.com/electronic-modules-doodle-labs-IND.ELE.236372713
23. Mobility Engineering, Martin UAV V-BAT + Persistent: https://www.mobilityengineeringtech.com/component/content/article/43643-sae-ma-02954?r=45139
24. Army Technology, Indian Army Shield AI V-BAT: https://www.army-technology.com/news/indian-army-shieldai-drones/
25. Mobilicom press release (Nasdaq): https://www.nasdaq.com/press-release/mobilicom-secures-design-win-and-initial-order-integrate-cybersecure-systems-new-isr
26. The Week, Elsight India (27 Jun 2025): https://www.theweek.in/news/sci-tech/2025/06/27/india-holds-tremendous-potential-for-drone-applications-and-services-says-israeli-drone-firm.html
27. IAI Heron brochure (LOS < 250 km, BLOS > 1,000 km, SATCOM); Wikiwand IAI Heron: https://wikiwand.com/en/articles/IAI_Heron
28. Tribune, Heron Mk II on LAC: https://www.tribuneindia.com/news/nation/new-heron-drones-deployed-along-lac-344836
29. Silvus SC4200EP datasheet (11.10.22): https://silvustechnologies.com/wp-content/uploads/2022/11/StreamCaster-4200-SC4200EP-Enhanced-Plus-Datasheet_11.10.22.pdf
30. Unmanned Systems Technology, Persistent RF modules: https://www.unmannedsystemstechnology.com/company/persistent-systems/rf-modules/
31. Microwaves & RF, Persistent modules: https://www.mwrf.com/markets/defense/article/21849492/radio-modules-offer-embedded-mobility
32. everythingRF, SkyHopper PRO Micro: https://www.everythingrf.com/products/data-links/mobilicom/946-2728-skyhopper-pro-micro
33. Defense Advancement, SkyHopper MultiBand: https://www.defenseadvancement.com/news/new-skyhopper-multiband-sdr-datalink-expands-frequency-coverage/
34. DoT regulations / delicensing list: https://dot.gov.in/sites/default/files/Regulation.pdf
35. DoT WPC GSR 1048(E) table (via NFAP WG-2 minutes): https://dot.gov.in/sites/default/files/WG2_%20Minutes%20of%20the%20third%20Meeting%20of%20NFAP%20WG-2_0.pdf
36. SRD 865–868 MHz Exemption Rules 2021: https://dotws.cdot.in/sites/default/files/The%20use%20of%20low%20power%20equipment%20in%20the%20frequency%20band%20865-867%20MHz%20for%20short%20range%20devices%20%28Exemption%20from%20License%29%20Rules%2C%202021.pdf
37. DoT ETA clarification 865–867 MHz: https://dot.gov.in/sites/default/files/Clarification%20ETA%20865-867%20MHz.pdf
38. Business Standard, lower 6 GHz delicensed (Jan 2026): https://www.business-standard.com/industry/news/policy-technology-dot-de-licenses-lower-6-ghz-band-enables-faster-wi-fi-126012101445_1.html
39. Tender aggregator results, GEM/2026/B/7122942 (915 MHz ELRS): https://tenderdekho.com/ (search result, not opened)
40. NFAP-2022 WG-2 minutes: https://dot.gov.in/sites/default/files/WG2_%20Minutes%20of%20the%20second%20Meeting%20of%20NFAP%20WG-2.pdf
41. ARAI UAS certification process: https://www.araiindia.com/wp-content/uploads/2026/06/UAS-Certification-Process-Details_v3.pdf
42. PIB Drone Rules backgrounder: https://static.pib.gov.in/WriteReadData/specificdocs/documents/2022/jan/doc202212810701.pdf
43. MHA Micro UAV (22 Apr 2025): https://www.mha.gov.in/sites/default/files/2025-04/MicroUAVE_22042025.pdf (403 to fetch; snippet only)
44. CRPF small UAV ISR draft QR: https://crpf.gov.in/Upload/Tender/Draft%20QRs%20and%20TDs%20of%20small%20UAV%20for%20ISR%20Purpose%20(90%20minutes)-389.pdf (snippet)
45. MHA Mini UAV (10 Feb 2021): https://www.mha.gov.in/sites/default/files/MiniUAV_10022021.pdf (snippet)
46. MHA/CRPF small UCAV QR (27 Mar 2026): https://www.mha.gov.in/sites/default/files/2026-03/QRsTDsSmallUCAVENG_27032026.pdf (snippet)
47. DDP FOPEN radar drone RFI: https://www.ddpmod.gov.in/sites/default/files/222ae1ca0b97e173bf63fb9a8ddfed92d1259406400b4467d470d3de3cfa6f21/51a2cb8d9cc7a16f6e09cd20a2745f4fb17a5b013908410cd087188cbb213328.pdf (snippet)
48. IDRW, 101 EW-resistant drones: https://idrw.org/?p=431579
49. Indian Defence News, 101 drones (Dec 2026): https://www.indiandefensenews.in/2026/12/army-seeks-101-indigenous-ew-resistant.html
50. IDRW, Northern Command C-UAS + 274 datalinks: https://idrw.org/?p=427679
51. Tribune, Army C-UAS philosophy (28 May 2025): https://www.tribuneindia.com/news/defence/army-outlines-its-operational-philosophy-for-deploying-counter-drone-systems
52. The Defense Post (Reuters), Aug 2023: https://www.thedefensepost.com/2023/08/09/india-bans-chinese-parts-drones
53. SCMP: https://www.scmp.com/news/asia/south-asia/article/3230341/india-bans-military-drone-makers-using-china-made-parts
54. ThePrint, intel agencies flag Chinese components: https://theprint.in/defence/intel-agencies-flag-chinese-components-in-drones-procured-army-to-formulate-new-policy/2252367
55. Tribune, framework: https://www.tribuneindia.com/news/top-headlines/framework-in-place-to-weed-out-chinese-parts-from-drones
56. The Ken (29 Jul 2026): https://the-ken.com/story/the-ken-investigation-army-crpf-and-bsf-cant-do-without-banned-chinese-drones/
57. ThePrint, DFI 689 tenders (21 Nov 2026): https://theprint.in/defence/industry-body-raises-alarm-689-tenders-for-chinese-drones-parts-floated-since-2021-84-by-army/3105003/
58. Outlook India, DFI: https://www.outlookindia.com/national/chinese-drone-components-indian-army-tenders-dfi-689-procurement-notices
