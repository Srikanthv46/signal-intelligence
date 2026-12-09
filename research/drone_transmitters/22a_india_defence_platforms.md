# Indian defence UAVs and loitering munitions: radio links (public sources)

Slice: large fixed-wing / rotary platforms and loitering munitions from Indian government labs and large companies, plus foreign types in Indian service.
Compiled 2026-12-07. Tags: [D] datasheet/official/filing, [P] credible press, [W] weak (idrw, blogs, wikis, aggregators), [U] my inference. "unknown" = no public source found. Reference numbers in brackets point to the list at the end.

Sensor context: receiver 300 MHz–6 GHz. In band: UHF, L, S, lower C (to 6 GHz), Inmarsat L-band, 1030/1090 MHz IFF/ADS-B. Out of band: X (7.9–8.4 / 7.25–7.75 GHz), Ku (~12–18 GHz), Ka satcom. GNSS receivers do not transmit.

## 1. Per-platform table

| Maker | Platform | Class | Role | Status (India) | Link bands | Waveform | Modem / radio | Range | Encryption | Satcom | Sources |
|---|---|---|---|---|---|---|---|---|---|---|---|
| DRDO ADE | TAPAS-BH-201 (Rustom-II) | MALE, ~2.8 t | ISR | Mission-mode project closed Jan 2024; development continues; IAF 6 / Navy 4 units planned Jun 2024 [W][5] | **C-band LOS** for the first flights [W, 2013 RFQ quoted][3]; satcom link added on AF-6A after the 2019 crash caused by link loss [W][5]. Exact C-band frequencies unknown | Uplink: spread-spectrum modem, "PN sequence spreading, coherent demod", jam-resistant command uplink [W, RFQ quote][3]; payload on a 70 MHz IF [W][3] | DEAL Dehradun data link; AIPPU/GIPPU by DEAL/ADE; spread-spectrum modem built by BEL [W][3]; satcom datalink by DEAL [W][4] | Combat range 250 km [W][5]; DRDO page says LOS control ~100 km [P][1]. C2 moved to INS Subhadra at about 148 km (2023) [W][5] | unknown (jam-resistant uplink) | Yes. Band reported as Ku [W][2]; not confirmed by DRDO | [1][2][3][4][5] |
| DRDO ADE | Rustom-I | Tactical MALE demo | ISR demo | Prototype, 65 flights [D][6] | LOS only; band unknown | unknown | Data link designed by DEAL [W][7] | 200 km demonstrated [D][6] | unknown | No | [6][7] |
| DRDO ADE | Nishant | Tactical, catapult | ISR | Army; small fleet, largely retired [P] | Band unknown. DRDO Tech Focus (2010) says recent DRDO UAVs use programmable links with **UHF command and L/S-band** links [D, doc mirror][8] | "Jam-resistant command link and digital downlink" [D][8] | DEAL [U] | Payload link 100 km [P][9]; Tech Focus says 175 km (160/100) [D][8] | unknown | No | [8][9] |
| DRDO ADE / ADA | Ghatak / SWiFT | Stealth UCAV / scaled demonstrator | Tech demo | SWiFT flew 2022–Dec 2023 [D][10] | unknown | unknown | DEAL said to build the datalink [W][11] | unknown | unknown | unknown | [10][11] |
| DRDO ADE | Archer-NG | MALE, armed | ISR/strike | Taxi / first flights 2024–26 [P] | LOS + satcom (nose satcom antenna) [W][12][13]; bands unknown | unknown | unknown | 250 km LOS, 1,000 km BLOS [W][12] | unknown | Yes, band unknown | [12][13] |
| DRDO ADE | Lakshya / Lakshya-2 | Jet target drone | Training target | In service (tri-service) | unknown | unknown | unknown | unknown | unknown | No | — |
| DRDO ADE | Abhyas (HEAT) | Jet expendable target | Training target | Trials 2019–2024 [D][14] | Band unknown; telemetry plus radar/EOTS tracking [D][14] | unknown | "Data link for **encrypted** communication between GCS and target" [D][14b] | unknown | **Yes** [D][14b] | No | [14][14b] |
| DRDO DEAL | Compact Data Link System (for small UAVs, LMs, swarms) | Datalink product | — | In development (Oct 2026) [W][15] | **L-band** [W][15] | 2T2R, MIMO / spatial diversity [W][15] | DEAL; transceiver + L-band RF head + omni antenna, ~28 W [W][15] | unknown | unknown | — | [15] |
| DRDO DEAL (DLAP project) | C-band LOS datalink for airborne platforms | Datalink | — | Flight trials on HS-125 at CABS (Jan 2025) [W][16] | **C-band** [W][16]; frequencies unknown | unknown | DEAL + industry | unknown | unknown | — | [16] |
| HAL (SLRDC design) | **CDLS** C-Band Data Link System | Datalink product (UAV, helicopter, fixed-wing) | — | Listed by DDP (production) [D][17] | **C-band**, exact range not given [D][17] | FDD, full duplex; **DSSS on the uplink**; conventional + ECCM modes; 10 UL / 5 DL programmed channels [D][17] | HAL SLRDC; ADT < 9.5 kg; 20 W / 5 W [D][17] | Up to 250 km; DL ≤ 16 Mbps, UL ≤ 1 Mbps; H.264 video [D][17] | **AES-256** [D][17] | — | [17] |
| HAL (SLRDC design) | **UDLU 1000A** UHF Data Link Unit | Datalink product | — | Listed by DDP [D][18] | **UHF 450–500 MHz**, extendable to L/C [D][18] | TDD or FDD; **DSSS** for TRANSEC; FEC; ≤ 5 Mbps (UL 200 kbps C2, DL 2 Mbps) [D][18] | HAL SLRDC; +37 / +43 dBm; built-in GPS [D][18] | 100 km TM only, 10 km TM + video [D][18] | **AES-256** [D][18] | — | [18] |
| HAL / NRT | CATS Warrior | Loyal wingman, ~2 t | Combat teaming | Prototype; first flight targeted end-2026 [W][19] | "Secure datalink" to Tejas mothership [P/W][19][20]; band unknown | unknown | unknown | unknown | "secure" | unknown | [19][20] |
| HAL / NRT | CATS Hunter, ALFA-S | Air-launched cruise UAV / swarm | Strike / SEAD swarm | Development | ALFA-S: swarm meshes near target [W][21]; band unknown | Mesh [W][21] | unknown | unknown | unknown | unknown | [21] |
| HAL | RUAV-200 | Rotary UAV | ISR / logistics | Development | unknown | unknown | unknown | unknown | unknown | unknown | — |
| Adani-Elbit | Drishti-10 Starliner (Hermes 900) | MALE 1.18 t | ISR, maritime | Navy + Army, 4+ ordered 2024 [P][22] | LOS + satcom [D][22b][23]; bands unknown for India. Elbit's ELAD-10 LOS family is offered in S/C/X/Ku, 45 Mbps at 300 km [D, snippet][24] (not confirmed as the Hermes 900 fit) | unknown | Elbit (ELAD family likely) [U] | unknown | "secure" [D][22b] | Yes, band unknown | [22][22b][23][24] |
| IAI (+HAL support) | Heron Mk I | MALE | ISR | IAF/Army/Navy since ~2000s; Project Cheetah dropped weapons, kept satcom upgrade [P][25] | LOS + satcom. IAI comms suite for UAVs: LOS wideband C/X/Ku/Ka; flight-data / backup LOS narrowband **UHF, L, S, C**, X, Ku [D][26] | TDD/FDD; COMSEC/TRANSEC with **frequency hopping and spread spectrum** [D][26] | IAI ELTA ELK-1882 family [D][26]; Ku satcom **ELK-1891** [P][27] | LOS < 250 km, BLOS > 1,000 km [D][28] | COMSEC/TRANSEC [D][26] | Yes, Ku [P][27] | [25][26][27][28] |
| IAI | Heron Mk II | MALE 1.43 t | ISR | Army/IAF 4 + ~10 leased/bought 2021–22; more satellite-linked units ordered after Op Sindoor (late 2025) [P][29][30] | As Mk I (ELK-1882 suite) [U from D][26] | as above | ELTA [U] | LOS < 250 km, BLOS > 1,000 km [D][31] | COMSEC/TRANSEC [D][26] | Yes [D][31] | [26][29][30][31] |
| IAI | Searcher Mk II | Tactical | ISR | Army/IAF (Navy retired) [W][32] | **C-band LOS** imagery, Ku satcom option [W][32] | unknown | unknown | 250–300 km [W][32] | unknown | Ku option [W] | [32] |
| IAI | Harop (+ Adani "Agnikaa AR" licence variant) | Loitering munition, ~9 h | SEAD / strike | IAF; used in Op Sindoor May 2025 [P][33]; more planned [W][34] | Brochure gives no band; human-in-the-loop supervision [D][35]. IAI ELTA LM suite (ELK-1882T/1888): **LOS C, S, UHF**; satcom Ku/Ka; 5G cellular C/S [D][36]. Harop fit not confirmed | Point-to-multipoint (swarm); COMSEC/TRANSEC [D][36] | Satcom data link reported [P][37]; Mobilicom supplies cyber-secure datalinks for IAI LMs [P][38] | Comm range 200 km; platform ~1,000 km [W][33] | COMSEC/TRANSEC [D][36] | Reported [P][37] | [33]–[38] |
| IAI | Harpy | Anti-radiation LM | SEAD | IAF (older buy) [P][39] | Original Harpy autonomous (no link); later version with a datalink to assign emitters [P][39] | — | — | — | — | — | [39] |
| Elbit / Alpha Design (ADTL) | SkyStriker; NIBE "Vayuastra" (SkyStriker-based) | Electric LM, 5–10 kg warhead | Strike | 100 units ordered ~2021; reportedly used in Op Sindoor [P][40]; NIBE share of 840-LM order Aug 2026 [P][41] | unknown. Elbit LM datalink line offers **S or C** band [D, snippet][42] | unknown | unknown | 20 km in 10 min; reach 100 km+ (some reports 200 km) [D][43][P] | unknown | No | [40]–[43] |
| GA-ASI | MQ-9B SeaGuardian / SkyGuardian | MALE 5.7 t | Maritime ISR / strike | Navy leased 2 since 2020; 31 bought Oct 2024 [P] | **C-band LOS**; satcom X/Ku/Ka; **Inmarsat backup** (L-band) [D][44][45] | unknown | Hughes HM400 satcom modem [P][46] | unknown | unknown | X/Ku/Ka (out of band); Inmarsat L-band (in band) [D] | [44]–[46] |
| GA-ASI | MQ-9B: other emitters | | | | **TCAS / ADS-B / IFF** fitted on SeaGuardian [D][44][47]; Link-11 / Link-16 tactical [D][44] | | | | | | [44][47] |
| Tata Advanced Systems | ALS-50 / ALS-50 Mk II | VTOL electric LM, 50 kg | Strike | IAF ~100 delivered from 2023 [P][48] | unknown | unknown | unknown | 50 km+ [P]; DDP lists up to 150 km (Mk II) [D][49] | unknown | No | [48][49] |
| Tata AS + NIBE | 840 long-range LMs (84 systems) | LM | Strike | Contracts 13 Aug 2026 [P][41] | unknown; anti-jam / anti-spoof required [P][41] | unknown | unknown | > 100 km [P][41] | unknown | unknown | [41] |
| Solar (EEL / SDAL) + Z-Motion | Nagastra-1 / 1R | Electric fixed-wing LM, 1–1.5 kg warhead | Strike | ~480 delivered 2024; 450 × 1R ordered Jun 2025, delivered Oct 2026 [P][50][51] | unknown | unknown | unknown | 15 km man-in-loop, 30–40 km autonomous [W][52] | **1R: encrypted video and telemetry links** [W][53] | No | [50]–[53] |
| Solar SDAL | Nagastra-2 / 2B / 3 | LM | Strike | Delivered / development [P] | unknown; Nagastra-2 claimed to work under comms jamming, GNSS jamming and spoofing [W][53] | unknown | unknown | unknown | unknown | unknown | [53][54] |
| Johnnette | JM-1 | Small LM, 3.5 kg | Strike | 150+ ordered Jun 2024; used in Op Sindoor (company) [P][55] | unknown | unknown | unknown | 5 km [P][55] | Encrypted GCS software; anti-jam / anti-spoof claimed [P][55] | No | [55] |
| WB Group (WB Electronics India) | Warmate 3.0 | Electric LM | Strike | ~120 delivered 2022 [P][56] | unknown | Digital, bidirectional [D][57] | WB | 30 km [D][57] | **Encrypted** [D][57] | No | [56][57] |
| Shield AI / JSW | V-BAT | VTOL Group 3 | ISR | Selected by Army Jan 2026; built in Hyderabad from late 2026 [P][58] | Variants: MPU5 radio (130 km), **C-band** radio (180 km), satcom option [W][59] | MPU5 = MANET [U] | unknown for India | — | unknown | option | [58][59] |
| Astra Microwave, Data Patterns, Paras, Centum, BEL, L&T, Bharat Forge, Zen | as datalink vendors | — | — | — | No UAV datalink product with published bands found. BEL lists a "GCS and datalink for UAV" category without RF data [D][60]. Astra makes C/Ku receivers and airborne telemetry/video transmitters (components) [P][61] | — | — | — | — | — | [60][61] |

## 2. Notes

1. **Strongest RF facts (official).** HAL's two DDP-listed datalinks are the only Indian-made UAV links with published RF details. **UDLU 1000A**: UHF 450–500 MHz, DSSS, TDD/FDD, AES-256, 5/20 W, ≤ 5 Mbps. **CDLS**: C-band, FDD, DSSS uplink, 10 uplink / 5 downlink channel plan, ≤ 16 Mbps downlink, AES-256, 250 km [17][18]. Both name UAVs as target platforms. Which UAVs carry them is not stated.
2. **C-band LOS is the common thread for large UAVs in India:** TAPAS (C-band LOS in the 2013 RFQ), Searcher (C-band LOS), MQ-9B (C-band LOS, official), HAL CDLS, DEAL DLAP C-band trials, V-BAT C-band option. None of the Indian sources gives exact frequencies. Common UAS C-band allocations are 4.4–5.0 GHz (NATO/military) and 5030–5091 MHz (ITU AM(R)S for UAS CNPC) [62][63]. Assuming Indian links sit in 4.4–5.1 GHz is [U]; it is not stated for any Indian platform. Both ranges are inside the 6 GHz receiver limit.
3. **In-band satcom emitter:** MQ-9B's backup Inmarsat link transmits in L-band (aircraft uplink ~1.6 GHz) [D band name only][44]. Main satcom (X/Ku/Ka) is out of band. Heron/TAPAS satcom is reported as Ku (out of band).
4. **Narrowband backup links.** IAI's ELK-1882 suite (Heron) lists UHF/L/S flight-data backup links with frequency hopping and spread spectrum [26]. DRDO Tech Focus (2010) says DRDO UAVs use UHF command plus L/S links [8]. Expect a narrow UHF/L/S hopping or DSSS control link alongside a wideband C-band video downlink [U].
5. **Loitering munitions: almost nothing published.** Nagastra, ALS-50, SkyStriker, JM-1, Warmate and the Tata/NIBE order give ranges and "encrypted / anti-jam" claims, but no bands. Vendor menus for LM links: IAI ELTA LOS **C/S/UHF** plus 5G cellular C/S [36]; Elbit **S or C** [42]; DEAL's new compact link is **L-band** [15]. Small Indian LMs (Nagastra, JM-1) may well use COTS 2.4/5.8 GHz or sub-GHz modems, but no source says so [U].
6. **Cooperative emitters.** MQ-9B SeaGuardian: TCAS / ADS-B / IFF [44][47], so 1030/1090 MHz Mode S / ADS-B is likely when the transponder is on [U]. No public statement on ADS-B/IFF for TAPAS, Heron (India) or Drishti-10. GNSS: TAPAS uses GAGAN/GPS; satcom antenna pointing uses GPS/GLONASS [5][3]. GNSS is receive-only.
7. **Range sanity.** LOS < 250 km for Heron and Archer; 250 km HAL CDLS; 200 km Harop comm range [W]; 30 km Warmate; 15 km Nagastra-1 man-in-loop; 5 km JM-1.
8. **Conflicts.** TAPAS LOS range: 100 km (DRDO certification page) vs 250 km (press). Harop: 200 km comm vs 1,000 km range. SkyStriker: 20 km/10 min (Elbit) vs 100–200 km (press). ALS-50: 50 km (press) vs 150 km (DDP, Mk II).
9. **Not found:** Lakshya telemetry band, RUAV-200, CATS Hunter, ALFA-S radios, Data Patterns / Paras / Centum UAV datalinks, Hermes 900 / Drishti-10 exact band, Heron (India) exact C-band frequencies, Nagastra modem. No WPC/ETA or FCC filings found for any of these (military links are not WPC-type-approved publicly).

## 3. References

1. DRDO, UAV certification page — https://www.drdo.gov.in/uav-certification ; vajiramandravi TAPAS summary (C-band DEAL link, 250 km) — https://vajiramandravi.com/current-affairs/tapas-uav/ [W]
2. Alpha Defense encyclopedia, TAPAS (Ku satcom claim) — https://alphadefense.in/encyclopedia/tapas-bh-201-rustom-ii/ [W]
3. "DRDO seeks Indian industry" (2013 blog quoting the Rustom-II SATCOM datalink RFQ) — https://indias-defence.blogspot.com/2013/07/drdo-seeks-indian-industry.html [W]
4. idrw, DEAL satcom datalink for Tejas Mk2/AMCA, built on Rustom-II satcom work — https://idrw.org/drdo-partners-with-private-sector-to-develop-satcom-based-datalink-for-tejas-mk2-and-amca/ [W]
5. Wikipedia, TAPAS-BH-201 — https://en.wikipedia.org/wiki/TAPAS-BH-201 [W]
6. DRDO, Rustom-1 — https://drdo.gov.in/rustom-1 [D]
7. Rustom-1 data link by DEAL (secondary) — https://www.gktoday.in/rustom-1 / https://www.wikipedia.org/wiki/DRDO_Rustom [W]
8. DRDO Technology Focus, Dec 2010, Indian UAV programmes (mirrors) — https://www.scribd.com/doc/44208704/Indian-UAV-Programmes-Tech-Focus ; https://www.yumpu.com/en/document/view/55449896/dec10 [D via mirror]
9. Shephard, Aero India 2011, Nishant — https://www.shephardmedia.com/news/uv-online/aero-india-drdo-hands-over-nischant [P]
10. MoD, Autonomous Flying Wing demonstrator, 15 Dec 2023 — https://www.mod.gov.in/sites/default/files/Demonstrator_UAV_151223.pdf [D]
11. Ghatak technical overview blog (DEAL datalink) — https://www.aivon.com/blog/aerospace-electronics/ghatak-ucav-technical-overview [W]
12. thedefensenews.com, Archer-NG — https://www.thedefensenews.com/DRDO-Archer-NG-MALE-UAV-Indias-Potent-Armed-Drone-First-Flight-in-2024/ [W]
13. idrw, Archer-NG airborne image (nose satcom) — https://idrw.org/first-airborne-image-of-drdos-archer-ng-uav-emerges-as-flight-trials-progress/ [W]
14. PIB, Abhyas test 2021 — https://pib.gov.in/PressReleasePage.aspx?PRID=1765772 [D]; 14b. PIB, Abhyas 2022 (encrypted data link) — https://pib.gov.in/PressReleasePage.aspx?PRID=1837881 [D]
15. Indian Defence News, DEAL Compact Data Link (Oct 2026) — https://www.indiandefensenews.in/2026/10/drdo-advances-indigenous-compact-data.html [W]
16. DEAL C-band LOS datalink trials on HS-125 — https://www.indiandefensenews.in/2025/01/successful-trials-by-deal-of-c-bank-los.html ; https://raksha-anirveda.com/deal-conducts-successful-trials-of-c-band-los-datalink/ [W]
17. DDP (MoD), C-Band Data Link System, HAL/SLRDC — https://www.ddpmod.gov.in/hi/node/12454 [D]
18. DDP (MoD), UHF Data Link Unit UDLU 1000A, HAL/SLRDC — https://www.ddpmod.gov.in/hi/node/12452 [D]
19. Wikipedia, HAL CATS Warrior — https://en.wikipedia.org/wiki/HAL_CATS_Warrior ; idrw CATS updates [W]
20. Janes, Aero India 2021 HAL loyal wingmen — https://www.janes.com/defence-news/news-detail/aero-india-2021-hals-loyal-wingmen-break-cover [P]
21. idrw, ALFA-S swarm meshing — https://idrw.org/how-ai-controlled-alfa-s-drones-can-hunt-enemy-radars-without-human-intervention/ [W]
22. Wikipedia, Drishti-10 — https://www.wikipedia.org/wiki/Drishti-10 ; 22b. Adani media release — https://www.adani.com/en/newsroom/media-release/navy-chief-unveils-first-indigenously-manufactured--drishti-10-uav-of-adani-defence-and-aerospace [D]
23. Elbit, Hermes 900 Maritime brochure ("Line of Sight and SATCOM Data Link") — https://www.elbitsystems.com/sites/default/files/2025-02/naval_hermes_900_maritime_2018_lr_0.pdf [D]
24. Elbit, Starlite / ELAD datalink brochure (S/C/X/Ku, 45 Mbps @ 300 km; seen only as a search snippet, page blocked) — https://elbitsystems.com/media/starlite_Elad.pdf [D, unverified fetch]
25. ThePrint, India drops plan to arm Herons, adds satcom — https://theprint.in/defence/india-drops-plan-to-arm-heron-drones-under-project-cheetah-heres-why/1836747 [P]
26. IAI ELTA, ELK-1882 NC2 Communication Suite for UAVs (bands, TDD/FDD, FH + spread spectrum) — https://www.iai.co.il/wp-content/uploads/2025/10/ELTA-ELK-1882T-Communication-Suite-For-UAVs.pdf [D]
27. Aviation Week, Heron program dossier (Ku ELK-1891 satcom) — https://aviationweek.com/defense-space/program-dossier-iai-heron [P, from snippet]
28. IAI, Heron brochure (LOS < 250 km, BLOS > 1,000 km) — https://www.iai.co.il/wp-content/uploads/2026/04/MALAT-HERON_1.26-2.pdf [D]
29. Janes, IAF inducts Heron Mk II — https://www.janes.com/defence-intelligence-insights/defence-news/air/indian-air-force-inducts-heron-mk-ii [P]
30. Tribune, more Heron Mk II after Op Sindoor — https://www.tribuneindia.com/news/world/india-moves-to-procure-more-heron-mk-ii-drones-post-operation-sindoor [P]
31. IAI, Heron Mk II brochure — https://www.iai.co.il/wp-content/uploads/2026/04/MALAT-HERON_MKII_1.26.pdf [D]
32. Wikipedia/Wikiwand IAI Searcher (C-band LOS, Ku satcom); Deagel (range) — https://wikiwand.com/en/articles/IAI_Searcher ; https://deagel.com/aerospace%20forces/searcher/a000384 [W]
33. TWZ, India launched Harops — https://www.twz.com/air/india-launched-dozens-of-israeli-made-harop-attack-drones-pakistan-claims ; Wikipedia IAI Harop (200 km comm range) — https://en.wikipedia.org/wiki/IAI_Harop [P]/[W]
34. idrw, IAF eyes more Harop / Agnikaa AR — https://idrw.org/iaf-eyes-expanded-procurement-of-adanis-agnikaa-ar-loitering-munition-after-harops-combat-success/ [W]
35. IAI, Harop brochure — https://www.iai.co.il/wp-content/uploads/2025/10/MSL-HAROP-Brochure.pdf [D]
36. IAI ELTA, ELK-1882T / ELK-1888 Communications Suite for Loitering Munitions — https://www.iai.co.il/wp-content/uploads/2025/10/ELTA-ELK-1882T-ELK-1888-Cmmunications-Suite-for-Loitering-Munitions-.pdf [D]
37. Flight, "Israel special: IAI's Harop" (satcom data link) — https://www.flightglobal.com/news/articles/israel-special-iais-harop-ups-the-stakes-on-sead-221439/ [P, from snippet]
38. Defense Post, Mobilicom datalinks for IAI loitering munitions — https://thedefensepost.com/2024/01/10/israel-loitering-munitions-cybersecurity-contract/ [P]
39. Flight, IAI develops Harpy with datalink add-on — https://flightglobal.com/iai-develops-harpy-with-datalink-add-on/35309.article ; Flight, Harpy datalink version to China — https://flightglobal.com/iai-sells-harpy-drones-to-china/45569.article [P]
40. Organiser / The Federal, SkyStriker Op Sindoor (Alpha Design–Elbit JV) — https://thefederal.com/category/news/operation-sindoor-skystriker-drones-bengaluru-built-indian-israeli-185823 [P/W]
41. Business Today, Tata/NIBE 840 LMs, Aug 2026 — https://www.businesstoday.in/latest/corporate/story/indian-army-signs-rs1577-crore-drone-contracts-with-tata-nibe-for-840-long-range-attack-drones-549369-2026-08-15 ; Swarajya — https://swarajyamag.com/defence/tata-nibe-to-supply-loitering-munitions-for-indian-army-under-rs-1577-crore-contracts [P]
42. Elbit, Starlite family / short-range datalink for loitering munitions (S or C band; search snippet, page blocked) — https://elbitsystems.com/media/Starlite_family-1.pdf [D, unverified fetch]
43. Elbit, SkyStriker brochure — https://elbitsystems.com/sites/default/files/2025-02/skystriker.pdf [D]
44. GA-ASI, MQ-9B SeaGuardian datasheet (C-band LOS; X/Ku/Ka; Inmarsat backup; Link-11/16) — https://www.ga-asi.com/images/products/aircraft_systems/pdf/mq9b-seaguardian-datasheet.pdf [D]
45. GA-ASI, MQ-9B SkyGuardian spec sheet — https://www.ga-asi.com/teamskyguardiancanada/img/pdf/SpecSheet-MQ-9B-SkyGuardian.pdf [D]
46. Airforce Technology, Hughes HM400 modems for MQ-9B — https://www.airforce-technology.com/news/hughes-hm400-modems-mq-9b-skyguardian/ [P]
47. GA-ASI, Detect and Avoid datasheet (TCAS, ADS-B, ATAR) — https://www.ga-asi.com/air-force/img/downloads/Detect-and-Avoid_datasheet.pdf [D]
48. Shephard, India receives first ALS-50 — https://www.shephardmedia.com/news/air-warfare/india-receives-first-batch-of-als-50-loitering-munitions-from-tata/ [P]
49. DDP, ALS-50 / ALS-50 Mk II — https://www.ddpmod.gov.in/hi/node/7425 [D]
50. ThePrint, Army inducts Nagastra-1 — https://theprint.in/world/indian-army-inducts-indigenous-nagastra-1-kamikaze-drones-from-solar-industries/2132156 [P]
51. The Week, 450 Nagastra-1R delivered (Oct 2026) — https://www.theweek.in/news/defence/2026/10/13/indian-army-adds-450-nagastra-1r-drones-to-strengthen-short-range-precision-strike-capability-how-deadly-are-these-drones.html [P]
52. Wikipedia, Nagastra-1 — https://en.wikipedia.org/wiki/Nagastra-1 [W]
53. Alpha Defense, Nagastra-1 (1R encrypted links; Nagastra-2 EW claims) — https://alphadefense.in/encyclopedia/nagastra-1-loitering-munition/ [W]
54. DDP, Solar loitering munitions family — https://www.ddpmod.gov.in/hi/node/7456 [D]
55. Army Technology, Johnnette JM-1 — https://www.army-technology.com/projects/johnnette-jm-1-loitering-munition-india/ [P]
56. Shephard, India obtains Warmate — https://www.shephardmedia.com/news/air-warfare/india-obtains-warmate-loitering-munitions/ [P]
57. WB Group, Warmate datasheet (30 km, digital encrypted bidirectional link) — https://www.wbgroup.pl/app/uploads/2017/06/warmate_eng_large_22q2.pdf [D]
58. Shield AI release, India V-BAT, Jan 2026 — https://shield.ai/?p=15138 [D]
59. Army Recognition, V-BAT India (MPU5 130 km, C-band 180 km) — https://armyrecognition.com/news/aerospace-news/2026/india-selects-u-s-v-bat-vtol-drone-with-combat-proven-hivemind-autonomy-for-isr-missions [W]
60. BEL, Ground Control Station product page — https://bel-india.in/product/ground-control-station/ [D]
61. Army Technology, Astra Microwave products — https://www.army-technology.com/contractors/electronic/astra-microwave-products/ [P]
62. ITU-R Report M.2233 (5000–5150 MHz considered for UAS LoS CNPC) — https://www.itu.int/dms_pub/itu-r/opb/rep/R-REP-M.2233-2011-PDF-E.pdf [D]
63. NASA spectrum research for aviation (5030–5091 MHz UAS LOS) — https://ntrs.nasa.gov/api/citations/20220014889/downloads/ATR-2022-02442%20-%20Spectrum%20Research%20for%20Aviation%20Final%20ReportFINAL_121322.pdf [D]
