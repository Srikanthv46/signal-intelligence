# Indian private-industry tactical drones: radio links (public sources), slice 2

Scope: small and medium tactical multirotors, VTOL and fixed-wing minis, FPV/kamikaze and logistics drones.
Research date 2026-12-07. Tags: [D] datasheet, official or filing; [P] credible press; [W] weak (reseller, blog,
idrw/defence-fan outlets); [U] inference. "unknown" means no public source was found.

**Bottom line:** Indian makers almost never publish their link bands. The most useful public data is in the **buyer
specifications** (CRPF/MHA QRs and Army GeM bids), which set the bands the drones must use, and in a few reseller
datasheets.

## Per-product table

| Maker | Product | Class | User / service | Link bands | BW | Waveform / features | Radio | Range | Encryption | Refs |
|---|---|---|---|---|---|---|---|---|---|---|
| ideaForge | SWITCH 1.0 / V2 | fixed-wing VTOL mini, 7–10 kg | Indian Army (large orders), BSF, police | **2.4 GHz** [W, reseller]; band not on official pages | unknown | "Frequency Hopping & Auto channel selection", "resilience to communication jamming & interception", auto-tracking directional GCS antenna [D DDP page]; [W] | in-house (no model public) | 15–20 km [D] | AES-128 [W]; "encrypted, NDAA-compliant" [D] | 1,2,3 |
| ideaForge | NETRA V4 / V4+ / V4 Pro / Q6 V3 | quadcopter, 6–8 kg | Army, CAPF, police | **2.4 GHz or 5 GHz, depending on application** [W, reseller datasheet] | unknown | FHSS + auto channel selection, anti-jam claim, redundant multi-band GNSS [D DDP] | in-house | 10–15 km [D] | AES-128 [W] | 4,5,6 |
| ideaForge | NETRA 5 (Feb 2025) | quadcopter | defence/security | unknown | unknown | "advanced frequency hopping", continuous downlink, visual-nav RTH when GNSS is lost [P] | in-house | unknown | unknown | 7,8 |
| ideaForge | Q6 V2 (DGCA TC T08240000026, 19-Aug-2024) | quadcopter | civil, police | 2.4–2.48535 GHz "IF5064" C2 (caller's prior; **not re-found** publicly) | unknown | unknown | in-house IF5064 [prior] | 2 km VLOS, radio LOS 10 km [P] | AES-128 [prior] | 9,10 |
| ideaForge | Q6 V2 GEO (TC 2026) | mapping quad | civil | unknown | unknown | unknown | unknown | 20 km [D DDP] | unknown | 11 |
| ideaForge | ZOLT | strike/ISR multirotor | Army (₹75 cr contract) | unknown | unknown | 5 km loops without GNSS using visual odometry in Army EW trial [W] | unknown | unknown | unknown | 12,13 |
| Asteria Aerospace | AT-15 VTOL | fixed-wing VTOL <10 kg | Army/CAPF (marketed) | unknown ("license-free", so ISM [U]) | unknown | digital MIMO link [W] | unknown | 20 km LOS [W] | AES-128 [W] | 14 |
| Asteria Aerospace | A200 / A200-XT | micro quad 2.6 kg | police, CAPF | unknown | unknown | unknown | unknown | 5 km LOS [P] | unknown | 15 |
| IG Drones | JAGA | VTOL/fixed wing, 3–4 h | Indian Army (first batch Oct 2025), "no Chinese parts" | **2.4 GHz ExpressLRS** (control) [W] | ELRS LoRa/FLRC (protocol, not stated) | ELRS | ExpressLRS | 10 km [W] | ELRS has no encryption (binding phrase only) [U] | 16,17 |
| InsideFPV Ventures | Kamikaze FPV (DGCA TC T03260000065) | FPV kamikaze, 1 kg payload | Indian Army, ₹10 cr emergency buy | **RC 2.4 GHz, video 5.8 GHz**, 1200 TVL (analog), "15 Mbps" bitrate [W, vendor page, now removed] | unknown | analog 5.8 GHz VTX [U, from TVL rating] | unknown | 10 km [W] | unknown | 18,19,20 |
| Adani Defence | AGNIKAA VTOL-1 FPV kamikaze | FPV VTOL | Army EP-6 | unknown | unknown | unknown | unknown | ~5 km [P] | unknown | 21 |
| Indian Army (Fleur-de-Lis Bde + TBRL) | in-house FPV kamikaze | FPV, 400 g shaped charge | Army units (Rising Star Drone Battle School, >100 built) | unknown; Army GeM bids buy **RadioMaster** (137 bids in 2026), SpeedyBee, HGLRC, GEPRC, Skydroid, T-Motor, EMAX, RunCam, Eachine [P]. So ELRS/EdgeTX 2.4 GHz (900 MHz) control and analog 5.8 GHz video are likely [U] | — | COTS FPV | COTS Chinese | — | — | 22,23,24 |
| Zuppa Geo Navigation | Ajeet series (>500 delivered) | mini multirotor | Indian Army | unknown | unknown | STQC cyber-certified; NavGati board with dual-frequency GNSS; "Suraksha" monitor against unauthorised control [P] | unknown | unknown | unknown | 25,26 |
| Dhaksha Unmanned Systems | DH-HM (likely) logistics, 200 units (Aug 2023) | hybrid multirotor logistics | Indian Army | unknown | unknown | unknown | unknown | unknown | unknown | 27 |
| Throttle Aerospace | OFC tethered drones | tethered | Armed forces | **none: optical fibre** (RF-silent) [W] | — | — | — | — | — | 28 |
| Garuda Aerospace | G250, Trishul, Droni, Mini Hanuman, swarms | multirotor / fixed wing | Army (ADB review 2026), BEL MoU | unknown (agri line uses Skydroid H12, prior) | — | — | — | — | — | 29 |
| Marut Dronetech | SkySwift 56 (TC T05250000034) | surveillance quad | civil/police | unknown | — | — | — | — | — | 30 |
| FleetRF (radio maker) | anti-jam drone comms (Army tender, Nov 2025) | datalink | Indian Army | unknown | unknown | dynamic FHSS, encryption, adaptive power [P/W] | FleetRF in-house | unknown | yes (unspecified) | 31 |
| Bharati Exicom (radio maker) | SDR datalinks, Cockatoo mesh, Condor Lite COFDM | datalink | DRDO labs, platform OEMs; claims "most unmanned platforms flying in India" | **UHF, L, S, C options outside ISM** [W, CEO op-ed] | unknown | MANET, adaptive FHSS, LPI/LPD, COFDM (Condor Lite) | Exicom | 1–150 km claimed | AES-256 claimed | 32,33 |
| iWave Systems (radio maker) | FPS 8408 | MANET module | (no Indian drone user confirmed) | **806–826 MHz, 1428–1448 MHz** | 8 MHz | COFDM MANET [U] | iWave | 7–8 km, 0.4 W | AES-128 | 34 |
| DRDO DEAL | Compact Data Link System | datalink | small UAVs, loitering munitions, swarms (development) | **L-band** | unknown | 2T2R MIMO | DRDO | unknown | "secure" | 35 |
| HAL/SLRDC | UDLU-1000A UHF datalink | datalink (larger UAVs) | — | 450–500 MHz | unknown | FEC; 200 kb/s up, 2 Mb/s down | HAL | 100 km TM / 10 km video | AES-256 | 36 |

Not found (no public RF data): Raphe mPhibr, Throttle RF products, Aadyah, BonV, Sagar Defence, Omnipresent,
Edall, Aerostrovilos (engines, not radios), Tonbo, Scandron, Vyomika, Grene Robotics, Big Bang Boom (mostly
counter-UAS), Bharat Rohan, Drogo, Vayudh, DroneYards, AeroDrone (225 FPVs), Hild.

## Buyer specifications: what the bands must be (strongest evidence)

- **CRPF Small UAV for ISR, 180 min (Feb 2025) [D]**: "S & C frequency band uplink and downlink, on license free
  band (i) 2.4 GHz (ii) 5.8 GHz or (iii) 2.4 and 5.8 GHz"; at least 128-bit encryption; multiple GNSS **including
  NavIC**; LOS ≥20 km. The 45-min Small UAV QR has the same wording. [37,38]
- **CRPF Nano and Micro UAV RFIs [D]**: datalink "S/C band (2 GHz to 6 GHz)", at least 128-bit AES; Micro UAV GNSS
  includes NavIC. [39,40]
- **CRPF Small UAV for 2D/3D mapping [D]**: AES-128 or better; "automatically and continuously hop between 4 or more
  user selectable channels". [41]
- **CRPF tethered UAV [D]**: drone link "license free band i.e. 2.4 GHz or 5.8 GHz", plus an IP VHF repeater
  payload at 136–174 MHz. [42]
- **CRPF draft QR, "OFC+RF FPV Kamikaze" (Nov 2026) [D]**: at least one C2 link in **S/C band, FHSS (auto)**,
  "wide-band FHSS radio", dual radios for C2 and telemetry in RF mode, fibre-optic mode with everything on fibre,
  range ≥15 km (OFC ≥7.5 km). [43]
- **Army GeM bid GEM/2026/B/8237446 (28 Nov 2026), 101 UAVs, 10 kg payload, mortar-bomb drop [W idrw]**:
  **sub-GHz FHSS link, at least 100 hops/s**; ArduPilot/PX4; multi-band GNSS (GPS/GLONASS/Galileo/BeiDou). [44]
- **Army GeM bid: 290 fibre-optic FPV drones, 5 km [W]** (no RF). [45]
- Post-Sindoor industry view: many Indian drones use open civilian bands; the Army wants encrypted military bands
  (the press says "VHF") [P]. In Army EW trials of 46 firms (Sep 2025), more than 80 % of prototypes lost navigation
  [W]. [46,47]

## Notes

1. ideaForge's DRHP/RHP (2023) and annual reports name no radio supplier. The only China-origin item disclosed was
   "non-critical components" from a Swiss OEM made in China (2023 controversy) [P]. ideaForge claims more than 60 %
   indigenisation, with flight controllers, gimbals and software built in-house or by trusted suppliers [W]. [48,49]
2. "IF5064" did not appear in any search. The DGCA TC PDFs are not indexed. ETA/WPC numbers: none found.
3. The 2023 ban on Chinese components (Reuters) covered "cameras, radio transmission and operating software" [P].
   Nothing public names what replaced the radios. Army GeM bids kept specifying Chinese FPV parts: 689 bids from
   2021 to Nov 2026, 580 of them from the Army; RadioMaster appears in 137 bids in 2026 and DJI in 96 [P]. [22,50]
4. No public source ties any Indian military drone to Silvus, Doodle Labs, Microhard, Persistent MPU5, Herelink or
   SIYI. A Bharat Skytech blog claims DGCA "prioritises" Skydroid H12/T12 and SIYI MK15/MK32 [W]. [51]
5. RF-sensing implications [U]:
   - Expect 2.4 GHz and 5.x GHz ISM links (FHSS and auto channel selection) on ideaForge, Asteria and CAPF small UAVs.
   - FPVs: 2.4 GHz (or 868/915 MHz) ELRS control plus analog 5.8 GHz video.
   - A growing number of tethered and fibre FPVs emit no RF.
   - New Army bids push sub-GHz FHSS (≥100 hops/s) and L-band/UHF military links (DRDO CDLS, Exicom, iWave 1.4 GHz /
     806 MHz).

## References
1. https://www.ddpmod.gov.in/hi/node/7158 (DDP: SWITCH)
2. https://mavdrones.com/wp-content/uploads/2024/09/IdeaForge-Switch.pdf (via search summary; 403 on fetch)
3. https://us.ideaforgetech.com/defense-solutions/
4. https://www.ddpmod.gov.in/hi/node/7157 (DDP: NETRA V4/Q6V3)
5. https://mavdrones.com/wp-content/uploads/2024/09/NETRA-V4-UAV.pdf (search summary)
6. https://ideaforgetech.com/brochures/NETRA_V4.pdf (official brochure, no RF details)
7. https://www.theweek.in/news/defence/2025/02/07/game-changer-netra-5-drone-is-here-this-ai-powered-military-uav-can-defy-jamming-operate-in-extreme-conditions.html
8. https://www.janes.com/defence-intelligence-insights/defence-news/air/aero-india-2025-ideaforge-unveils-uav-platforms
9. https://www.sgs.com/-/media/sgscorp/documents/corporate/brochures/sgs-cp-application-status-en-in.cdn.en-IN.pdf
10. https://dronelife.com/2024/08/21/ideaforges-q6-v2-receives-dgca-certification-enhancing-uav-capabilities/
11. https://www.ddpmod.gov.in/hi/node/7155
12. https://idrw.org/gps-blackout-blues-indian-army-issues-ultimatum-to-drone-makers-go-jam-proof-or-go-home/
13. https://www.janes.com/defence-intelligence-insights/defence-news/air/special-report-indias-ideaforge-advances-sovereign-uav-capabilities
14. https://www.scribd.com/document/725808955/AT-15-Product-Brochure
15. https://www.punekarnews.in/?p=103205
16. https://idrw.org/ig-drones-hands-over-first-batch-of-jaga-uavs-to-indian-army-a-leap-in-indigenous-high-altitude-surveillance/
17. https://www.theweek.in/news/defence/2025/01/29/no-chinese-parts-indian-army-signs-contract-to-secure-highly-advanced-reliable-indigenous-drones-from-ig-drones.amp.html
18. https://insidefpv.com/pages/kamikaze (search snippet carried the RF/video lines; the live page no longer shows them)
19. https://insidefpv.com/pages/kamikaze-1
20. https://idrw.org/indian-army-bolsters-arsenal-with-10-crore-emergency-deal-for-insidefpvs-high-speed-kamikaze-drones/
21. https://indianmasterminds.com/news/defence/adani-agnikaa-vtol-1-fpv-kamikaze-drone-ulpgm-indian-army-202419/
22. https://www.deccanchronicle.com/amp/nation/army-tenders-for-chinese-drone-parts-raise-security-concerns-2006732
23. https://www.republicworld.com/defence/indian-armed-forces/indian-army-deploys-first-of-its-kind-kamikaze-fpv-drone-in-pathankot-trials
24. https://www.outlookindia.com/national/chinese-drone-components-indian-army-tenders-dfi-689-procurement-notices
25. https://www.aviation-defence-universe.com/zuppa-delivers-over-500-stqc-certified-cyber-secure-drones-to-indian-army/
26. https://www.outlookindia.com/national/sai-pattabiram-interview-zuppa-founder-drone-chinese-component
27. https://www.armyrecognition.com/archives/archives-land-defense/land-defense-2023/dhaksha-unmanned-systems-to-supply-200-logistic-quadcopter-drones-to-indian-army
28. https://idrw.org/throttle-aerospace-delivers-ofc-based-tethered-drones-to-indian-armed-forces-for-secure-surveillance-operations/
29. https://www.indiandefensenews.in/2026/09/garuda-aerospace-showcases-defence.html
30. https://analyticsindiamag.com/ai-news-updates/marut-drones-gets-dgca-certification-for-its-skyswift-56-surveillance-drone
31. https://www.indiandefensenews.in/2025/11/fleetrf-secures-indian-army-tender-for.html
32. https://dailypioneer.com/news/the-invisible-backbone-data-links-in-the-age-of-unmanned-warfare
33. https://idrw.org/exicom-showcases-condor-lite-1w-tactical-communication-system-for-ugvs-with-mesh-and-cofdm-connectivity/
34. https://www.iwavecomms.com/uploads/FPS-8408-Specs.pdf
35. https://www.indiandefensenews.in/2026/10/drdo-advances-indigenous-compact-data.html
36. https://www.ddpmod.gov.in/hi/node/12452
37. https://crpf.gov.in/Upload/Tender/Draft QRs and TDs of small UAV for ISR Purpose (180 minutes)-571.pdf
38. https://crpf.gov.in/Upload/Tender/Draft QRs-TDs of Small UAV for ISR Purpose (45Min Endurance)-490.pdf
39. https://crpf.gov.in/Upload/Tender/NANO UAV RFI English-780.pdf
40. https://crpf.gov.in/Upload/Tender/Micro UAV RFI English-314.pdf
41. https://crpf.gov.in/Upload/Tender/Draft QRs_TDs of Small UAV for 2D and 3D Mapping 60 & 120 Minutes-779.pdf
42. https://crpf.gov.in/writereaddata/images/pdf/TETHEREDUAV.pdf
43. https://mha.gov.in/files/comments_oem_stakeholders_draft_documents/QRSTds_09112026.pdf
44. https://idrw.org/?p=431579
45. https://idrw.org/?p=431021
46. https://www.onmanorama.com/news/india/2025/05/30/drones-india-pakistan-conflict-gaps-electronic-warfare.amp.html
47. https://www.businesstoday.in/india/story/ex-army-general-warns-most-drones-in-op-sindoor-were-assembled-core-systems-are-not-made-in-india-482646-2025-07-01
48. https://cwv.the-captable.com/2025/04/india-drone-ideaforge-garuda-aerospace-china
49. https://www.bseindia.com/corporates/download/303847/IPO%20Open/RedHerringProspectus_20230622144308.pdf (RHP; not text-searched here)
50. https://www.scmp.com/news/asia/south-asia/article/3230341/india-bans-military-drone-makers-using-china-made-parts
51. https://bharatskytech.com/?p=11304
