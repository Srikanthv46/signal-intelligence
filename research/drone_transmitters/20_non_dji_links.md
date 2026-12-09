# Non-DJI drone video / data / control links: blind detection and make-level identity (research 2026-11-27)

Scope: Autel SkyLink, SIYI, Skydroid / YunZhuo, FIMI, XAG and Indian airframes (ideaForge, Garuda, Marut and other
DGCA type-certified agri drones), Potensic, Wi-Fi toys, Parrot, Skydio, Hubsan, Herelink, Doodle Labs, Silvus,
Microhard. This file extends `02_digital_video.md` §4–5 and PLAN items **B1** (Skydroid / SIYI downlinks), **B4**
(Skydio Connect, Parrot), **S3** (fixed symbols) and the Autel / Potensic / FIMI / Hubsan entries of
`14_market_gap_survey.md`. It does not repeat the DJI, Walksnail, HDZero and Herelink PHY rows of file 02.

**Evidence tags** (as in file 02): **[D]** datasheet, regulatory filing or vendor statement; **[M-3p]** measured by a
third party; **[M-lib]** measured by this library; **[U]** unverified or the researcher's inference; "?" unknown.
**[D-tc]** = DGCA type certificate (India) naming the C2-link equipment. File-02 references are cited as 02-[n].

**Access note (2026-11-27):** fccid.io, fcc.report, device.report and apps.fcc.gov all return HTTP 403 to this
environment, and MDPI blocks automated downloads too. FCC test-report numbers below come from search-engine extracts of
those pages, and they are tagged [D] only when the extract gave the value. Opening the PDFs by hand (§7 Q1) is the
cheapest next step for every [U] FCC value.

---------------------------------------------------------------------------------------------------------------------
## 1. Main findings
1. **India's agricultural fleet runs Skydroid (YunZhuo) radios.** DGCA type certificates name the C2-link
   equipment. Seven of nine certificates checked list **Skydroid T12** (Leap A10, NAI Agro, MD-10H, Kisan Drone V10,
   Marut AG365), **Skydroid T10** (Eduquis PAWAN) or **Skydroid H12** (Garuda GA-AD-M), all at 2.40/2.42–2.48 GHz
   [D-tc][1–7]. One certificate (Thanos SYENA-H10i) lists **SIYI MK15** [1, search extract; PDF 404]. ideaForge Q6 V2
   uses its own **IF5064** C2 link at 2.4–2.48535 GHz (WPC ETA-SD-20190804105) [D-tc][8]. Bench priority: **T12, T10,
   H12, then MK15.**
2. **Autel SkyLink uses LTE channelisation.** Measured video widths are **18 MHz (EVO II Pro), 13.6 MHz (EVO
   Nano), 9 MHz (EVO Lite)**, plus a **1.2 MHz × 0.8 ms** burst on both EVO II Pro and EVO Lite [M-3p][9]. These
   match the 15 kHz × 1200 / 900 / 600 subcarriers of LTE 20 / 15 / 10 MHz and one 1.4 MHz LTE channel (72 sc =
   1.08 MHz). The FCC EVO II V3 grant has **1.4 / 10 / 20 MHz bandwidth modes**; another Autel filing has 3 / 5 / 10 /
   20 [D][10]. One Autel test report lists the **1.4 MHz mode as 73 channels at 2403.5–2475.5 MHz (1 MHz raster)**
   and the **10 MHz mode at 2407.5–2471.5 MHz** [D, search extract][11]. The EVO II grant ranges are 904–926,
   2403.5–2475.5 and 5728–5847 MHz [D][10][12]. This is the same channelisation as DJI OcuSync 1.0 (1.4/10/20 MHz,
   2403.5–2477.5 on a 1 MHz raster, file 02 §1). Bandwidth and raster cannot separate Autel from DJI 15 kHz links;
   the sync sequences and the hop timing must.
3. **Artosyn (AR8001 / AR8020 / AR8030) is the de facto non-DJI video chip in China.** Artosyn's CTO names Autel
   (道通), Hubsan (哈博森), FIMI (飞米), Zero Zero (零零) and Kebite (科比特) as long-term wireless-link customers. He
   claims >70 % of the non-DJI drone image-link chip market. The V-Coptr Falcon is AR8020 + AR8003 [D, vendor
   interview][13]. Generations: AR8001+AR8003 → AR8020+AR8003S (2016) → AR9201 → AR8030 (2022; 150 MHz–7 GHz, ≤ 40 MHz
   BW) [13]. AR8030 bandwidth gears are **1.25 / 2.5 / 5 / 10 / 20 / 40 MHz** [M-3p][14]. Its 10 MHz profile is
   **1024-pt FFT at 11.2 MS/s (10.94 kHz)**, LDPC 576/1152/2304, a 2 × 24-symbol interleaver and a 96-bit FCH
   [M-3p][15]. The library's 10.94 kHz "Walksnail / AR8030 / Lightbridge 2-like" class is therefore the expected
   numerology for **Hubsan, FIMI and Potensic (if Artosyn), and possibly the Autel Nano / Lite**. This is not proven
   for any of these makes [U].
4. **The hop-timing table can grow from RFUAV** [02-9][16], which measured more non-DJI models than file 02 copied:
   Parrot, YunZhuo H12 / H16 / H30, and Autel EVO Nano (that row looks corrupt). It also gives a **hop-pattern
   period** (FHSPP), a fourth discriminator the library does not use yet. Skydroid H12 14.381 ms ≈ 5 × 2.969 ms;
   Skydroid T10 14.722 ms ≈ 5 × 2.911 ms; Herelink 10.09 ≈ 2 × 5.16 ms; YunZhuo H16 10.19 ≈ 2 × 5.09 ms.
5. **The MK15 and MK32 are 5 GHz links; only the "E" variants are 2.4 GHz.** SIYI staff: MK15 / HM30 / MK32 operate at
   **5100–5825 MHz**, and **MK15E / MK32E are 2.4 GHz only and not link-compatible** [D, vendor forum][17][18]. HM30 FCC:
   5745–5825 MHz, 21.2 mW conducted [D][17]. RFUAV recorded "MK15" and "MK32" at 2.44 GHz [16], so its units were
   probably the E variants. The library's `HOP_MODELS` names should read "SIYI MK15E-like" and "MK32E-like" until a
   5 GHz unit is measured.
6. **Remote ID names the make before any PHY work.** ASTM F3411 serials carry the FAA manufacturer code (file 13):
   1748 Autel, 1910 Potensic, 1863 XAG, 1971 FIMI, 1865 Holy Stone, 1892 SJRC, Skydio and Parrot as in file 13 §2.2.
   Where an aircraft broadcasts Remote ID (US / EU firmware), the link-timing label only has to agree with it. Indian
   airframes have no Remote ID mandate (Digital Sky NPNT is not broadcast), so PHY features carry the identification
   there [U].

---------------------------------------------------------------------------------------------------------------------
## 2. Per-make findings

### 2.1 Autel Robotics (SkyLink 1.0 / 2.0 / 3.0)
| Item | Value | Tag / src |
|---|---|---|
| Models → link | EVO II v1/v2 (SkyLink 1-class, 2.4/5.8); EVO II v3, Lite / Lite+, Nano / Nano+ (SkyLink 2.0, tri-band 900/2.4/5.8, 900 FCC only); EVO Max 4T / Alpha (SkyLink 3.0: 900 / 2.4 / 5.2 / 5.8, 5.2 FCC/CE/UKCA only, 900 FCC only, 6 antennas, AES-256, optional 4G) | [D][19][20] |
| FCC grantee | **2AGNT**. EVO II V3 aircraft `2AGNTMDC240958A` (2022-08-01, JianYan lab): 904–926, 2403.5–2475.5, 5728.0–5847.0 MHz, 1.4 / 10 / 20 MHz modes. EVO II `2AGNTMCA2458A` (2020): 10 / 20 MHz. EVO Lite `2AGNTMDXM2409A`. Smart Controller SE V2 `2AGNTEF62` (2024): 900M / 2.4G / 5.7G **1.4M** RF test appendices; 99 % OBW at 904 MHz "QPSK MIMO" ≈ 1.10 MHz | [D][10][12] |
| Channel raster | 1.4 MHz mode: **2403.5 + n MHz, n = 0…72** (73 ch). 10 MHz mode: centres 2407.5…2471.5. 5.8 GHz: 5728–5847. 900: 904–926 | [D extract][11] |
| Video (downlink) | **15 kHz LTE-like** [02-27, M-3p]. Occupied: EVO II Pro **18 MHz** (1200 sc), EVO Nano **13.6 MHz** (≈ 900 sc = LTE 15 MHz), EVO Lite **9 MHz** (600 sc) [M-3p][9]. RFUAV: Nano video "20 MHz" at 5.77 GHz [M-3p][16] | [9][16] |
| Inferred numerology | 20 MHz: 2048 FFT @ 30.72 MS/s, Tu 66.67 µs; 10 MHz: 1024 @ 15.36; CP LTE normal 144/160 (/2048) **[U: CP and frame never published]** | [U] |
| Uplink / control | **1.2 MHz × 0.8 ms** bursts (EVO II Pro, EVO Lite) [M-3p][9]. The 1.4 MHz FCC mode with 73 × 1 MHz channels is consistent with a 1.08 MHz (72-sc) FHSS uplink [U]. The RFUAV Nano row (4 MHz, dwell 4 ms, duty 29.53 = file size) is column-shifted: do not use | [9][16] |
| Antennas | EVO II v3: 1T2R (file 02) [D]; Max 4T: 6 antennas [D] | [19] |
| Chip | not named by Autel ("SkyLink 2.0 integrated chipset"). Autel is an Artosyn customer [13], but the 15 kHz / LTE widths do not fit Artosyn's 802.16e-like 10.94 kHz profile. Either a different chip, or Artosyn running an LTE-like profile [U] | [13] |
| Collision | MDPI: "identical configurations for DJI Mini 2 and Autel Evo II Pro" (bandwidth + hop pair) [9]. Library OS2 hop row: 1.1 MHz × 0.51 ms. At the current 20 % on-time tolerance the two separate (0.51 vs 0.8 ms) | [9] |

### 2.2 SIYI (思翼)
| Item | Value | Tag / src |
|---|---|---|
| Products | HM30 (link only), MK15 / MK15 Enterprise / MK15 Agri, MK32 / MK32 Enterprise / Dual, FT24 (RC only), A8 mini / ZR10 / ZR30 / ZT30 (cameras on the HM30 / MK air unit Ethernet: no own RF link) | [D][18][21] |
| Bands | HM30 / MK15 / MK32: **5100–5825 MHz** "centred 5550" (vendor) [D-forum]; HM30 FCC `2AZBB-HM30`: 5745–5825 MHz, **0.0212 W** [D][17]. **MK15E / MK32E: 2.4 GHz only**, not compatible with MK15 / HM30 / MK32 [D-forum][18] | [17][18] |
| Channels | "16 communication channels" means RC channels, not RF channels. HM30 forum: "max 5 frequency channels without interfering", ≤ 3 in crowded areas [D-forum] → ~5 non-overlapping RF channels in 5100–5825 [U] | [17][21] |
| Rates | Downlink 8 Mb/s, uplink 4 Mb/s (near field); video H.265 12 Mb/s; latency 150–180 ms | [D][21] |
| PHY | **unpublished.** SIYI says "self-developed" link. SIYI staff: no RF power or bandwidth change with range; modes are "software optimisation" [D-forum] → fixed channel width [U] | [17] |
| Hops (RFUAV, at 2.44 GHz → E variants [U]) | MK15: 3.32 MHz, 1.55 ms every 4.985 ms; MK32: 7.23 MHz, 0.47 ms every 5.01 ms; FT24: 4.59 MHz, 1.61 ms every 12.09 ms, pattern 50.05 ms [M-3p] | [16] |
| Chip | not found. The MK15 ground side is Qualcomm 8-core Android (decode only) [D] | [22] |

### 2.3 Skydroid (云卓 YunZhuo; Quanzhou Skydroid Technology)
| Item | Value | Tag / src |
|---|---|---|
| FCC grantee | **2ATGZ**: `2ATGZQZYZH12` (H12 RC, DTS + Part 15 spread spectrum, "Test report 2.4G part 1/2", 2021-07-02), `…R12` (R12 RX, "DSS report"), `…H16`, `…R16`, `…T10`, `…R10`, `…T12`, `…G12`, `…G20`, `…H30` | [D][23] |
| Bands | H12 / H16 / T12 / T10: **2.400–2.483 GHz FHSS** (manual), 20 dBm CE / 23 dBm FCC [D][24]. DGCA certificates: T12 2420–2480 or 2401–2471; T10 2.42–2.48; H12 2.402–2.480 [D-tc]. H16 also 5180–5240, G12 5745–5825 (file 14) [D] | [1–7][24] |
| Video | H12: "SDR-based video transmission", Android on Snapdragon 625. H16: "out-of-step frequency hopping" (失步跳频), dual antennas, 1080p. **No numerology published** | [D][24] |
| Hops / bursts | **Skydroid H12: 6.06 MHz, 0.25 ms every 2.969 ms, pattern 14.381 ms** (2.47 GHz). **Skydroid T10: 5.273 MHz, 0.27 ms every 2.911 ms, pattern 14.722 ms**. **YunZhuo H12: 4.68 MHz, 2.58 ms every 3.0 ms, pattern 15.3 ms. YunZhuo H16: 10.05 MHz, 1.05 ms every 5.09 ms, pattern 10.19 ms; video 20 MHz. YunZhuo H30: 4.5 MHz, 1.36 ms every 5.0 ms** [M-3p] | [16] |
| Note | "Skydroid H12" and "YunZhuo H12" are the same brand, but their timings differ: 0.25 ms bursts vs 2.58 ms nearly continuous. Either two hardware or firmware generations, or RFUAV caught the controller (uplink) in one recording and the air-unit downlink in the other [U] | |
| Chip | not found (Chinese and English searches) | – |

### 2.4 FIMI, Hubsan, Potensic, toy Wi-Fi drones
| Make / model | Link facts | Tag / src |
|---|---|---|
| **FIMI X8 SE 2020 / 2022 / 2022 V2, X8 Mini, X8 Tele** | X8SE 2022 V2: **2.4 GHz only**, "RokLink 3rd gen", 10 km; the 2020 model was called "TDMA v2", 8 km. FIMI is an Artosyn customer [13] → AR8020/AR8030-like 10.94 kHz expected [U]. FCC ID not found (grantee "Shenzhen FIMI Robot Technology") | [D][25][13] |
| **Hubsan Zino Pro (2019)** | FCC `2AN75-ZINOPRORX`: **802.11a OFDM, 20 MHz channel spacing** at 5.8 GHz [D extract] → standard Wi-Fi PHY | [26] |
| **Hubsan Zino Mini Pro / Zino 2+ (SyncLeas 3 / 4)** | 5.725–5.850 [02-32]; 1080p30, 20 Mb/s, 10 km (CE 6 km). Hubsan is an Artosyn customer [13] → AR80xx-like [U] | [D][27] |
| **Potensic Atom (PixSync 3.0)** | **2.400–2.4835 GHz only**, < 20 dBm EIRP, 720p, 200 ms, 6 km [D]. Atom 2 (PixSync 4.0): 2.4 GHz, 1080p30 [D]. Atom 3 (PixSync 5.0): 2.4 / 5.2 / 5.8 [U, one review]. Chip: Artosyn rumoured (file 02) [U]; Potensic is not in Artosyn's named-customer list | [28] |
| **Holy Stone, Ruko, SJRC, Bwine and similar** | phone- or RC-hosted **802.11 b/g/n 2.4 GHz or 802.11a/n 5.8 GHz AP** (20 MHz, 312.5 kHz) for video, plus a separate 2.4 GHz GFSK RC (XN297 / BK2425 class, file 10 / 19) [U]. GPS models with "5.8G FPV" use 802.11 at 5745–5825 [U] | – |
| Zero Zero V-Coptr Falcon | AR8020 + AR8003 [D][13] | [13] |

### 2.5 Parrot (ANAFI, ANAFI USA / Thermal / Ai / UKR)
| Item | Value | Tag / src |
|---|---|---|
| ANAFI / Thermal / USA (Skycontroller 3) | **Wi-Fi 802.11 a/b/g/n, 2.4 / 5.8 GHz**, 4 km [D] | [29] |
| ANAFI Ai (Skycontroller 4) | OFDM "802.11 parameters"; channels **2412–2462 (5 MHz raster), 5745–5825 (20 MHz raster)**; drops to **10 MHz bandwidth** at range edge (+3 dB); **MIMO STBC**; 4 antennas at 2.5 dBi; −94 dBm at 6.5 Mb/s (= HT MCS0 at 20 MHz). Plus a **4G LTE UE** (> 28 bands, 700 MHz–2.6 GHz), with link quality checked every 100 ms and a switch to 4G below 1.5 MB/s | [D][30] |
| RFUAV "PARROT" (model not given) | at 5.75 GHz: 20.01 MHz video, 18.36 MHz "hop" width, 0.8 ms, 21.5 ms [M-3p] → an HT20 PPDU train (17.8 MHz occupied) | [16] |
| Identity | standard Wi-Fi: the library's `wifi_ofdm` / `wifi_ofdm_scaled` already decode it. Identity comes from the MAC OUI (Parrot 90:3A:E6, A0:14:3D, 00:12:1C, 00:26:7E [U: check IEEE list]), the SSID ("Anafi-…" [U]) and Remote ID. The ANAFI Ai 10 MHz mode = 802.11 at half clock (156.25 kHz, the library's scaled path) | [U] |

### 2.6 Skydio (X10 / X10D, Skydio 2/2+)
| Item | Value | Tag / src |
|---|---|---|
| Connect SL | **2400–2483.5 and 5150–5850 MHz, 2 TX / 4 RX**, EIRP 34.3–35.9 dBm, 12 km. A May 2024 firmware enabled **80 MHz** bandwidth on the ground for uploads [D][31][32] | [31][32] |
| Connect MH (X10D) | **Microhard radio** (the X10D Control and Telemetry ICD applies "only to X10D with Microhard radio"), 2×2, bands incl. **2040–2110, 2300–2390**, up to 2.47 GHz [D][31][33] → Microhard pMDDL-class OFDM (§2.8) | [31][33] |
| Connect 5G / Fusion | built-in LTE / 5G modem, fused with SL [D] | [31] |
| Skydio 2 / 2+ | FCC grantee **2ATQR** (`2ATQRSDRC2V1` drone, `2ATQRSBEC1V1` beacon, `2ATQRSMODBV3` controller), Part 15.247 report by Electro Magnetic Test [D] | [34] |
| PHY inference | an 80 MHz mode with 2T4R in the 2.4 / 5 GHz Wi-Fi bands implies an **802.11ac/ax chipset** for SL [U]. Expect 312.5 kHz (or 78.125 kHz for HE) OFDM, possibly at 20 / 40 / 80 MHz. Verify on a capture (Wi-Fi decode → OUI) | [U] |

### 2.7 Herelink (CubePilot) v1.0 / v1.1 / Blue / 2.0
No PHY change found. Herelink 2.0 is still the Pinecone S1 (A7 + DSP SDR), **2.4 GHz only, 20 / 10 MHz**, −99 dBm at
20 MHz, 110 ms [D][35]. File 02 §5 PHY (LTE PSS 25/29/34, 10 ms frame) applies to all versions. The 2.0 version
cannot be told apart on air (file 11) [U].

### 2.8 Professional data links
| System | PHY facts | Tag / src |
|---|---|---|
| **Doodle Labs Mesh Rider** | waveform built "on the COFDM / MIMO technology specified in IEEE 802.11" on OpenWrt [D][36]. Channel widths **3 / 5 / 10 / 20 / 40 MHz** (RM-2450: 12 Mb/s at 3 MHz … 100 Mb/s at 40 MHz) [D][37]. Bands 900 MHz–6 GHz incl. 1.6–2.5 GHz (RM-1700, RM-2100) | [36][37] |
| Mesh Rider numerology (inferred) | 802.11 with the clock scaled to the channel width: 20 → 312.5 kHz (Tu 3.2 µs), 10 → 156.25, 5 → 78.125, 3 → ~46.9 kHz (Tu 21.3 µs) [U]; 40 MHz = HT40. The library's `wifi_ofdm_scaled` should lock to the L-STF/LTF at these clocks | [U] |
| **Microhard pMDDL2450 / 5824 / 1624** | OFDM BPSK–64QAM 5/6, LDPC, 2×2 MIMO, MRC / ML. **4 MHz and 8 MHz channel widths** (pMDDL2450: 1.5 Mb/s BPSK 1/2 at 4 MHz, −102.5 dBm) [D][38]. Library capture: **802.11n at an 11 MHz clock, STBC** (file 02 §5) [M-lib] | [38] |
| **Silvus StreamCaster** | MN-MIMO OFDM 20 / 10 / 5 / 2.5 / 1.25 MHz, 300 MHz–6 GHz (file 02) [D]. Numerology unpublished | 02-[40] |

### 2.9 XAG and Indian makers
| Make / model | C2 / video link | Tag / src |
|---|---|---|
| XAG P100 / P150 / V50 (ARC3 Pro RC `2A46G-M3ARC3AH`; ACS2 / ACS2G ControlStick) | ARC3 Pro: **2.4000–2.4835 + 5.725–5.850 GHz**, 2.4 ≤ 20 dBm, 5.8 ≤ 33 dBm EIRP, Wi-Fi + 4G dual-SIM, 1 km; ACS2: 2.4 / 5.8, 23 dBm, 800 m; ACS2G: 2.4 only. Short range + 4G → cellular-assisted ops; RF PHY unknown | [D][39] |
| ideaForge Q6 V2 | **IF5064** (in-house), 2.4–2.48535 GHz, auto-tracking directional ground antenna, AES-128 | [D-tc][8] |
| ideaForge SWITCH | 2.4 GHz, auto-tracking directional antenna, AES-128 | [D-retail][40] |
| Garuda GA-AD-M (agri) | **Skydroid H12**, 2.402–2.480 GHz | [D-tc][7] |
| Marut AG365 | **Skydroid T12** [D-tc, search extract] | [4] |
| Nextleap Leap A10, NAI Agro, Multiplex MD-10H, Ved Prabha Kisan V10 | **Skydroid T12** (2420–2480 / 2401–2471 MHz) | [D-tc][2][3][5][6] |
| Eduquis PAWAN | **Skydroid T10**, 2.42–2.48 GHz | [D-tc][1] |
| Thanos SYENA-H10i | **SIYI MK15** [D-tc, search extract] | [41] |
| Dhaksha DH-Q4 | "Transmitter and on-board receiver" (not named) | [D-tc][42] |
| IoTechWorld Agribot | not found | – |

---------------------------------------------------------------------------------------------------------------------
## 3. Summary table for blind detection
Columns: SCS (kHz) / Tu (µs) / CP / occupied BW / frame or burst period / uplink hop (BW MHz × on ms every period
ms, pattern ms) / raster. "–" = not applicable, "?" = unknown.

| Make / model | SCS / Tu | CP | Occupied BW (MHz) | Frame / burst | Hop BW × on / period (pattern) | Raster / bands | Conf. |
|---|---|---|---|---|---|---|---|
| Autel EVO II Pro (SkyLink 1/2) | 15 / 66.67 | ? (LTE 144/2048 [U]) | **18** | ? | **1.2 × 0.8** / ? | 1 MHz, x.5 MHz centres; 2.4 / 5.8 (+900 FCC) | BW, hop [M-3p]; raster [D] |
| Autel EVO Nano | 15 [U] | ? | **13.6** [M-3p] (RFUAV 20) | ? | RFUAV row corrupt | 2.4 / 5.8 | [M-3p] |
| Autel EVO Lite / Lite+ | 15 [U] | ? | **9** | ? | **1.2 × 0.8** / ? | 2.4 / 5.8 (+900 FCC) | [M-3p] |
| Autel EVO Max 4T (SkyLink 3) | ? | ? | ? | ? | ? | 900 / 2.4 / 5.2 / 5.8 | bands [D] |
| Skydroid H12 | ? | ? | ? (video) | – | **6.06 × 0.25 / 2.969 (14.381)** | 2.402–2.480 | [M-3p] |
| Skydroid T10 | ? | ? | ? | – | **5.273 × 0.27 / 2.911 (14.722)** | 2.42–2.48 | [M-3p] |
| YunZhuo (Skydroid) H12 alt. | ? | ? | ? | – | 4.68 × 2.58 / 3.0 (15.3) | 2.4 | [M-3p] |
| YunZhuo H16 | ? | ? | **20** (video) | – | **10.05 × 1.05 / 5.09 (10.19)** | 2.4 (+5180–5240) | [M-3p] |
| YunZhuo H30 | ? | ? | ? | – | 4.5 × 1.36 / 5.0 (5.0) | 2.4 | [M-3p] |
| Skydroid T12 (India's most common) | ? | ? | ? | ? | ? | 2.42–2.48 | bands [D-tc] |
| SIYI MK15E-like (2.4) | ? | ? | ? | – | 3.32 × 1.55 / 4.985 | 2.4 | [M-3p] |
| SIYI MK32E-like (2.4) | ? | ? | ? | – | 7.23 × 0.47 / 5.01 | 2.4 | [M-3p] |
| SIYI FT24 (RC only) | – | – | – | – | 4.59 × 1.61 / 12.09 (50.05) | 2.4 | [M-3p] |
| SIYI HM30 / MK15 / MK32 (5 GHz) | ? | ? | ? | ? | ? | 5100–5825 (FCC 5745–5825), ≤ 5 channels | [D] |
| Herelink (all) | 15 / 66.67 | LTE | 18 / 9 | 10 ms (5 ms half) | 2.96 × 0.52 / 5.16 (10.09) | 2.4 | [M-lib][M-3p] |
| Artosyn AR8030 class (Walksnail, ArtLynk, Draco, SteadyDigital, StartRC; FIMI / Hubsan / Potensic? [U]) | 10.94 / 91.43 | 1/8 | gears 1.25–40 | 7.163 ms (Walksnail) [M-lib] | ? | 37 MHz raceband; 5340–5620 / 40 MHz | [M-lib][M-3p] |
| Parrot ANAFI family | 312.5 / 3.2 (10 MHz mode: 156.25 / 6.4) | 0.8 µs | 16.6–17.8 (HT20) | CSMA PPDUs, RFUAV 21.5 ms pattern | – | 2412–2462 / 5 MHz; 5745–5825 / 20 MHz | [D][M-3p] |
| Hubsan Zino Pro | 312.5 / 3.2 | 0.8 µs | 16.6 (11a) | CSMA | – | 5.8 | [D] |
| Skydio X10 SL | 312.5 or 78.125 [U] | ? | 20–80 [U] | ? | ? | 2.4, 5150–5850 | [U] |
| Doodle Labs | BW/64-scaled 802.11 [U] | 1/4 | 3 / 5 / 10 / 20 / 40 | CSMA / TDMA | – | 0.9–6 GHz | [D][U] |
| Microhard pMDDL | 802.11n at 11 MHz clock [M-lib] | 1/4 | ~4 / 8 (+ wider) | ? | – | 2.4 / 5.8 / 1.6–2.5 | [M-lib][D] |

---------------------------------------------------------------------------------------------------------------------
## 4. Separating makes that share a numerology
**15 kHz LTE-like links (DJI O1/O2/O3/O4+, Herelink, Autel):**

| Feature | DJI O2 / O3 / O4+ | Herelink | Autel SkyLink |
|---|---|---|---|
| Sync | ZC length 601 per slot / dual-comb (O3); O4+ ZC-1201 root 232 | **LTE PSS (roots 25 / 29 / 34) + SSS** at sym 6/5 of subframes 0/5 | **unknown**: test for LTE PSS / SSS first (an LTE-derived baseband would keep them), then the sync.py ZC root search |
| DroneID burst | yes: 9 / 8-symbol 15 kHz bursts every ~640 ms on 15 MHz-step centres | no | no (Autel sends ASTM Remote ID instead) |
| Bands | 2.4 / 5.1 / 5.8 | 2.4 only | 2.4 / 5.8 (+900 FCC, +5.2 Max) |
| Widths | 10 / 20 / 40 (60 O4) | 18 / 9 | **9 / 13.5 / 18** (13.5 = LTE 15 MHz is unique) |
| Uplink | O2 1.1 MHz × 0.51 ms; O3 3.5–4.8 MHz; O4+ 4.39 MHz × 0.80 / 5 ms | 2.96 MHz × 0.52 / 5.16 | **1.2 MHz × 0.8 ms** |
| Raster | x.5 MHz | ? | x.5 MHz in 2.4 GHz (2403.5 + n) |

Decision order: LTE PSS → Herelink. DroneID or a known ZC root → DJI. A 13.5 MHz width or a 1.2 MHz × 0.8 ms uplink
→ "Autel SkyLink-like". Otherwise "15 kHz link, make unresolved {DJI O2, Autel}". Remote ID overrides all of these
when present.

**10.94 kHz (802.16e-like):** Walksnail (7.163 ms frame, 20 MHz, raceband channels), other AR8030 FPV (37 MHz
raster, 5340–5620 / 40 MHz), Lightbridge 2 (2.4 GHz, ~9.4 MHz), and possibly Hubsan / FIMI / Potensic (2.4 or
5.8, 10 / 20 MHz). Without labelled captures the band is the only separator: 2.4 GHz only → FIMI X8SE / Potensic
Atom / LB2; 5.8 GHz consumer camera drone → Hubsan [U]. The S3 fixed-symbol pattern (two comb-2 symbols per frame on
Walksnail) is the candidate per-make fingerprint.

**Hop-only RC / uplink links at 2.4 GHz (Skydroid, SIYI E, Herelink, DJI):** the triple (width, on, period) separates
every measured model. The closest pairs are Skydroid H12 vs T10 (6.06 vs 5.27 MHz is within 15 %; on 0.25 vs 0.27 ms;
period 2.97 vs 2.91 ms) and MK15E vs Herelink (period 4.985 vs 5.16 ms, but on 1.55 vs 0.52 ms). Splitting H12 from
T10 needs a ≤ 10 % width tolerance or the pattern period (14.38 vs 14.72 ms: only 2.3 % apart, so not usable).
Label it "Skydroid H12 / T10-like" unless the width is clearly closer to one of them.

---------------------------------------------------------------------------------------------------------------------
## 5. Rows ready to add to the library catalogs (documented or measured only)
`digital_vtx/catalog.py` `HOP_MODELS` (model, brand, bw MHz, on ms, period ms or None), all [M-3p], one unit each:
```
("Autel EVO II Pro / EVO Lite (SkyLink)", "Autel", 1.2, 0.8, None),        # MDPI Appl. Sci. 16(1):499 [9]
("YunZhuo (Skydroid) H16", "Skydroid", 10.05, 1.05, 5.09),                  # RFUAV [16]
("YunZhuo (Skydroid) H30", "Skydroid", 4.5, 1.36, 5.0),                     # RFUAV [16]
("YunZhuo (Skydroid) H12 (alt. recording)", "Skydroid", 4.68, 2.58, 3.0),   # RFUAV [16]; differs from "Skydroid H12"
("Parrot (model unresolved; Wi-Fi HT20 bursts)", "Parrot", 18.36, 0.8, 21.5)  # RFUAV [16]; only if the Wi-Fi path does not already claim it
```
Renames (evidence §2.2): "Siyi MK15" → "SIYI MK15E-like (2.4 GHz)", "Siyi MK32" → "SIYI MK32E-like (2.4 GHz)".
Optional new field: hop **pattern period** (FHSPP) for H12 14.381, T10 14.722, Herelink 10.09, H16 10.19, FT24
50.05 ms. Use it only as supporting evidence (§4: H12 / T10 are too close).

Numerology / video catalog row (new), one per make, label "-like":
```
Autel SkyLink-like: SCS 15 kHz; used sc {600, 900, 1200} -> {9.0, 13.5, 18.0} MHz [M-3p]; bands 2.4 / 5.8 (900, 5.2);
  2.4 GHz centres 2403.5 + n MHz (1 MHz raster) [D]; uplink 72-sc 1.08 MHz bursts ~0.8 ms [M-3p]; CP / frame unknown
```
Band-only hints (evidence only, no label): SIYI 5 GHz = 5100–5825 MHz; Skydroid T12 / T10 / H12 = 2.40–2.48 GHz;
Parrot ANAFI Ai Wi-Fi channels 2412–2462 / 5 MHz and 5745–5825 / 20 MHz.
Not ready (no measurement): Skydroid T12 / H12 video numerology, SIYI 5 GHz PHY, FIMI, Hubsan SyncLeas, Potensic
PixSync, Skydio SL, XAG, ideaForge IF5064.

---------------------------------------------------------------------------------------------------------------------
## 6. Bench capture plan (Pluto, `capture_testdata.py` → `testdata/live/<NAME>`)
For every unit record: make, model, hardware revision, **firmware of the aircraft and the controller**, link mode
shown in the app (band, channel, bandwidth, "auto"), video resolution / bitrate, distance, both powered vs flying,
Remote ID serial (decoded by the library), and the controller's own TX (pair alone, aircraft off). Measure the ppm
against LTE PSS (`--ppm`). Capture types:
**A** = 2^21 at 61.44 MS/s × 30 repeats (34 ms blocks: numerology, CP, sync, frame).
**B** = the longest gap-free stream the Pluto sustains (check sample counters), ≥ 0.5 s at 15.36–30.72 MS/s on the
video centre (frame counters, TDD, the S3 fixed-symbol cycle).
**C** = a 2.4 GHz uplink hop map: 2 LOs (2420 / 2460 MHz) × A, aircraft and controller both on (hop width, on,
period, pattern, channel set).

| Make / unit | Centre(s) | Captures | Ground truth / questions answered |
|---|---|---|---|
| **Skydroid T12** (+ air unit; borrow from an Indian agri operator) | 2420, 2460 (whole 2.40–2.48 band in 2 LOs) | A, B, C | video numerology (SCS, CP, BW), TDD frame, uplink hops; T12 vs H12 / T10 separation; testdata `LIVE_SKYDROID_T12_2440MHz` |
| Skydroid T10, H12 | same | A, C | confirm the RFUAV hops (6.06 / 5.27 MHz); video PHY |
| Skydroid H16 (5 GHz mode) | 5210 | A, B | 20 MHz video PHY at 5180–5240; 10 MHz uplink hops |
| SIYI MK15 / HM30 (5 GHz) | scan 5100–5825 in 61.44 MHz steps, then dwell | A, B | channel width / raster, PHY class (10.94 / 15 kHz / Wi-Fi), whether the uplink hops; MK15E at 2440 for the RFUAV link |
| Autel EVO II v3 / Lite / Nano | 2440.5 (10 / 20 MHz modes), 5788 | A, B, C | CP, frame, sync (test LTE PSS / SSS, ZC roots), the 13.5 MHz mode, uplink 1.08 MHz hop raster (1 MHz?), Remote ID 1748… serial |
| FIMI X8SE 2022 V2 | 2420, 2460 | A, B | 10.94 kHz or not; frame; uplink |
| Potensic Atom / Atom 2 | 2420, 2460 | A, B | same as FIMI; Remote ID 1910… |
| Hubsan Zino Mini Pro | 5770, 5805 | A, B | SyncLeas numerology; compare with Walksnail (S3 comb-2 pair) |
| Parrot ANAFI / Ai | 5785, 2437 | A | HT20 / 10 MHz mode, STBC, OUI, SSID |
| Holy Stone / SJRC (Wi-Fi) | 2437, 5745–5825 | A | 802.11 + SSID + OUI; the RC (XN297-class) at 2440 |
| Herelink 2.0 | 2440 | A, C | is the PHY unchanged from v1.1? (PSS roots, 18 / 9 MHz) |
| Microhard / Doodle Labs (if available) | 2440 / 2310 (Mesh Rider 2.3 GHz) | A | clock-scaled 802.11 at 3 / 5 / 10 MHz |

Do not record the US-only modes (Autel 900 MHz, Skydio MH 2040–2110 MHz) in India without a test licence.

---------------------------------------------------------------------------------------------------------------------
## 7. Open questions
1. FCC PDFs (blocked here): Autel `2AGNTMDC240958A` test parts 1–7 (OBW per mode, the 5.8 GHz and 900 MHz channel
   tables, FHSS or DTS), `2AGNTEF62` 1.4M appendices; Skydroid `2ATGZQZYZH12` / `…T12` / `…R12` DSS reports (hop
   channels, dwell, OBW); SIYI `2AZBB-HM30` (channel list and OBW); Skydio `2ATQRSDRC2V1`. Open these in a browser and
   copy the OBW and channel tables here.
2. Autel: is the downlink a true LTE frame (PSS / SSS, 10 ms) or LTE numerology with a proprietary sync? The CP and
   TDD period are unknown, and so is whether the 1.2 MHz bursts hop on the 1 MHz raster.
3. Does the Autel EVO Nano / Lite use Artosyn (Autel is a named customer) while EVO II uses another chip? Their 13.6
   and 9 MHz widths fit LTE better than AR8030 gears.
4. Skydroid H12: which RFUAV row is the air unit and which is the RC (0.25 ms vs 2.58 ms bursts)?
5. Skydroid T12 (the dominant Indian C2 link): no third-party measurement at all.
6. SIYI 5 GHz link: channel width, raster ("≤ 5 non-interfering channels" over 725 MHz?), PHY class; MK15E vs MK15 PHY.
7. FIMI RokLink, Hubsan SyncLeas, Potensic PixSync: Artosyn 10.94 kHz or not? Which AR80xx generation?
8. Skydio SL: an 802.11ac/ax chipset (decodable with the Wi-Fi path) or a proprietary OFDM?
9. XAG: is the aircraft–RC link a proprietary OFDM, Wi-Fi, or mostly 4G?
10. ideaForge IF5064: the PHY of an in-house 2.4 GHz link with a directional ground antenna. WPC ETA-SD-20190804105
    may name the module.
11. Mesh Rider at 3 MHz: is it 802.11 clocked at 3 / 20 (46.9 kHz SCS), or a different FFT?

---------------------------------------------------------------------------------------------------------------------
## 8. Datasets with non-DJI RF (for validation)
- **RFUAV** (2025, 100 MS/s, 37 drones / RCs incl. Autel Nano, Herelink, Parrot, SIYI ×3, Skydroid ×2, YunZhuo ×3)
  [16]. The only public set with non-DJI hop timing. Its MF column is undefined, and "FHSDC" is a period, not a
  duty cycle.
- **MDPI Appl. Sci. 16(1):499** (2026): bandwidth-duration statistics, incl. Autel EVO II Pro / Lite / Nano and DJI
  [9].
- **DroneRFa** (Yu et al. 2024, 100 MS/s, 24 Chinese UAV / RC types, 2.4 / 5.8) [43]; the model list was not
  retrieved. **Multi-scenario UAV RF** (arXiv 2603.00106): DJI only [44].
- Earlier sets: DroneRF (Al-Sa'd 2019: Bebop, AR Drone, Phantom 3), DroneDetect (Swinney 2021: Parrot Disco + DJI),
  CardRF / Medaiyese (controllers + DJI) [U: from memory, not re-checked]. These hold no Autel / Skydroid / SIYI timing.

---------------------------------------------------------------------------------------------------------------------
## References
1. Eduquis PAWAN DGCA TC T0923000000V: https://eduquis.in/wp-content/uploads/2024/08/TC_T0923000000V.pdf
2. Nextleap Leap A10 TC T0524000001P: https://nextleap-aeronautics.com/wp-content/uploads/2026/01/TYPE_CERTIFICATE_T0524000001P.pdf
3. DR MGR NAI Agro Drone TC T0125000002N: https://drmgrnai.com/wp-content/uploads/2025/05/TYPE_CERTIFICATE_T0125000002N.pdf
4. Marut AG365 TC (search extract; link now 404): https://marutdrones.com/wp-content/uploads/2023/12/TC-Final-Marut-Dronetech-AG-365.pdf
5. Multiplex MD-10H TC: https://multiplexdrone.com/wp-content/uploads/2025/01/Type_Certificate_MD10HV1-1.pdf
6. Ved Prabha Kisan Drone V10 TC: https://vaimanikaaerospace.com/wp-content/uploads/2026/04/TYPE_CERTIFICATE-VA.pdf
7. Garuda GA-AD-M TC: https://www.kisaantrade.com/public/uploads/all/xblWdt4yllU1wQ8rT3BgcZVwoVGtwsUeERSUFPNr.pdf
8. ideaForge Q6 V2 TC T08240000026: https://ideaforgetech.com/uploads/Other/Q6V2TYPE_CERTIFICATE_T08240000026.pdf
9. "UAV Classification Based on Statistics of RF Transmissions", Appl. Sci. 16(1):499 (2026): https://www.mdpi.com/2076-3417/16/1/499 (values from abstract / search extracts; full tables not read)
10. Autel EVO II V3 FCC 2AGNTMDC240958A: https://fccid.io/2AGNTMDC240958A ; EVO II 2AGNTMCA2458A: https://fccid.io/2AGNTMCA2458A ; Smart Controller SE V2: https://fccid.io/2AGNTEF62
11. Autel test report (1.4 / 10 / 20 MHz channel tables; search extract): https://fccid.io/m/63f09b61ab81d69bdf517c6cf7aca08842cb7cc2e06979898f7f420b41cc09c8.pdf
12. Autel grant 2AGNTDFMS2TBG (904–926 / 2403.5–2475.5 / 5728–5847): https://fcc.report/FCC-ID/2AGNTDFMS2TBG
13. Artosyn CTO interview, EET-China 2023 ("无人机图传芯片第一"): https://www.eet-china.com/mp/a220381.html (also https://news.qq.com/rain/a/20230518A06Z2200)
14. henkwiedig/ar8030-transport: https://github.com/henkwiedig/ar8030-transport
15. v0l/waveshark issue #228 (AR8030 10 MHz profile): https://github.com/v0l/waveshark/issues/228 (= 02-[22])
16. RFUAV, Appendix C: https://arxiv.org/html/2503.09033v1 (= 02-[9])
17. SIYI HM30 ArduPilot thread: https://discuss.ardupilot.org/t/30km-1080p-60fps-150ms-siyi-hm30-full-hd-digital-video-link-telemetry-radio-system/75189 ; FCC https://fcc.report/FCC-ID/2AZBB-HM30
18. SIYI MK32 thread (MK15E / MK32E 2.4 GHz only): https://discuss.ardupilot.org/t/siyi-mk32-enterprise-ground-station-7-display-15km-range-4g-64g-android-dual-operator-abundant-interface/92844
19. Autel EVO II V3 / RTK V3 manuals: https://www.autelrobotics.com/wp-content/uploads/2024/08/EN_EVO-II-Enterprise-V3-Aircraft-User-Manual_V2.0.3.pdf
20. EVO Max 4T brochure: https://frontierprecision.com/wp-content/uploads/EVO-Max-4T_Brochure.pdf
21. SIYI HM30 specs / FAQ: https://siyi.biz/en/product/image-digital-link/hm30/spec/ , https://siyi.biz/en/product/image-digital-link/hm30/faq/
22. SIYI MK15 user manual v1.1: https://cdn.shopify.com/s/files/1/0604/5905/7341/files/MK15_User_Manual_en_v1.1.pdf
23. Skydroid FCC IDs: https://fccid.io/2ATGZQZYZH12 , https://fccid.io/2ATGZQZYZR12 , https://fccid.io/2ATGZQZYZT12
24. Skydroid H12 manual: https://cdn.shopify.com/s/files/1/0604/5905/7341/files/H12_user_manual.pdf ; H16: https://www.viewprouav.com/uploads/Skydroid-H16-UM.pdf , https://manual.cuav.net/h16/H16-users-manual.pdf
25. FIMI X8SE 2022: https://www.maisondudrone.com/en/fimi-x8-se-2022-our-complete-test/ , https://www.firstquadcopter.com/news/fimi-x8-se-2022/
26. Hubsan Zino Pro FCC 2AN75-ZINOPRORX: https://fcc.report/FCC-ID/2AN75-ZINOPRORX/4530556.pdf
27. Zino Mini Pro: https://dronedj.com/2021/07/23/zino-mini-pro-fcc-launch/ , https://www.firstquadcopter.com/news/hubsan-zino-mini-pro-drone/
28. Potensic Atom specs: https://potensic.com/atom-specs.html ; Atom 2 FAQ: https://www.potensic.com/atom-2-faq.html
29. Parrot ANAFI specs: https://www.parrot.com/en/drones/anafi/technical-specifications
30. Parrot ANAFI Ai connectivity: https://www.parrot.com/en/drones/anafi-ai/technical-documentation/connectivity
31. Skydio X10 / X10D specs: https://www.skydio.com/x10/technical-specs , https://www.skydio.com/x10d/technical-specs
32. Skydio Connect SL post-incident review (80 MHz): https://www.skydio.com/ja-jp/blog/post-incident-review-on-connect-sl-recent-performance-regressions
33. Skydio X10D Control and Telemetry ICD (Microhard): https://support.skydio.com/hc/en-us/articles/31073327882907-X10D-Control-and-Telemetry-ICD
34. Skydio 2 FCC test report: https://fcc.report/FCC-ID/2ATQRSDRC2V1/4631274.pdf
35. Herelink 2.0 (Lumenier): https://www.lumenier.com/products/cubepilot-herelink-2-4ghz-long-range-hd-video-transmission-system-v1-1
36. Doodle Labs Mesh Rider technology: https://doodlelabs.com/blog/mesh-rider-technology-introduction/
37. Doodle Labs RM-2450 datasheet: https://www.mouser.com/datasheet/2/895/Doodle_Labs_Smart_Radio_RM2450_Datasheet-1571275.pdf
38. Microhard pMDDL2450 brochure: https://www.microhardcorp.com/brochures/pMDDL2450.Brochure.Rev.1.3.0.pdf (= 02-[38])
39. XAG ARC3 Pro FCC manual: https://fcc.report/FCC-ID/2A46G-M3ARC3AH/6670917.pdf ; ACS2: https://www.manualslib.com/manual/2536977/Xag-Acs2.html
40. ideaForge SWITCH: https://volatusdrones.com/products/ideaforge-switch-uav
41. Thanos SYENA-H10i TC (search extract; PDF 404): https://thanos.in/THANOS%20-%20Type%20Certificate%20-%20SYENA-H10i%20-%20Signed.pdf
42. Dhaksha DH-Q4 TC: https://www.teamdhaksha.com/wp-content/uploads/2023/04/TC-DH-Q4-UAS-Model-of-Dhaksha-Unmanned-Systems-Pvt-Ltd.pdf
43. DroneRFa (Chinese): https://studylib.net/doc/27642549/ ; 100 MS/s per https://arxiv.org/pdf/2504.02844
44. Multi-scenario UAV RF dataset: https://arxiv.org/html/2603.00106
