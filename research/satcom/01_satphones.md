# Satellite phones and handheld satcom: detection reference (research 2026-11-27)

**Goal:** flag the presence of satellite phones and handheld or portable satcom terminals in India from Pluto IQ blocks
(70 MHz–6 GHz, 2–20 MSps, ~34 ms to seconds). Where the PHY is publicly specified, the aim is to decode sync and burst
headers (unique words, training sequences, burst type, uplink vs downlink). Decoding subscriber identities or traffic
is out of scope (`research/signal_gaps/PLAN.md` S1/S2 are on hold for that reason).

**Evidence tags:** **[D]** documented (ETSI/ITU spec, operator or regulatory text); **[M-3p]** measured or
reverse-engineered by a third party (open-source decoder, paper); **[M-lib]** measured by this library or its bench;
**[U]** unverified, or the researcher's inference or estimate. "?" means unknown.

**Relation to `research/signal_gaps/01_satellite.md` ([0]):** that file already covers Iridium burst/FEC/IRA/IBC layouts,
Inmarsat-C and Globalstar SPOT in depth. This file adds or corrects the following:
- the exact **GMR-1 FCCH chirp** formula, which [0] lists as unconfirmed;
- the GMR-1 unique words;
- the **GMR-2 PHY**: a GSM-derived 200 kHz forward link and a 50 kHz GMSK return link, with training sequences identical to GSM;
- the **BGAN bearer table** from ETSI TS 102 744;
- the **osmo-gmr licence is AGPL-3**, not "GPL" as [0] says;
- the link budgets, a feasibility ranking and the bench capture plan.

## 0. Context: India, satellites overhead, Pluto at L-band

| Item | Fact | Tag | Src |
|---|---|---|---|
| Legal status | A satellite phone needs a DoT/GMPCS authorisation (now under the Telecommunications Act 2023). Embassy advisories name **"Thuraya or Iridium"** handsets as prohibited for visitors; they are seized and the holder can be prosecuted | [D] | [20][21] |
| Legal service | **BSNL GSPS = Inmarsat IsatPhone 2** via the BSNL/Inmarsat gateway in Ghaziabad (2017), relaunched 2026. So an Inmarsat handset uplink is *possibly lawful*; Thuraya/Iridium/Globalstar handsets are not | [D] | [22][23] |
| Thuraya over India | Thuraya-2/-4 at 44°E serve Middle East/Africa/Central Asia. Thuraya-3 (98.5°E, South/East Asia) **failed in April 2024**. India sits at the edge of the 44°E coverage (elevation from central India ~35–45°) | [D] / [U] | [24] |
| Inmarsat over India | I-4 MEAS region (64°E, high elevation over India) [U]; Alphasat 25°E is lower | [U] | – |
| Iridium | 66 LEO satellites, 780 km, global, always present. **Ring alerts arrive everywhere about every 4.32 s per beam**, whatever the local regulations | [D] / [M-3p] | [3][4] |
| Globalstar | No Indian gateway, and the bent-pipe design needs a gateway in view, so no duplex service over most of India. Globalstar applied for GMPCS in 2024–26 | [D] / [U] | [25] |
| Pluto self-spurs in L-band | 61.44 × 25 = **1536.00** MHz and × 27 = **1658.88** MHz; 33.333 × 46 = 1533.33 MHz and × 49 = **1633.33** MHz; 27.008 MHz comb × 57–60 (1539.46 … **1620.48** MHz, measured as a false "Iridium-like" burst); 40 × 40 = 1600 MHz | [M-lib] | README |
| Pluto TCXO | +7.4 to +10 ppm, which is **+11 to +16 kHz at 1.55–1.65 GHz**. That is half a GMR-1 channel (31.25 kHz) and a third of an Iridium channel (41.667 kHz). The channel ARFCN must come from a ppm-calibrated frequency | [M-lib] | CLAUDE.md |
| Front end | 1525–1660 MHz is not in the clipping list. The 1.8–2.6 GHz harmonic-image problem maps to 330–830 MHz, not to L-band. GNSS L1 at 1575.42 MHz sits between the MSS downlink and uplink bands | [M-lib] | README |

**Key principle.** A **downlink** only says that a network covers the area. Iridium, Inmarsat and (weakly) Thuraya
downlinks are expected everywhere in India and are **not evidence of a phone**. Evidence of a phone nearby is:
- an **uplink burst** (handset → satellite);
- or a dedicated downlink carrier that comes up together with an uplink.

Every detector must therefore separate uplink from downlink. In the MSS bands the frequency already does this, except
for Iridium, where the unique word does.

## 1. Thuraya: GMR-1 (ETSI TS 101 376, Release 1) and GMR-1 3G (Release 3)

| Parameter | Value | Tag | Src |
|---|---|---|---|
| Bands | MES Rx **1525.0–1559.0** MHz, MES Tx **1626.5–1660.5** MHz (duplex spacing 101.5 MHz) | [D] | [1] 05.005 §4 |
| Raster | **1087 paired carriers at 31.25 kHz.** Rx: `1525000 + 31.25·N` kHz; Tx: `1626500 + 31.25·N` kHz, 1 ≤ N ≤ 1087 | [D] | [1] 05.005 Table 4.1 |
| Symbol rate | **23.4 ksym/s** for all bursts except BACH (300 sym/s). GMR-1 3G packet bursts: 23.4 × m ksym/s, m = 1, 2, 4, 5 (and 10), so carriers are 31.25 × m kHz wide | [D] | [2] §4.2, [3] §4.5.1 |
| Modulation | Normal bursts **π/4-CQPSK** (coherent, symbol × e^{jkπ/4}); FACCH/SDCCH π/4-CBPSK; DKAB π/4-DBIT/SK; BACH 6-PSK. GMR-1 3G adds π/2-CBPSK, 16-APSK and 32-APSK. **RRC roll-off 0.35** | [D] | [2] §5, [3] §5.3 |
| Frame | **TDMA frame 40 ms = 24 slots of 5/3 ms (39 symbols, 78 bits)**; multiframe 16 frames (640 ms); superframe 64 frames (2.56 s); hyperframe 313,344 frames | [D] | [4] §6.3 |
| Guard | 5 half-symbols (2.5 symbols, 107 µs) before and after the useful part of every burst | [D] | [4] §7.2.3 |
| Burst lengths | 2, 3, 6, 8 or 9 slots: DC2 3.3 ms, NT3/FCCH/CICH 5 ms, BCCH/DC6/NT6 10 ms, NT9/RACH 15 ms | [D] | [4] §7.2.2 |
| **FCCH** (downlink only) | **Real dual chirp over 3 slots (117 T = 5 ms):** `x(t) = p(t)·e^{jφ0}·2cos(0.64π(t − 58.5T)²/(117T²))`, sweeping **−7.488 … +7.488 kHz** (both directions at once, because it is a real cosine). Sent **8 times per 64-frame SI cycle: once every 8 frames = 320 ms**, in slots 0–2, followed by CICH (no transmission) in slots 3–5 | [D] | [2] §8.1, [4] §8.6.1.1 |
| FCCH3 (GMR-1 3G) | L-band: the same chirp over **12 slots (468 T = 20 ms)**, `cos(0.64π(t − 234T)²/(468T²))`, ±7.488 kHz | [D] | [3] §8.2.1 |
| Unique words (bits, 2 per π/4-CQPSK symbol) | NT3 speech `00 10 10 01 11 10` (bits 57–68); DC2 `00 01 11 10 00 10 00`; BCCH 34-bit extended UW `00 11 11 00 00 00 11 00 11 11 11 11 11 00 11 11 00`, split 22 + 6 + 6 at bits 57/239/395; FACCH3 (CBPSK) `10101010` or `11001001` | [D] | [4] §7.4 |
| RACH (uplink) | 9 slots (15 ms). Two 34-bit UWs, four 64-bit CW blocks ("coded as all 1"), the rest encoded data | [D] | [4] Table 7.17 |
| Handset EIRP | Class 1 handheld **5–7 dBW** average (PAS 0 dB); terminal side `Tx = EIRP − PAS` | [D] | [1] 05.005 Table 6.2 |

**Handset uplink vs downlink:**
- **Uplink** (1626.5–1660.5 MHz) during a call: one NT3 burst (5 ms, π/4-CQPSK, 31.25 kHz) every 40 ms, a **12.5 %
  duty cycle**, at 3–5 W EIRP. Call set-up starts with a 15 ms RACH. GmPRS/Thuraya IP data uses wider PNB bursts
  (62.5–156 kHz) [D/U].
- **Downlink:** the BCCH carrier is a continuous TDMA stream with the FCCH chirp every 320 ms. Traffic carriers are
  bursty per slot.

**Expected power:**
- **Downlink:** about −115 to −130 dBm per carrier into a 0 dBi antenna. This is an estimate from a GEO path loss of
  ~188 dB at 1.54 GHz and a 30–40 dBW per-carrier spot-beam EIRP [U]. The −125 dBm noise in 31.25 kHz plus the
  Pluto NF gives an SNR of about 0–10 dB. **An LNA is needed**, and India is at the beam edge [U].
- **Uplink:** 37 dBm EIRP − 96.7 dB (1 km, 1.64 GHz) = **−60 dBm at 1 km line of sight**, and about −80 dBm at
  10 km [U, free space].

**Cheapest robust feature:**
- **Downlink: FCCH dechirp.** Multiply by the conjugate up-chirp (or the down-chirp). The burst collapses into a tone
  whose offset gives the CFO, and its bandwidth (15 kHz in 5 ms) separates it from everything else in L-band. A 34 ms
  block catches an FCCH with probability ≈ 34/320 ≈ 10 %; a 330 ms block always catches one.
- **Uplink:** 5 ms bursts at a 40 ms period on the 31.25 kHz raster, with a 23.4 kHz symbol line (|x|² or the
  cyclic feature at 23.4 kHz) plus the 8th-power line of π/4-CQPSK. A 34 ms block holds 0–1 NT3 bursts, so ≥ 120 ms
  is needed to measure the 40 ms period. The confirm step is correlation with the 12-bit NT3 UW (6 symbols, weak on
  its own) and the RACH 34-bit UW.

## 2. Iridium (legacy voice/SBD, Certus, GO!)

| Parameter | Value | Tag | Src |
|---|---|---|---|
| Band | **1616.0–1626.5 MHz, uplink and downlink in the same band** (TDD inside a TDMA frame) | [D] | [5][6] |
| Raster | 41.667 kHz; duplex channel n = 1..240 at `1616 + 0.0208333·(2n − 1)` MHz. Simplex 1626.0–1626.5 MHz: 12 channels, **ring alert = ch 7, 1626.270833 MHz**; messaging on 1626.4375, .395833, .145833 and .104167 MHz | [D] / [M-3p] | [6] |
| Modulation | DE-QPSK, **25 ksym/s**, RRC α ≈ 0.4 (gr-iridium), occupied bandwidth 31.5 kHz | [M-3p] | [6][7] |
| Frame | **90 ms = 2250 symbols:** a simplex/ring/paging slot (**20.48 ms** per US5603079; 20.32 ms in other sources [U]), then 4 uplink and 4 downlink slots of **8.28 ms**; the remaining ~3.3 ms is guard time [U split] | [D] / [U] | [8][4 of 0] |
| Preamble | **16 symbols** (duplex), **64 symbols** (simplex/broadcast). Downlink: constant phase, a pure tone for 0.64 / 2.56 ms. Uplink: alternating, giving tones at ±12.5 kHz per [0] | [M-3p] | [7] `iridium.h` |
| Unique word | 12 symbols. **DL `0 2 2 2 2 0 0 0 2 0 0 2`, UL `2 2 0 0 0 2 0 0 2 0 2 2`** (0/2 only, so BPSK-like). Iridium-NEXT variants are listed in [0] | [M-3p] | [7] |
| Frame lengths | duplex 131–191 symbols; simplex 80–444 symbols | [M-3p] | [7] |
| Doppler | up to about ±37.5 kHz, 0 to a few hundred Hz/s [U] | [U] | [0] |
| Downlink level | **ring alerts ≈ −120 dBm** at the ground (0 dBi) | [M-3p] | [9] |
| Handset | 9555/9575: ~0.6 W average, a few W peak burst EIRP [U]. Uplink at 1 km ≈ −65 dBm [U] | [U] | – |
| **Certus / NEXT** | The same 1616–1626.5 MHz band and the same 90 ms TDMA structure. NEXT/Certus channels are **41–200 kHz wide**. Certus 100 (22/88 kbps; GO! exec, 9770), Certus 700 (up to 704 kbps down). Modulation orders and pilot structures are not public [U] | [M-3p] / [U] | [9][26] |
| Iridium GO! (original) | legacy 2.4 kbps circuit data, so legacy bursts as above [U] | [U] | – |

**Cheapest robust feature:**
- **Pre-filter:** a burst of 8.28 ms or less in 1616–1626.5 MHz whose first 0.64/2.56 ms is a **pure tone** (the FFT
  peak dominates), followed by DQPSK at 25 kBd. The tone also gives the CFO/Doppler for free.
- **Label:** a 12-symbol UW correlation after differential detection at that CFO. It also tells **UL (handset) from DL**.
- **Existing library rule:** `classify/rules.r_iridium` labels "Iridium-like" only with a PSK signature (the
  bench-found 1620.48 MHz comb line must not pass). Adding the tone-preamble + UW test lifts this to a confident label
  and a direction.
- **Coverage per block:** a 34 ms block at fs ≥ 12 MSps covers the whole band and contains about 0.4 of a frame,
  which is many downlink bursts in practice.
- **Certus:** wider (41–200 kHz) bursts aligned to the same 90 ms frame with no legacy UW. Treat as "Iridium
  Certus-like" from bandwidth and frame timing only.

## 3. Inmarsat IsatPhone 2 / GSPS: GMR-2 (ETSI TS 101 377) / "GMR-2+"

IsatPhone Pro is confirmed to implement GMR-2 (the A5-GMR-2 cipher was reverse-engineered from it [10]). IsatPhone 2
uses Inmarsat's "GMR-2+" on Inmarsat-4. **Whether its PHY equals ETSI GMR-2 V1.1.1 is [U].** The table gives the
ETSI GMR-2 values.

| Parameter | Value | Tag | Src |
|---|---|---|---|
| Bands | forward (sat → MES) 1525–1559 MHz; return 1626.5–1660.5 MHz | [D] | [11] 05.005 |
| Raster | **Forward 200 kHz:** `FdL = 1525.1 + 0.2·n` MHz (n 0–169), or the +75 kHz offset plan. **Return 50 kHz:** `fuL = FdL + 101.425 + (TN mod 4)·0.05` MHz, i.e. four 50 kHz return carriers per 200 kHz channel | [D] | [11] |
| Forward PHY | **270.833 kbit/s** ("filtered OQPSK, pre-coded for a GMSK-type demodulator"): GSM numerology. **8 slots × 577 µs = 4.615 ms frame**, 156.25 bits per slot | [D] | [12] 05.004, [13] 05.002 §6.3 |
| Return PHY (handset) | **GMSK BT 0.3 at 1625/24 = 67.708 kbit/s** on a 50 kHz carrier. A **slot is 2.31 ms** (156.25 bits at 14.77 µs) and each carrier's frame is 2 slots = 4.615 ms | [D] | [12][13] |
| Training (normal burst) | 22 bits at BN 63–84, chosen by BCCC 0–7. **TSC0 = `1001011100001000100101`, the central 22 bits of GSM TSC0** (verified by string comparison) | [D] / [M-lib] | [13] Table 7.2.3 |
| Sync burst (S-SCH) | 64-bit extended training sequence `1011100101100010000001000000111100101101010001010111011000011011`: **identical to the GSM SCH sequence** in `receivers/gsm/sch.py` (verified) | [D] / [M-lib] | [13] Table 7.2.5 |
| EIRP | MES max **5 dBW** (+1.5/−0 dB); satellite nominal L-band burst EIRP **50.7 dBW** per forward carrier (ACeS figure; I-4 is [U]) | [D] | [11] §6 |

**Uplink vs downlink.** The handset sends a narrow 50 kHz GMSK burst of 2.31 ms every 4.615 ms on one TN. That is
very distinctive: GSM-like modulation, but 1/4 of the GSM bit rate and in 1626.5–1660.5 MHz. The downlink is a
200 kHz GSM-like carrier in 1525–1559 MHz.

**Expected power:** downlink ≈ 50.7 dBW − 188 dB ≈ **−107 dBm** per 200 kHz carrier on the ACeS design, with
SNR ≈ 10 dB. The I-4 value is [U]. Uplink at 1 km ≈ −62 dBm.

**Cheapest robust feature:**
- **Downlink:** the library's **GSM SCH correlator (64-bit sequence) and FCCH tone detector run unchanged** at
  1525–1559 MHz, as long as the band gate allows it. A hit there is "GMR-2 (Inmarsat GSPS)-like", **not GSM**. The
  band gate must stop this from being labelled as a GSM cell.
- **Uplink:** GMSK at 67.7 kbit/s in 50 kHz, 2.31 ms bursts with a 4.615 ms period, correlated against the 8 22-bit TSCs.

## 4. Inmarsat BGAN, BGAN M2M, Explorer terminals (ETSI TS 102 744 "Family SL" = IAI-2)

| Parameter | Value | Tag | Src |
|---|---|---|---|
| Bands | forward 1518–1559 MHz (including the extended band); return 1626.5–1660.5 MHz | [D] | [14] §5.1, §6.1 |
| Raster | 200 kHz sub-bands with a +100 kHz default offset; **carrier centres on a 1.25 kHz grid** | [D] | [14] |
| Forward | **80 ms frames**, symbol rates **8.4 / 33.6 / 84.0 / 151.2 / 168.0 kBd** (multiples of 33.6 kBd). QPSK, 16/32/64-QAM, turbo FEC. RRC **α = 0.25** (0.13 for FR80T2.5/T5). Bandwidths 10.5 / 42 / 94.9 / 189 kHz. The workhorse is F80T4.5X-8B: 151.2 kBd 16-QAM, 189 kHz | [D] | [14] Table 5.1, §5.2.3 |
| Forward UW | 40-bit UWs, one per coding level (L8…H6, Figure 5.15), distributed through the 80 ms frame, not scrambled or coded | [D] | [14] §5.3.4 |
| Return (terminal) | **Bursts in 5, 20 or 80 ms slots** at 16.8 / 33.6 / 67.2 / 151.2 kBd, π/4-QPSK or 16-QAM, **21 / 42 / 84 / 189 kHz** wide. There is also a continuous 80 ms mode (up to 64-QAM). A distributed UW identifies the bearer | [D] | [14] Table 6.1/6.2, §6.3.4 |
| Terminal EIRP | Class 1 ≈ 20 dBW, class 2 ≈ 15 dBW, class 3 (Explorer 300/500/510, M2M) ≈ 10 dBW [U]. These are directional patches aimed at the satellite, so a ground observer sees side lobes 10–25 dB lower [U] | [U] | – |

**Cheapest robust feature:**
- The symbol rate is a multiple of **33.6 kBd** (cyclic feature) with an RRC 0.25 spectrum.
- Downlink: continuous 189 kHz carriers.
- Uplink: bursts that are **exactly 5, 20 or 80 ms long**, in 1626.5–1660.5 MHz, 21–189 kHz wide.
- Confirm by a 40-bit UW correlation on the forward link.
- BGAN M2M uses the same bearers at lower rates [U].
- IsatData Pro (ORBCOMM/Inmarsat) and Inmarsat-C/Aero are different waveforms; see [0] §3.

## 5. Globalstar (duplex CDMA phones, SPOT/simplex)

| Parameter | Value | Tag | Src |
|---|---|---|---|
| Bands | uplink **1610–1618.725 MHz** (L), downlink **2483.5–2500 MHz** (S); **13 FDM channels of 1.23 MHz**. The uplink overlaps Iridium in 1616–1618.725 MHz | [D] | [15] |
| PHY | IS-95-derived CDMA at 1.2288 Mcps, with a pilot, sync and paging channel on the forward link; the reverse link is IS-95-like [U details]. Globalstar-specific PN/Walsh assignments are not public | [D] / [U] | [15][16] |
| Simplex (SPOT, STX3, SmartOne) | uplink only, **1611.25 / 1613.75 / 1616.25 / 1618.75(.78)** MHz; DSSS BPSK **1.25 Mchip/s, PN length 255, ~100 bit/s**; only channel A was observed in use. 9-byte payload per burst, repeated transmissions; the device **transmits blindly without any downlink**, so it can transmit in India even without service | [M-3p] | [17][0] §5 |
| Levels | S-band downlink per 1.23 MHz channel ≈ −125 dBm (LEO 1414 km, slant ~2000 km, path loss ~166 dB) [U]: below the thermal floor (−113 dBm + NF), so it is detectable only by despreading the pilot. Phone EIRP < 1 W [U] | [U] | – |

**Cheapest robust feature.** A ~1.25 MHz-wide DSSS uplink burst in 1610–1618.75 MHz. Detect the 1.2288/1.25 MHz chip
rate with a cyclostationary or squared-spectrum line. For SPOT, use **PN-255 correlation** (the code is public, [17]):
an m-sequence correlation over 255 chips gives 24 dB of gain, enough even at −110 dBm.

## 6. Telling the L-band systems apart (1525–1559 down, 1626.5–1660.5 up, 1610–1626.5)

| Feature | GMR-1 Thuraya | GMR-2 IsatPhone | BGAN | Inmarsat-C / Aero | NB-IoT NTN (Skylo, BSNL D2D) | Iridium | Globalstar |
|---|---|---|---|---|---|---|---|
| Raster / bandwidth | 31.25 kHz (× m) | 200 kHz down / 50 kHz up | 1.25 kHz grid, 10.5–189 kHz | ~2.5–20 kHz | 180 kHz (15 kHz SCS) [U] | 41.667 kHz / 31.5 kHz | 1.23 MHz |
| Rate | 23.4 kBd | 270.833 / 67.708 kbit/s | n × 33.6 kBd | 1200 sym/s; 600 / 1200 / 10500 bps | OFDM 15 kHz | 25 kBd | 1.2288 Mcps |
| Frame | 40 ms / 5 ms slot | 4.615 ms / 577 µs or 2.31 ms | 80 ms; 5/20/80 ms bursts | 8.64 s (C) | 10 ms, NPSS every 10 ms [U] | 90 ms / 8.28 ms | continuous CDMA |
| Unique tell | **real dual chirp ±7.5 kHz, 5 ms every 320 ms** | GSM SCH sequence at L-band | 33.6 kBd multiples, RRC 0.25 | very narrow BPSK | LTE NPSS ZC | tone preamble + 12-symbol UW | spread spectrum |
| Roll-off | 0.35 | GMSK BT 0.3 | 0.25 / 0.13 | – | – | 0.4 | – |

The 3GPP NTN bands n255/n256 (L-band 1525–1559 / 1626.5–1660.5 MHz) put NB-IoT NTN into the same band [U]. BSNL
announced a satellite-to-device service with Viasat in 2024 [U]. If the 15 kHz OFDM and NPSS are present, label it
NTN and not a sat phone.

## 7. Open-source decoders and licences

| Project | Covers | Licence | Use here |
|---|---|---|---|
| **gr-iridium** (muccc) | Iridium burst detection, DQPSK demodulation, UW, frame extraction (C++/GNU Radio) | **GPL-3** (headers) | test oracle only |
| **iridium-toolkit** (muccc) | parsing IRA/IBC/IDA/voice frames, reassembly (Python) | **BSD-2-Clause** (README) | algorithms may be ported with attribution; it is still not a decoder for identities (scope) |
| **osmo-gmr** (Osmocom) | GMR-1 FCCH/chirp sync, π/4-CQPSK, BCCH/CCCH coding, A5-GMR-1 | **AGPL-3** (source headers) | test oracle only; implement from ETSI 05.002/05.004 |
| JAERO | Inmarsat Aero (600/1200/10500 bps, C-channel) | MIT [U] | oracle; [U] licence check |
| Scytale-C / stdc-decoder | Inmarsat-C NCS | [U] (GPL likely) | oracle |
| ETSI TS 101 376 / 101 377 / 102 744 | GMR-1, GMR-2, BGAN PHY | free spec text | **primary source for Python/C++** |
| Black Hat 2015 SPOT paper | Globalstar simplex PN, framing | paper | primary source |

No open decoder is known for GMR-2/IsatPhone, BGAN, Globalstar duplex or Certus [U].

## 8. Detection plan, ranked by feasibility (Pluto, simple antenna, India)

| Rank | Target | Why feasible | Detector (cheap → confirm) | Label | Block need |
|---|---|---|---|---|---|
| 1 | **Iridium downlink + handset uplink** | Strong ring alerts are always present (−120 dBm); spec constants are known; a library rule exists | Band gate → burst ≤ 9 ms in 1616–1626.5 → tone preamble (CFO) → differential detection → UW_DL/UW_UL | "Iridium downlink" (network, not a threat) / **"Iridium handset uplink"** | 34 ms at ≥ 12 MSps (fc 1621.25) |
| 2 | **GMR-2 IsatPhone / BSNL GSPS** | GSM code reuse (SCH 64-bit, FCCH tone, 270.833 kbit/s) | Downlink: existing GSM SCH correlator gated to 1525–1559. Uplink: 50 kHz GMSK bursts of 2.31 ms at a 4.615 ms period + TSC | "Inmarsat GSPS (GMR-2)-like downlink"; "**IsatPhone uplink-like**" (possibly lawful: say so in the evidence) | ≥ 20 ms; the downlink needs a carrier in view |
| 3 | **Thuraya GMR-1** | Exact FCCH formula; distinctive uplink | Downlink: FCCH dechirp (needs ≥ 330 ms or several blocks). Uplink: 5 ms NT3 bursts on the 31.25 kHz raster at a 40 ms period, 23.4 kBd line, UW | "Thuraya downlink-like" (beam edge, may be absent) / "**Thuraya handset uplink-like**" | uplink ≥ 120 ms for the period; FCCH ≥ 330 ms |
| 4 | **Globalstar SPOT/STX3 simplex** | Public PN-255; the device transmits blindly | PN-255 correlation at 1611.25 (± ch B–D), 1.25 Mcps | "Globalstar simplex (SPOT)-like" | ≥ 30 ms per correlation; a packet lasts ~1 s+ [U] |
| 5 | **BGAN/Explorer terminals** | Spec is public, but terminal side lobes point away from the ground | 33.6 kBd-multiple cyclic line + burst length ∈ {5, 20, 80} ms in the uplink band; downlink 40-bit UW | "BGAN terminal-like" | ≥ 80 ms |
| 6 | **Iridium Certus/GO! exec** | Band and frame known, waveform not | Wide (41–200 kHz) bursts on the 90 ms frame, no legacy UW | "Iridium Certus-like" (evidence only) | ≥ 90 ms |
| 7 | **Globalstar duplex** | No service in India; codes not public | ~1.23 MHz DSSS in 1610–1618.7 MHz (chip-rate line) | "Globalstar-like CDMA uplink" | ≥ 34 ms |

**Pipeline notes:**
- Keep everything behind the `bands_india` gates; the receiver for each system should follow `plugin.py` conventions.
- Reuse the block FFT/Channelizer, and run the narrowband channel search only when the block overlaps 1518–1661 MHz.
- An uplink label in 1626.5–1660.5 MHz must reject the **1633.33 / 1658.88 MHz Pluto spurs** (exact-harmonic test,
  dither map).
- Below 0.5 confidence, or without a sync/UW/chirp hit, report `unknown` with the PHY evidence.
- Latency: band gate + FFT reuse is ~0 ms. The FCCH dechirp is one FFT per 5 ms window per candidate carrier group;
  the Iridium UW is per-burst and microsecond-scale.

## 9. Bench capture plan (record into `testdata/live/<NAME>`, SigMF ci16)

**Hardware:**
- An L-band antenna with sky view: an Iridium/Inmarsat patch or QFH. A 4.6 cm ¼-wave whip on a ground plane is the
  fallback.
- An **L-band LNA + SAW filter** (1525–1660 MHz) close to the antenna. Pluto NF at L-band is ~5 dB, and cable loss
  adds directly.
- Feed the LNA with a bias-tee, or power it separately.

**Pluto settings:**
- manual gain 55–70 dB for downlinks;
- 10–30 dB for a nearby handset, to avoid clipping;
- run `--ppm` with the LTE-measured value (~+10);
- discard the first buffers after a retune (destroy the rx buffer, drop 4).

| # | Name | fc (MHz) | fs (MSps), RF BW | Duration | Antenna / placement | Ground truth to note |
|---|---|---|---|---|---|---|
| C1 | `LIVE_IRIDIUM_DL_1621` | **1621.25** | 12 (BW 11) | 10 × 2^21 blocks, or 10 s continuous | roof or open sky, antenna zenith-up | UTC, location, antenna, LNA; run **gr-iridium + iridium-toolkit** on the same file (oracle: burst count, UL/DL count, IRA sat/beam IDs, frame times) |
| C2 | `LIVE_IRIDIUM_RA_1626` | **1626.25** | 2.4 (BW 1) | 30 s | as C1 | oracle IRA/simplex frame list; ring alert at 1626.2708 |
| C3 | `LIVE_LBAND_DL_LO` / `_HI` | **1533.5** and **1550.5** | 20 (BW 18) each | 1 s each (≥ 3 FCCH periods, 12 BGAN frames) | antenna tilted to the **WSW (44°E Thuraya)** for one take and **W/SW (Inmarsat 64°E)** for another; record the azimuth/elevation | carriers seen; run osmo-gmr (`gmr1_rx`, oracle) at candidate ARFCNs; run JAERO on any Aero/C carrier; note the time of day |
| C4 | `LIVE_ISATPHONE_UL_<MHz>` (only with a **lawful BSNL GSPS handset**) | 1643 (uplink) + 1541.5 (downlink) | 20 | full call set-up + 30 s of call; use `capture_testdata.py --trigger <MHz> --burst-ms 3` | handset outdoors, 10–50 m away, line of sight; record the distance | handset model, call start/stop UTC, call type (voice/SMS/data), the channel from any engineering menu, handset GPS |
| C5 | `LIVE_GLOBALSTAR_S_2492` | 2492 | 20 | 2 s | open sky | an expected **null result** in India: record it anyway as a negative control |
| C6 | `LIVE_LBAND_UL_QUIET_1643` | 1643.5 | 20 | 5 s | as C3 | **no handset present** (negative control): measures the spurs 1633.33/1658.88 and the floor |

**Rules for these captures:**
- **Do not** borrow or operate an unlicensed Thuraya/Iridium/Globalstar handset in India to make test data. Uplink
  test data for those comes from synthetic bursts, or from captures made legally elsewhere.
- Passive reception of satellite downlinks for research is a separate matter. The user should confirm the
  institution's authorisation.
- Each capture gets a `testdata/README.md` row with the oracle output as ground truth.
- Run C1–C3 and C6 first. They need no transmitter.

## 10. What can be validated synthetically now

1. **GMR-1 FCCH:** generate the exact chirp (§1 formula, T = 1/23.4 kHz, 117 T, ramp p(t)). Test:
   - dechirp detection at −5…+10 dB SNR (31.25 kHz);
   - CFO accuracy over ±20 kHz;
   - **FCCH3** (12 slots);
   - false-alarm rate on noise, CW, Iridium bursts and GSM-like carriers.

   Cross-check by running osmo-gmr's FCCH search on the synthetic file (AGPL, oracle only).
2. **GMR-1 bursts:** NT3 (5 ms, 117 symbols) and BCCH (6 slots) as π/4-CQPSK RRC 0.35 with the spec UWs; RACH with
   34-bit UWs and the all-ones CW blocks. Test the burst-period estimator (40 ms) and the 31.25 kHz raster assignment
   with a +10 ppm Pluto offset.
3. **Iridium:** generate bursts (tone preamble 16/64, UW_DL/UW_UL, random DQPSK payload, RRC 0.4) with Doppler
   ±37.5 kHz and a Doppler rate. Test the UL/DL decision and the false alarms on the 1620.48 MHz comb line (no PSK).
   gr-iridium must demodulate our synthetic bursts (oracle); [0] §1.9 already has vectors.
4. **GMR-2:** a forward-link GSM-like 270.833 kbit/s burst with the 64-bit SB (the library GSM SCH generator); return
   GMSK BT 0.3 at 67.708 kbit/s, 2.31 ms bursts with the 8 TSCs. Test that the band gate prevents a "GSM cell" label
   at 1525–1559 MHz.
5. **BGAN:**
   - forward F80T4.5X-8B (151.2 kBd 16-QAM RRC 0.25) with the 40-bit UWs inserted (only the spacing per §5.3.4.1 of
     [14] is still to be read);
   - return bursts of 5/20/80 ms;
   - test the 33.6 kBd-multiple symbol-rate estimator.
6. **Globalstar SPOT:** PN-255 at 1.25 Mcps, BPSK 100 bps (polynomial in [17]). Test correlation sensitivity down to
   −20 dB in-band SNR.
7. **Disambiguation suite:** mix GMR-1, GMR-2, BGAN, Inmarsat-C, NB-IoT-NTN-like and Iridium signals plus Pluto spur
   lines in one 20 MSps block. Assert one correct label per signal and `unknown` for the spurs.

## Unknown / to verify
- IsatPhone 2 "GMR-2+" vs the ETSI GMR-2 PHY.
- I-4 and Thuraya per-carrier EIRP over India.
- Whether Thuraya lights beams over India at all since the Thuraya-3 failure.
- Iridium guard split (20.32 vs 20.48 ms simplex) and handset peak power.
- Certus waveforms; Globalstar duplex codes; SPOT packet duration.
- NB-IoT NTN numerology over L-band; JAERO/Scytale-C licences.

## Sources
0. This repo, `research/signal_gaps/01_satellite.md` (Iridium frame/UW/FEC/IRA, Inmarsat-C, SPOT, legal).
1. ETSI TS 101 376-5-5 V1.2.1 (GMR-1 05.005, radio transmission and reception). https://www.etsi.org/deliver/etsi_ts/101300_101399/1013760505/01.02.01_60/ts_1013760505v010201p.pdf
2. ETSI TS 101 376-5-4 V1.2.1 (GMR-1 05.004, modulation; FCCH §8.1). https://www.etsi.org/deliver/etsi_ts/101300_101399/1013760504/01.02.01_60/ts_1013760504v010201p.pdf
3. ETSI TS 101 376-5-4 V3.2.1 (GMR-1 3G 45.004; PNB rates, FCCH3 §8.2). https://etsi.org/deliver/etsi_TS/101300_101399/1013760504/03.02.01_60/ts_1013760504v030201p.pdf
4. ETSI TS 101 376-5-2 V1.2.1 (GMR-1 05.002, multiplexing; frames, bursts, UWs, FCCH positions). https://www.etsi.org/deliver/etsi_ts/101300_101399/1013760502/01.02.01_60/ts_1013760502v010201p.pdf
5. Iridium band/frame: patents US5603079, US5596315, US8542147 (USPTO).
6. Signal Identification Wiki, "Iridium" (raster, simplex channels, 25 kBd, 31.5 kHz). https://sigidwiki.com/wiki/Iridium
7. gr-iridium, muccc, `include/.../iridium.h` (UW_DL/UW_UL, preamble 16/64, 25 000 sym/s); GPL-3. https://github.com/muccc/gr-iridium
8. ICAO ACP-WG-M Iridium AMS(R)S Technical Manual draft (2005), "TDMA frame structure" (not retrieved: HTTP 403).
9. "Iridium radio link" arXiv 2603.12062 (2026): 90 ms frame 4 UL + 4 DL, NEXT channels 41–200 kHz, ring alert ≈ −120 dBm. https://arxiv.org/html/2603.12062v1
10. Driessen et al., "Don't Trust Satellite Phones: A Security Analysis of Two Satphone Standards", IEEE S&P 2012 (Thuraya = GMR-1, IsatPhone Pro = GMR-2).
11. ETSI TS 101 377-5-5 V1.1.1 (GMR-2 05.005; bands, 200/50 kHz raster, EIRP). https://www.etsi.org/deliver/etsi_ts/101300_101399/1013770505/01.01.01_60/ts_1013770505v010101p.pdf
12. ETSI TS 101 377-5-4 V1.1.1 (GMR-2 05.004; GMSK BT 0.3 return 67.708 kbit/s, OQPSK forward 270.833 kbit/s). https://etsi.org/deliver/etsi_TS/101300_101399/1013770504/01.01.01_60/ts_1013770504v010101p.pdf
13. ETSI TS 101 377-5-2 V1.1.1 (GMR-2 05.002; slots, TSC, SB sequence). https://www.etsi.org/deliver/etsi_ts/101300_101399/1013770502/01.01.01_60/ts_1013770502v010101p.pdf
14. ETSI TS 102 744-2-1 V1.1.1 (2015), Family SL (BGAN) physical layer: bearer tables, UWs, roll-off, 1.25 kHz grid. https://etsi.org/deliver/etsi_TS/102700_102799/1027440201/01.01.01_60/ts_1027440201v010101p.pdf
15. Schiff & Chockalingam, "Signal design and system operation of Globalstar versus IS-95 CDMA", Wireless Networks 6 (2000) 47–57. https://ece.iisc.ac.in/~achockal/pdf_files/WN1107.PDF
16. Globalstar forward pilot/sync channel patents (US7519044, US6377557) — generic, indicative only.
17. C. Moore, "Spread Spectrum Satcom Hacking: Attacking the Globalstar Simplex Data Service", Black Hat USA 2015 (channels A–D, 1.25 Mcps, PN-255, ~100 bps). https://www.blackhat.com/docs/us-15/materials/us-15-Moore-Spread-Spectrum-Satcom-Hacking-Attacking-The-GlobalStar-Simplex-Data-Service-wp.pdf
18. osmo-gmr, Osmocom (GitHub mirror `osmocom/osmo-gmr`, `src/sdr/fcch.c`: FCCH len 3·39 symbols, freq 0.32; **AGPL-3**). https://github.com/osmocom/osmo-gmr
19. iridium-toolkit, muccc (README: BSD-2-Clause). https://github.com/muccc/iridium-toolkit
20. Indian embassy advisories on satellite phones (e.g. Embassy of India Tokyo; "Thuraya or Iridium" advisory, Algiers). https://www.indembassy-tokyo.gov.in/eoityo_pages/Njcz
21. Business Today, "Satellite phones in India not banned but tightly regulated" (2026-04-20, Telecommunications Act 2023).
22. Inmarsat, "Inmarsat and BSNL open Indian GSPS satellite gateway" (2017). https://www.inmarsat.com/news/inmarsat-bsnl-open-indian-gsps-satellite-gateway/
23. BSNL GSPS FAQ. https://bsnl.co.in/opencms/bsnl/BSNL/faq/GSPS_faq.html ; Business Today 2026-07-09 (BSNL satellite phone relaunch).
24. Advanced Television, "Thuraya-4 working from 44.3 deg E" (2025-10-01; Thuraya-3 failure April 2024). https://www.advanced-television.com/2025/10/01/thuraya-4-working-from-44-3-deg-e/
25. Globalstar comments to TRAI (2021–2026): gateway list, India plans. https://trai.gov.in/sites/default/files/2026-05/Globalstar_14052026.pdf
26. SatNews 2020-02-27, "Iridium Certus 700" (704 kbps); SatNews 2019-08-21, Certus midband 9770 (22–88 kbps).
