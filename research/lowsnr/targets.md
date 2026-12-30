# Low-SNR targets per signal (single 34 ms block, passive receiver)

Status: research, 2026-12-23. No code changed. Numbers are **targets**: what a good single-block passive
receiver (2^21 samples at 61.44 MS/s, about 34 ms) should reach. They are not measured results of this library.

## Definitions and conventions

- **In-band SNR** = signal power / noise power inside the signal's occupied bandwidth B, measured during the
  burst. Datasheet sensitivity converts as
  `SNR_req = S_dBm - (-174 + 10*log10(B) + NF)`.
  Chip NF is rarely published. The table uses NF = 6 dB for 2.4 GHz/sub-GHz chips (Semtech uses 6 dB in its own
  LoRa formula) unless stated otherwise, so the converted values carry about ±3 dB uncertainty.
- **Detection** = report "signal of type X present" at Pd ≈ 0.9 with about one false alarm per block or fewer.
  **Decode** = CRC/FEC passes on ≥ 90 % of bursts (or the spec's PER point, stated).
- **Matched/structure detection rule of thumb.** A search over all time lags × CFO bins in one block tests about
  10^7–10^9 cells. For ~1 false alarm per block, the threshold must be ~15–16 dB above the post-correlation noise
  (coherent; Pd 0.9). With N known samples (or symbols) combined coherently:
  `SNR_det ≈ 15.5 dB - 10*log10(N)`.
  Non-coherent combining of K repeats gains roughly 10*log10(K) - (1…3) dB, not 10*log10(K).
- **SNR wall (energy detectors).** A radiometer cannot go below the uncertainty of its noise-floor estimate,
  whatever the block length. Tandra & Sahai: the wall is about 10*log10(10^(x/10) - 10^(-x/10)) for x dB of
  floor uncertainty; for 0.5 dB that is about -9 dB, for 1 dB about -6 dB. On Pluto, the USB self-noise
  (floor +4–5 dB about 12 ms into each 2^21 buffer) gives a non-stationary floor, so **energy-only detection
  should not be trusted below about -3…-5 dB**. Detection under that needs known structure: preambles, sync
  words, ZC/m-sequences, cyclic prefix, chirps or periodicity.
- **Block-fit limit.** Anything whose detectable structure is longer than 34 ms, or recurs less often than once
  per 34 ms, cannot be caught in every single block (flagged as "block-fit" below). Those need `StreamAnalyzer`
  or multi-block accumulation.

Sources are numbered [n] (list at the end).

Confidence column:
- **S** = taken from a spec or datasheet that I checked;
- **C** = converted or derived from such a number;
- **E** = engineering estimate or recalled value I did not verify online. Treat it as a planning number and
  confirm it with an SNR sweep.

## Table

| Signal | Structure giving processing gain | (a) Detect target (in-band SNR) | (b) Decode target (in-band SNR) | Conf. / sources |
|---|---|---|---|---|
| **LoRa SF5–SF12** (any BW: 125/250/500/812.5 kHz) | Each dechirped symbol has gain 2^SF (SF7 21 dB … SF12 36 dB). Preamble of 8 (ELRS: 6–12) upchirps plus 2 sync symbols and 2.25 downchirps. | Theory with an 8-symbol non-coherent fold: about 7 - 3.0*SF dB (SF7 about -14, SF12 about -29). **Practical target: demod limit - 3 dB** (SF5 -5.5, SF6 -8, SF7 -10.5, SF8 -13, SF9 -15.5, SF10 -18, SF12 -23). | Semtech demod limit: SF5 -2.5, SF6 -5, SF7 -7.5, SF8 -10, SF9 -12.5, SF10 -15, SF11 -17.5, SF12 -20 dB (2.5 dB per SF). This is independent of BW. | S [1][2][3][4]; SF5/6 values from SX126x/SX1280 family, E |
| ELRS 900 (SX127x, BW 500 kHz) | Same as LoRa; 25–250 Hz modes are SF6–SF9 (mapping E). | As LoRa. | ELRS sensitivities: 250 Hz -111, 200 Hz -112, 100 Hz -117, 50 Hz -120, 25 Hz -123 dBm. In 500 kHz (noise -117 + NF) these match the Semtech limits within about 2 dB. | S [5], C |
| ELRS 2.4 (SX1280 LoRa, BW 812.5 kHz) | SF5–SF8 at 812.5 kHz: symbol 39–315 µs. | As LoRa. **SF5 detection ≈ -5 dB** is the hardest LoRa case (gain only 15 dB per symbol). | ELRS: 500 Hz -105, 250 Hz -108, 150 Hz -112, 50 Hz -115 dBm. Converted with NF 6, these imply an SNR about 5 dB worse than Semtech's limit (the ELRS figures are link-loss points, not BER points). **Use the Semtech limits as the target**, e.g. SF5 -2.5 dB. | S [5], C; the discrepancy is unexplained |
| ELRS FLRC 1.3 Mb/s (SX1280, F500/F1000/D250/D500) | GFSK BT0.5 with a convolutional code (CR 1/2–3/4), 32-bit sync word, 8–32-bit preamble, B ≈ 1.2 MHz. | Sync-word correlation over about 40 known bits: **≈ -1…0 dB**. | ELRS -104 dBm (FLRC CR 1/2, E). In 1.2 MHz with NF 6: **SNR ≈ +3 dB**. Third-party SX1280 table: about -96…-99 dBm (≈ +8…+11 dB, older datasheet revision). | S [5][6], C, E |
| ELRS/SX1280 GFSK (K1000, DK modes) | GFSK; preamble plus 1–5-byte sync word. | ≈ 0 dB with the known sync. | ELRS -103 dBm. Assuming 1 Mb/s in 1 MHz: **≈ +5 dB** (rate assumption E). | S [5], E |
| **BLE 1M** | GFSK h = 0.5. Preamble 8 µs + access address 32 µs. Advertising AA 0x8E89BED6 is known, so 40 known bits. | Known adv AA, 40 bits: **≈ -1…0 dB**. Unknown data-channel AA (preamble only): ≈ +6 dB. | Chips: -95…-98 dBm (nRF52840 -95) → **≈ +8…+11 dB** for 0.1 % BER. MLSE/coherent GFSK can reach about +7 dB. | S [7], C |
| BLE 2M | GFSK h = 0.5, 2 Mb/s, 16-bit preamble, B ≈ 2 MHz. | ≈ 0 dB (known AA). | Chips about -92…-95 dBm → **≈ +9…+11 dB** (in 2 MHz). | E/C [7] |
| **BLE Coded S8** | 80 µs preamble (10 × 00111100 at 1 Ms/s) + coded AA (256 µs) + FEC K=4 r1/2 × pattern-mapper 4 = 8 chips/bit. | 80 µs preamble plus coded AA: **≈ -10 dB**. | Chips -103 dBm (nRF52840) up to about -106 dBm → **≈ 0…+5 dB**. Theory with an optimum Viterbi: **≈ -1…+1 dB**. | S [7], C |
| Classic Bluetooth BR | GFSK h = 0.28–0.35, 1 Mb/s, 72-bit access code: 4-bit preamble + 64-bit sync word from BCH(64,30) of the LAP. | LAP known (or brute-forced from the BCH structure): **≈ -3 dB**. Blind (no LAP): energy/hop only, ≈ +3…+5 dB. | Spec: -70 dBm at 0.1 % BER; chips -90…-93 dBm → **≈ +12…+16 dB** with a discriminator (low h). Coherent MLSE about +10 dB. | E/C |
| nRF24 / ESB 1M, 2M | GFSK (dev 160/320 kHz, h ≈ 0.32), 8-bit preamble, 3–5-byte address, CRC-8/16. | Known address (40–48 bits): **≈ -1 dB**. Promiscuous (preamble only): ≈ +6 dB. | Datasheet: -85 dBm (1M), -82 dBm (2M) at 0.1 % BER. The chip's NF is poor, so a better receiver should reach **≈ +10…+12 dB** (h 0.32, discriminator) and about +8 dB with MLSE. | S [8] (third-party), E |
| FlySky AFHDS 2A (A7105) | GFSK 500 kb/s, preamble + 32-bit ID code (fixed per protocol), CRC. | 32-bit ID plus preamble ≈ 64 known bits: **≈ -2.5 dB**. | A7105 sensitivity at 500 kb/s was not found (datasheet unreadable). Planning value about -95 dBm → **≈ +10 dB** in 0.5–1 MHz. | E [9] |
| FrSky D8/D16 ACCST (CC2500) | 2-FSK/GFSK about 70–77 kBaud; 4-byte preamble + 16/32-bit sync (0xD391); CRC-16. | ≈ 48 known bits: **≈ -1 dB**. | CC2500: -99 dBm @ 10 kBaud, -89 dBm @ 250 kBaud (MSK, 1 % PER). Interpolated to 77 kBaud: ≈ -95 dBm. In about 150 kHz, NF assumed 9 dB (CC2500 class) → **≈ +8…+10 dB**. | S [10] for the table points, C for 77 kBaud |
| TBS Crossfire (868/915) | 150 Hz = FSK (~85 kb/s, E); 50 Hz = LoRa (SF/BW not published). | FSK as SiK below. LoRa mode as LoRa. | FSK ≈ +9 dB; LoRa mode at its SF limit. | E (proprietary; no public PHY spec) |
| SiK telemetry (Si1000/HM-TRP, GFSK 64 kb/s, Golay 24,12) | Preamble (≥ 5 bytes) + 2-byte sync (0x2DD4); Golay doubles symbols. | ≈ 56 known bits: **≈ -2 dB** in about 100 kHz. | GFSK ≈ +10 dB raw. With Golay (corrects 3 of 24 bits) → **≈ +7…+8 dB**. | E (SiK docs quote -121 dBm only at the lowest air rate) |
| **802.11b DSSS 1/2 Mb/s** | Barker-11 spreading (10.4 dB per symbol); long preamble 128 µs SYNC + 16-bit SFD = 1584 chips (≈ 32 dB); short preamble 56 µs. | Coherent per symbol, differential across symbols: **≈ -12…-15 dB** (long preamble); ≈ -10 dB (short). | Chips: 1 Mb/s about -97…-99 dBm. In 20 MHz with NF 6 (noise -95 dBm): **≈ -2…-4 dB**. 11 Mb/s CCK: spec -76 dBm at 8 % FER; chips about -88 → **≈ +6…+8 dB**. | S (spec -76), C, E |
| **802.11a/g/n/ac/ax OFDM** | L-STF 8 µs (10 × 0.8 µs), L-LTF 8 µs (2 × 3.2 µs + GI), i.e. 320 known samples at 20 MHz (≈ 25 dB); L-SIG BPSK 1/2. | STF autocorrelation (CFO-proof): ≈ 0…+3 dB. **STF + LTF cross-correlation (CFO search): ≈ -8…-10 dB**. | Spec: 6 Mb/s at -82 dBm, which includes NF 10 + a 5 dB implementation margin. Real **BPSK 1/2: ≈ +2…+4 dB** (10 % PER, 1000 B); L-SIG alone ≈ +1 dB. Per-subcarrier SNR is the same for 40/80/160 MHz. | S/C, E for the detection figure |
| **DJI OcuSync 2/3/4 video** | CP-OFDM, 15 kHz-class SCS. ZC sync symbols per frame (O4: ZC-1201 sync + ZC-601 refs), frames every ≈ 5 ms → 6–7 per block. | One ZC-601 (27.8 dB) or ZC-1201 (30.8 dB) per frame, plus about 5 dB non-coherent over frames: **≈ -15…-18 dB** (OFDM subband). CP-only fallback ≈ -8…-10 dB. | Video payload is not decodable (encrypted/proprietary). "Decode" = root/ZC identity: same as detection + 3 dB. | E |
| **DJI DroneID** | LTE-like OFDM, 15 kHz, 600 subcarriers, 9 symbols, 2 ZC symbols (roots 600/147); QPSK + LTE turbo r1/3. Burst every ≈ 600 ms (block-fit: ≈ 6 % of blocks contain one). | Two ZC symbols: **≈ -15 dB** in 9 MHz. | Turbo r1/3 QPSK theory ≈ -1 dB. With channel estimation from only 2 ZC symbols and CFO: **≈ +2…+4 dB**. | E [11] |
| **Analog FM video (PAL/NTSC)** | Wideband FM (≈ 18–27 MHz Carson); line rate 15.625/15.734 kHz → about 530 lines/block; field sync. | Line-rate periodicity in instantaneous frequency (530-fold): **≈ +2…+4 dB CNR**, i.e. below the FM threshold. Energy alone: the SNR wall. | FM threshold: **CNR ≈ 10–12 dB** (≈ 7–8 dB with PLL/threshold extension) for a sparkle-free picture. Sync/line lock possible about 3 dB below threshold. | E (classic FM theory) |
| NBFM voice (PMR446) | 12.5 kHz channel, ±2.5 kHz dev; CTCSS 67–254 Hz tone (if used); continuous carrier over the block. | Carrier/narrowband fold over 34 ms: **≈ -3…-5 dB** (set by the wall), better with a carrier-plus-CTCSS test. | 12 dB SINAD occurs at about **CNR +4…+6 dB** in about 11 kHz (spec handhelds about -118…-122 dBm). FM threshold ≈ 10 dB. | E |
| **TETRA** (π/4-DQPSK 18 ksym/s, 25 kHz) | Continuous downlink. 22-bit normal training sequence per slot (≈ 2.4 slots/block); 38-bit sync training sequence in the BSCH (sync burst; frame 18 at least, ≈ 1 s multiframe → block-fit). | Training sequence per slot plus slot combining: **≈ -2 dB** (in 18 kHz). Symbol-rate cyclostationarity (18 kHz) ≈ -5 dB. | MS static reference sensitivity about -112 dBm (BS -115; dynamic -103) → **≈ +8…+10 dB** with NF 9. BSCH (RCPC r≈1/2 + CRC) ≈ +4…+6 dB. | E (values recalled; the limits are in EN 300 394-1, not verified) [12] |
| **DMR** (4FSK 4.8 ksym/s, 12.5 kHz) | 48-bit sync (24 symbols) per 30 ms burst; BS downlink is continuous. | 24-symbol sync: **≈ +1…+2 dB** (in 9 kHz). | Typical radios -117…-120 dBm at 5 % BER → **≈ +9…+11 dB** raw. Voice (AMBE FEC) and CSBK (BPTC 196,96 + CRC) about +7…+8 dB. | E |
| NXDN (4FSK 2400 or 4800 sym/s) | 20-bit FSW (10 symbols) per 80 ms frame (block-fit: < 1 FSW per block; LICH every frame). | FSW: ≈ +5 dB when present; otherwise symbol-rate/energy ≈ -3 dB. | ≈ +9…+11 dB (similar to DMR; NXDN48 radios ≈ -120 dBm at 3 % BER). | E |
| **LTE** cell search | PSS = ZC-63 on 62 subcarriers (18 dB), every 5 ms → 6–7 PSS + 6–7 SSS per block. PBCH every 10 ms: 240 RE, MIB 24+16 bits, TBCC with 4-burst redundancy (40 ms TTI). | PSS coherent with ≈ 7-fold non-coherent fold: **≈ -10…-12 dB** (SS-RE SNR). Published: 90 % PSS acquisition within 55 ms at -10 dB. 3GPP RAN4 cell-search side condition: SCH Ês/Iot ≥ -6 dB. | **PBCH MIB ≈ -3…-5 dB** with 3 bursts (blind over SFN mod 4); a single burst (rate ≈ 1/12) ≈ 0 dB. SIB1 (PDSCH QPSK) ≈ 0…+3 dB. | S [13][14], E for PBCH |
| **5G NR SSB** | PSS m-seq 127 (21 dB), SSS Gold 127, PBCH 3 symbols with DMRS (PBCH DMRS carries the SSB index). Period 20 ms by default (1–2 burst sets per block; L = 4/8 beams in FR1). | **≈ -8…-10 dB** (SS-RE SNR) per burst. 38.133 detection side condition ≈ -6 dB. | PBCH: 1 % BLER is **not reached at -6 dB even with 2 accumulations** (patent eval.) → target **≈ -2…0 dB** single SSB. SSB index from DMRS: ≈ -6 dB. | S/C [15][16][17] |
| **GSM** (GMSK 270.8 kb/s, 200 kHz) | FCCH = 142-bit pure tone (+67.7 kHz, 21.5 dB coherent) every 10–11 frames (46/51 ms → present in ≈ 70 % of blocks); SCH = 64-bit extended TS (18 dB); normal burst 26-bit TSC. C0 is continuous. | **FCCH ≈ -8…-10 dB**; SCH sync ≈ -4 dB; normal-burst TSC ≈ +2 dB. | Reference sensitivity -102 dBm (MS) with NF 10 → **≈ +8…+9 dB** (TCH/FS class II). SCH (r1/2 + 10-bit parity, 25 info bits) ≈ +3…+5 dB with an MLSE. BCCH (CS-1, 4 bursts) ≈ +6…+8 dB. | S/E |
| **Mode S / ADS-B DF17** | 8 µs preamble (4 × 0.5 µs pulses) + 112 µs PPM; CRC-24 corrects 1–2 bits (soft: more). | Preamble alone has little gain: needs ≈ +10 dB pulse SNR. Whole-message PPM energy (120 µs) **≈ +3 dB**. | PPM 2-ary non-coherent: ≈ 11 dB Eb/N0 for 1e-3 BER. In 2 MHz → **≈ +6…+8 dB**, about +5 dB with soft CRC repair. DO-260B MTL -79/-84 dBm (class A1/A3) includes legacy margins. | E/C [18] |
| UAT (978 MHz) | CPFSK h = 0.6, 1.04 Mb/s, 36-bit sync; RS(30,18) basic / RS(48,34) long. | 36-bit sync: **≈ -0…+1 dB**. | ≈ **+7…+9 dB** (RS corrects 6/7 bytes). DO-282B MTL ≈ -93 dBm. | E |
| **AIS** (GMSK 9.6 kb/s, 25 kHz) | 24-bit training 0101… + 8-bit flag (32 known bits, 15 dB); HDLC CRC-16; slot 26.67 ms. | **≈ 0 dB**. | Spec: -107 dBm at 20 % PER ≈ **C/(N+I) 10 dB** (ITU-R M.2519). Coherent GMSK/Viterbi SDR ≈ +6…+7 dB. | S [19][20] |
| **GPS L1 C/A** | 1023-chip Gold code, 1 ms; 50 bps data limits coherent integration to ≤ 20 ms; block = 34 code periods. | C/N0: 1 ms coherent × 34 non-coherent ≈ **28–30 dB-Hz**; 10 ms × 3 (bit-edge search) ≈ 25–27 dB-Hz. In-band SNR (2.046 MHz) = C/N0 - 63.1 → **≈ -33…-38 dB**. Nominal open sky: 45 dB-Hz (-18 dB). MITRE: 28.7 dB-Hz at the correlator (1 ms). | Nav data cannot be decoded in one block (1.7 bits). "Decode" = PRN + Doppler + code phase: same as detection. | S [21], C |
| **DVB-T** (2k/8k COFDM) | CP over 37 (8k) / 136 (2k) symbols per block; 177 (8k) / 45 (2k) continual pilots (+2.5 dB); TPS on 68/17 carriers, DBPSK, 68-symbol frame (8k frame ≈ 61–68 ms → block-fit: half a TPS frame). | CP + pilots: **≈ -15…-20 dB**. | TPS bits (68-carrier diversity) ≈ -8…-10 dB per bit; full TPS word needs the 2k mode or 2 blocks (8k). Payload QEF: QPSK 1/2 ≈ 3.1 dB, 16-QAM 1/2 ≈ 8.8 dB, 64-QAM 2/3 ≈ 16.5 dB (Gaussian). DVB-T2: P1 once per frame (≤ 250 ms → block-fit), QPSK 1/2 ≈ +1 dB. | S [22] (QEF table), E |
| HDZero | CP-OFDM, 1024-point FFT at 27 MS/s, many symbols per block; fixed preamble. | CP + preamble: **≈ -10…-12 dB**. | Uncoded 16-QAM picture units: **≈ +14…+17 dB** clean, about +10 dB usable with sign-bit repair / weighted preamble. | E (proprietary; reverse-engineered) |
| Walksnail (AR8030, 802.16e-like OFDM) | 802.16e-like preamble: 1 symbol per frame (every 3rd subcarrier PN, ≈ 28 dB); 2-TX STBC. | **≈ -15 dB**. | Payload not decoded (proprietary). Identity = detection. | E |
| Herelink (LTE-like) | PSS/SSS-like sync, 10/20 MHz OFDM. | **≈ -10 dB** (as LTE). | Not decoded. | E |
| **Radar pulses** | Per-pulse matched filter (B ≈ 1/τ); PRI train over 34 ms (PRF 1 kHz → 34 pulses); LFM: BT gain after dechirp. | Albersheim, Pd 0.9 / Pfa 1e-6: single pulse **13.2 dB**; 10 pulses non-coherent ≈ 6 dB; 30 pulses ≈ 3 dB (per pulse, in 1/τ). LFM BT = 100 adds 20 dB. | PW/PRI measurement ≈ +10 dB per pulse. Train-level PRI ≈ +5 dB. | S [23] (Albersheim), C |
| Microwave oven | Magnetron sweeps ≈ 2.40–2.50 GHz, on/off at mains 50 Hz (≈ 10 ms on per 20 ms) → 1.7 cycles per block. | Envelope 50 Hz gating + chirp shape: **≈ -3…0 dB** in the swept band (wall-limited); usually very strong. | n/a (classification ≈ +5 dB). | E |
| Swept jammer | Linear sweep over tens to hundreds of MHz, period µs–ms; many sweep crossings per block. | Dechirp/time-frequency line integration over many crossings: **≈ -10 dB** (per crossing BT). | n/a (sweep rate/span estimate ≈ 0…+5 dB). | E |

## Short notes

1. **Biggest wins are below the energy wall.** Every signal with a known sequence (LoRa chirps, ZC/m-sequence
   PSS/SSS/DJI, 802.11 STF/LTF, Barker-11, GSM FCCH/SCH, GPS C/A, DVB-T CP/pilots) can be detected 5–30 dB below
   0 dB in-band SNR. Energy-only detection cannot reliably go under about -3…-5 dB on Pluto (Tandra & Sahai
   wall plus the USB self-noise step). Detection gates should be correlators that reuse the block FFT, not
   thresholds on PSD.
2. **Decode is set by modulation and FEC, not by structure.** The targets above already include coding gain:
   - LoRa: Semtech demod limits;
   - BLE S8: ≈ 0 dB;
   - Wi-Fi BPSK 1/2: ≈ +3 dB;
   - LTE PBCH: ≈ -3…-5 dB;
   - GFSK links (BLE 1M, nRF24, A7105, CC2500, SiK): ≈ +8…+12 dB;
   - ADS-B: ≈ +6 dB;
   - AIS: ≈ +7…+10 dB.

   For GFSK, an MLSE / multi-symbol coherent detector is worth about 2–4 dB over the discriminator that chips
   use.
3. **Block-fit limits** (one block cannot always catch them; accumulate across blocks via `StreamAnalyzer` and
   report "not present in this block" honestly):
   - LoRa SF11/12 at 125 kHz (one symbol ≥ 16–33 ms);
   - DJI DroneID (≈ 600 ms period);
   - TETRA BSCH;
   - NXDN FSW (80 ms);
   - DVB-T 8k TPS frame;
   - DVB-T2 P1;
   - GSM FCCH (present in ≈ 70 % of blocks);
   - NR SSB at 20 ms (1–2 per block).
4. **CFO costs gain.** Coherent integration over T needs residual CFO << 1/T. A Pluto TCXO error of ±10 ppm is
   about ±24 kHz at 2.4 GHz and ±58 kHz at 5.8 GHz. Integrating 1 ms coherently needs ≈ 200 Hz bins, so long
   coherent folds must split into segments that are combined non-coherently (1–3 dB loss), or the CFO must be
   found first from a cheap differential detector (STF autocorrelation, FCCH tone, CP lag).
5. **Uncertain numbers.** The SX1280 FLRC/GFSK sensitivities are inconsistent between ELRS (-104/-103 dBm) and
   third-party tables (-96…-99 dBm). A7105, Crossfire, SiK and TETRA/DMR/NXDN values are recalled, not checked.
   LTE PBCH and NR PBCH single-shot thresholds are estimates bounded by the cited results. Confirm each one with
   a synthetic SNR sweep (AWGN + Pluto-like CFO) in the library's own test harness before using it as a
   regression gate.

## Sources

1. Semtech, SX1276/77/78/79 datasheet (SNR demod limit per SF): https://cdn.sparkfun.com/assets/7/7/3/2/2/SX1276_Datasheet.pdf
2. Semtech, LoRa modem design guide (SF12 -20 dB; SF/BW sensitivity table): https://www.mouser.com/pdfdocs/semtech-lora-modem-design.pdf
3. Mobilefish LoRa tutorial part 16 (sensitivity formula, -2.5 dB per SF, NF 6 dB): https://www.mobilefish.com/download/lora/lora_part16.pdf
4. The Things Network, RSSI and SNR: https://www.thethingsnetwork.org/docs/lorawan/rssi-and-snr/
5. ExpressLRS, Signal Health (RFMD sensitivity table per packet rate, 900 MHz and 2.4 GHz): https://www.expresslrs.org/info/signal-health/
6. Semtech SX1280 datasheet: https://www.mouser.com/datasheet/2/761/DS_SX1280-1_V2.2-1511144.pdf (sensitivity table not extracted; FLRC/LoRa-812 kHz third-party figures via the WiMOD iM282A datasheet, which could not be fetched)
7. Nordic nRF52840 key features (-95 dBm 1M, -103 dBm LR125): https://docs.nordicsemi.com/r/bundle/ps_nrf52840/page/keyfeatures_html5.html ; product brief https://www.mouser.com/datasheet/3/926/1/nrf52840-soc-v3.0.pdf
8. nRF24L01 vs CC2500 comparison (third-party): https://file.elecfans.com/web1/M00/7F/F5/pIYBAFwnUxaAV9oJAAIy6h0xCQE985.pdf ; Nordic DevZone: https://devzone.nordicsemi.com/f/nordic-q-a/26455/nrf24l01-nrf24lu1-receiving-sensitivity
9. AMICCOM A7105 datasheet v1.4 (link found, fetch failed): https://rust-digger.code-maven.com/src/a7105-0.1.0/docs/A7105%20Datasheet%20v1.4.pdf
10. TI CC2500 datasheet SWRS040C (sensitivity table: -104 @ 2.4 kBaud, -99 @ 10 k, -89 @ 250 k MSK, -83 @ 500 k): https://www.ti.com/lit/gpn/CC2500
11. Schiller, Bender et al., "Drone Security and the Mysterious Case of DJI's DroneID", NDSS 2023: https://www.ndss-symposium.org/ndss-paper/drone-security-and-the-mysterious-case-of-djis-droneid/
12. ETSI EN 300 394-1 (TETRA conformance, radio; reference sensitivity clause): https://www.etsi.org/deliver/etsi_en\300300_300399\30039401\03.01.01_60\en_30039401v030101p.pdf
13. Zhang et al., "Improved Cell Search and Initial Synchronization Using PSS in LTE" (90 % in 55 ms at -10 dB): https://pure.bit.edu.cn/en/publications/improved-cell-search-and-initial-synchronization-using-pss-in-lte
14. "A Low-Complexity Detection Algorithm for the PSS in LTE": https://arxiv.org/pdf/1511.07316
15. "Design and Performance Analysis of Hardware Realization of 3GPP Physical Layer for 5G Cell Search" (PSS Pd vs SNR -16…+8 dB): https://arxiv.org/pdf/2211.12072
16. US patent 10411940 (PBCH DMRS SSB-index detection ≈ 0.2 % error at -6 dB; PBCH 1 % BLER not reached at -6 dB): https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/10411940
17. MathWorks, NR Synchronization Procedures: https://mathworks.com/help/5g/examples/NR-Synchronization-Procedures.html
18. Harman, MIT LL 1998, Mode S/1090 receiver techniques (DMTL 6 dB below the preamble): https://archive.ll.mit.edu/mission/aviation/publications/publication-files/ms-papers/Harman_1998_DASC_MS-13181_WW-18698.pdf
19. ITU-R M.2084 (AIS -107 dBm at 20 % PER min, -109 typical): https://www.itu.int/dms_pub/itu-r/opb/rep/R-REP-M.2084-2007-PDF-E.pdf
20. ITU-R M.2519-0 (AIS sensitivity ≈ C/(N+I) 10 dB): https://www.itu.int/dms_pub/itu-r/opb/rep/R-REP-M.2519-2022-PDF-E.pdf
21. MITRE, GPS L1 C/A Signal Acquisition Analysis (28.7 dB-Hz at the correlator with 1 ms coherent): https://mitre.org/sites/default/files/pdf/06_1183.pdf ; high-sensitivity acquisition: https://iris.polito.it/retrieve/handle/11583/2487019/55828/InTech-High_sensitivity_techniques_for_gnss_signal_acquisition.pdf
22. ETSI EN 300 744 (DVB-T; required C/N for QEF, TPS): https://www.etsi.org/deliver/etsi_en/300700_300799/300744/01.06.02_60/en_300744v010602p.pdf
23. Albersheim's equation (single/multi-pulse detection SNR): https://en.wikipedia.org/wiki/Albersheim%27s_equation
24. Tandra & Sahai, "SNR Walls for Signal Detection", IEEE JSTSP 2008: https://ieeexplore.ieee.org/document/4453890
