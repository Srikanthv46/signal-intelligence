# rc_link — LoRa / ExpressLRS, GFSK/FSK RC links, BLE advertising, 2 Mb/s ESB-like links, 1.3 Mb/s FLRC links

**Detects**
- LoRa / ExpressLRS CSS packets;
- GFSK/FSK frequency-hopping RC and telemetry links (FrSky-like, ELRS FLRC/GFSK-like);
- 1 Mb/s GFSK bursts (BLE);
- 2 Mb/s GFSK packets of the Enhanced ShockBurst family (nRF24 / nRF52 ESB and clones: wireless mice,
  keyboards, game controllers, toy RC), "2.4 GHz GFSK link (ESB-like, 2 Mb/s)".
- Semtech FLRC 1.3 Mb/s packets (SX1280 / SX1281-class two-way FHSS links), "Semtech FLRC link (1.3 Mb/s,
  SX1280-class)" with CRC-32 0xF4ACFB13 verified frames, or "Semtech FLRC-like link (1.3 Mb/s)" without.

**Decodes**
- **LoRa:** SF, BW, preamble and payload length; for explicit-header packets also the payload (`lora_phy.py`):
  length, coding rate, CRC-16, the sync word (0x12 private, 0x34 LoRaWAN, 0x2B Meshtastic), and the plain header
  fields of LoRaWAN (message type, DevAddr, FCnt, FPort; JoinEUI/DevEUI of a join request) and Meshtastic
  (sender, destination, packet id, hop limit). Their encrypted payloads are left as they are. `success` when the
  CRC passes.
- **LoRa SF5 (SX126x), implicit header** (`lora_phy.decode_sf5_implicit`): the SFD is followed by 2 extra symbols;
  the first block is CR 4/8 at the full SF (5 nibbles of payload, no reduced rate); then blocks of 4+CR symbols. The
  length and CR are not on air: every (CR, length) whose symbol count is within ±8 of the walked packet is tried and
  only a CRC-16 pass without an uncorrectable FEC error is kept (~36 hypotheses, false pass ~5e-4); two passing
  payloads -> nothing; a last block of zero nibbles (valid at every CR) -> `cr_ambiguous`. Measured on the bench
  (2026-10-19, 890.03 MHz telemetry link: 12/12 packets CRC-valid, and `synth.lora_sf5_implicit_symbols`
  re-encodes each payload to the exact on-air symbols). Explicit-header SF5 and SF6 are not verified and not decoded.
- **Bands:** the full receiver runs when the capture touches an RC band (ISM 433 / 865 / 2.4 GHz, 915–925 MHz);
  a capture that touches none of them but 860–930 MHz runs the LoRa scan only, on sub-bands centred in 860–930 MHz
  (`plugin.LORA_HZ`, `detect(..., {"lora_only": (lo, hi)})`): EU868, FCC915 drone links and off-band telemetry
  radios (the live SF5 link at 890 MHz) sit in GSM/LTE bands, where the FSK detector would mistake uplink bursts
  for RC links.
- **902–928 MHz (PLAN I5):** this band is not delicensed in India (only 865–867 MHz is), yet 915 MHz ExpressLRS
  is bought for Indian military drones. An emission centred in 902–928 MHz gets `fields.band_note` and the same
  note in its evidence (`plugin.BAND_NOTE_915`); the label does not change.
- **ExpressLRS 2.4 GHz payloads are not decoded:** ELRS sets the SX1280 to the long-interleaving coding rates
  (`SX1280_LORA_CR_LI_4_8` / `4_6`, ExpressLRS `common.cpp`), whose interleaver Semtech does not document; the
  standard chain fails even on the reduced-rate first block (bench 2026-10-20, `LIVE_ELRS_2G4_2440MHz`).
- **BLE advertising:** access address 0x8E89BED6, de-whitening and CRC-24, giving the PDU type and advertiser
  address (`success` when the CRC passes). Without a CRC a 1 Mb/s GFSK burst is "Bluetooth LE advertising-like"
  only on channels 37/38/39 (2402/2426/2480 MHz ± 0.35 MHz); elsewhere it is "Bluetooth (BLE/BR)-like", a BLE
  data channel or a BR/EDR hop (live 2026-10-16, `testdata/live/LIVE_ISM_2452MHz`: 4 hops at 2463–2472 MHz were
  "advertising-like"). The modulation index measured on CRC-valid adverts spans 0.27–0.65, so it cannot tell
  BLE (h 0.5) from BR (h 0.32).
- **Pelikan RC (proven, 2026-12-19, `pelikan.py`; bench/pelikan_2417):** an AMICCOM A7105 link at 2-FSK 250 kb/s
  (~±190 kHz, h ≈ 1.5), channels 2400 + 0.5 ch MHz. A 0.55–1.1 ms, 0.4–1.1 MHz-wide 2.4 GHz burst with a measured
  deviation of 40–280 kHz (a mostly-zero payload reads ~65 kHz) and no AFHDS / Hubsan / XN297 / BLE decode is sliced
  ±440 kHz at 8 samples/bit (`demod_bits_mid`, two-level threshold) and searched for the 32-bit ID code 0x06230623
  (≤ 3 bit errors, after ≥ 6 of 7 alternating bits). The bytes after it must be a known packet whose sums all pass:
  channels (15 bytes, 0x15, sums of bytes 0–7 and 0–13), SCX24 (14 bytes, 0x11) or bind (10 bytes) → label `pelikan`,
  "Pelikan RC (A7105)", TX ID, channels (10-bit, 153 / 512 / 871 = −100 / 0 / +100 %), hop index, packet counter,
  A7105 channel; `fields.pelikan` merges a link's packets (variant Pro when a packet counter is > 0: Pro hops every
  5 packets, Lite every packet). The burst's `symbol_rate` is the protocol's 250 kb/s (the measured one, 0.25–1 MBd
  on the live packets, is kept as `symbol_rate_measured`). Frame format from the DIY-Multiprotocol project
  (`Pelikan_a7105.ino`, GPL, read as a reference only). Live: 4/4 packets with both sums, 0 ID-code bit errors, one of
  them under a Wi-Fi OFDM burst. Not covered: Pelikan Lite after binding (per-TX ID code), the hop-table derivation.
- **BLE connections (research, 2026-12-17, `ble_conn.py`; live OLEE2 2440 MHz captures):** a ~1 Mbaud burst on a
  data channel (2404–2478 MHz, 2 MHz raster, not 2426) with no other decode is sliced +-0.75 MHz at 8 samples/bit.
  A candidate needs >= 7 alternating preamble bits running into a valid access address (not 0x8E89BED6, <= 6 equal
  bits in a row) and a de-whitened header (channel index) whose LLID is valid and whose length ends the packet
  0–24 bits before the cut burst does. The CRCInit is recovered from each packet by running the CRC-24 backwards
  (Ryan, WOOT 2013), as read and with the last CRC bit flipped (the ramp-down can flip it). Candidates are claimed
  only jointly (`verify_links`): >= 2 packets of distinct content sharing the access address and one CRCInit ->
  label `ble_connection`, "Bluetooth LE connection (AA …)", `fields.ble_connection` (access addresses, CRCInits,
  channel indices, packets, empty PDUs), one signal per data channel. Live: a central / peripheral exchange on
  2422 MHz, AA 0x50654AAD, CRCInit 0xADF3B1, two empty PDUs 134 us apart, NESN 0 -> 1. Not read: LE 2M / Coded data
  packets, encrypted payloads, the hop pattern (needs the connection request).
- **Low-SNR BLE decoding (research, 2026-10-21, PLAN L1; `gfsk_coherent.py`, bench `bench/ble_lowsnr`):** at
  8 samples/bit the coherent detector runs first and the hard-decision slicer is the fallback (for the other 39
  whitening channels, i.e. shifted frequency labels).
  1. The access address is found by soft correlation of the one-bit differential phase; the bit timing comes from
     the peak of |Im z[n+T] z*[n]|.
  2. First pass: differential decisions, then h = the value whose modulation-removed products are most coherent
     (per-bit ISI table).
  3. Laurent C0 matched filter. The h walk and the matched-filter ISI are removed; s_k = r_k^2 (-1)^(k+1) is then a
     tone at twice the carrier offset. Its frequency track comes from segment FFT peaks (8, 4, 1 segments, quadratic
     fit): carrier offset plus drift. Phase from a ±16-bit moving sum; decisions on each symbol's axis. Two
     iterations.
  4. CRC-24 Chase correction: up to 3 b-symbol flips (each flips 2 adjacent bits) among the 16 least reliable, plus
     the last symbol; the length field is never flipped.
  - Bit errors at 8 dB in-band SNR: 2e-4, against 2.3e-2 (one-bit differential) and 5e-2 (old slicer).
  - It holds for h 0.45–0.55 and drift up to 100 Hz/µs: ≤ 2.3e-3 at 8 dB.
  - Remote ID adverts decode at **8 dB** (1000-bit message pack) and **6 dB** (376-bit BLE 4 advert); the old
    slicer needed 12 dB.
  - Cost: 5–11 ms per advert in Python, against ~100 ms for the slicer's 16 passes.
  - Decoded keys: `demod` "coherent", `bit_corrections`, `aa_bit_errors`, `mod_index` (measured h, a transmitter
    property), `aa_ncorr`. Plugin field `ble_coherent` (adverts, corrections, median h); tagged research
    (`ble_coherent_demod`).
  - A 2.4 GHz burst 0.5–2.5 MHz wide and ≥ 120 µs long with no measurable symbol rate (below ~6 dB slice SNR) gets
    one coherent attempt too. Nothing is reported without the CRC.
  - Not yet: combining repeated adverts (the counter byte changes between them).

- **FLRC links (`flrc.py`, bench `bench/flrc_1m3`):** 1.3 Mb/s GMSK (FLRC_BR_1_300_BW_1_2), no FEC, no whitening. The
  frame starts after the 0xAA preamble (32-bit sync on bits 4..35). Packets whose sync words differ by ≤ 2 bits form
  one link; per sync word (node) the CRC-32 (poly 0xF4ACFB13, MSB first) end E is the span where the most distinct
  packets share K = CRC0(m[:E]) ^ m[E:E+32]. Unlike ESB, several seeds per node are allowed (the bench link uses 2
  per direction); a packet is verified when another distinct packet shares its K. Fields per packet: `sync_hex`,
  `crc_ok`, `crc_span_bits`, `crc_init_hex`, `frame_hex`, `crc_hex`; per signal `flrc_link`: packets, CRC-ok count,
  hop channels, dwell period and the nodes (sync, CRC span, seeds, packets per dwell) with a `role_hint`
  ("control-like" = fewer, shorter frames per dwell; "telemetry/video-like" = the other) inferred from the frame
  schedule only. One signal per hop channel (0.5 MHz bins). Before slicing, each 1.2–1.4 Mbaud candidate box is re-cut
  per dwell (±1 MHz at 13 MSps, 10 µs envelope > 4 × floor, runs ≥ 80 µs), so the weak uplink frame beside the strong
  downlink frames is kept; FLRC is tried before the ESB slicer.
  Bench 2026-12-15 (`testdata/live/LIVE_FLRC_1M3_2440MHz`): 20 / 20 packets CRC-valid on 4 channels, dwell 4.90 ms,
  spans 308 (34 B uplink) / 1068 bits (129 B downlink); before, 2 dwells "unknown BPSK-like" and 2 missed. Cost on that
  block (Python): dwell re-cut 0.43 s, slicing 0.08 s, CRC search 0.03 s; nothing on blocks without 1.2–1.4 Mbaud bursts.
- **ESB-like links (`esb.py`):** CRC-16/CCITT verified frames. Products differ in what the CRC covers and how it
  starts (address bytes, a fixed scrambling pattern), so the packets of one link (same 16-bit sync word) are
  checked together: K = CRC0(m[:E]) ^ m[E:E+16] is the same for every valid packet (CRC0 = init 0), so the CRC end
  E is the span where the most packets of distinct content share one K, and the init at the sync word follows
  (I = E inverse register steps of K). `success` for the packets on that CRC (≥ 3 distinct packets, ≥ half the
  link's packets); fields: `sync_hex` (first 32 bits: one per node), `frame_hex`, `crc_hex`, `crc_span_bits`,
  `crc_init_hex`, `node_frame_period_us`, `link_packets_crc_ok`. Fewer than 3 packets: `partial`.

- **Remote ID over BLE (research, 2026-10-21; `research/drone_transmitters/04_telemetry_remoteid.md`):** every
  CRC-valid advert's AD structures are parsed (`core/remote_id.parse_ble_ad`: flags, local name, manufacturer company
  ID, 16-bit UUIDs, TX power, appearance, service data).
  - Service Data with UUID 0xFFFA and app code 0x0D carries ASTM F3411 (`[counter][message | message pack]`). It is
    parsed by `core/remote_id.parse_odid`, shared with the Wi-Fi Beacon transport.
  - The signal is labelled "Drone Remote ID (Bluetooth LE, <PDU>)". Fields: `remote_id` (merged over the adverts),
    `remote_id_adverts`, `uas_id`, `ble_ad`.
  - **Synthetic results** (`python/tests/test_remote_id_ble.py`, `test_gfsk_coherent.py`; synth `ble_adv_burst` /
    `remote_id_adv_data`): full decode at 20, 12 and 8 dB SNR per advert (coherent path). Realistic BLE 4 adverts
    (one 25-byte message + counter) decode at 6 dB.
  - **BT5 Long Range (research, 2026-10-22; `ble_coded.py`, bench `bench/ble_coded`,
    `research/drone_transmitters/09_ble_coded_droneid_legacy.md`):** LE Coded PHY.
    - Packet: 80-symbol 00111100 preamble; AA + CI + TERM1 at S=8; PDU + CRC at S=8 or S=2.
    - Code: K=4, rate 1/2 (17 / 13 octal); S=8 mapping 0→0011, 1→1100.
    - Receiver: the coded preamble + coded AA (376 known symbols) by soft correlation, coherent soft symbols
      (`gfsk_coherent`), de-mapping, soft Viterbi, de-whitening, CRC-24.
    - Extended advertising PDUs are parsed: `extended` = AdvMode, AdvA, ADI (DID / SID), AuxPtr (channel, offset,
      PHY), TX power; the AdvData carries the F3411 message pack (transport "Bluetooth LE extended advertising (BT5)").
    - Label "Drone Remote ID (Bluetooth LE Long Range, AUX_ADV_IND)".
    - Pipeline gates:
      - S=8 looks like 500 kBd at ~1 MHz width, so a 2.4 GHz burst with an apparent rate of 0.45–0.55 MHz gets
        a coded attempt.
      - A long box that splits into ≥ 2 pieces (low SNR, or an S=2 block after the S=8 one) gets one decode over
        the whole box.
    - Synthetic results (`tests/test_ble_coded.py`): ADV_EXT_IND + an 8 ms AUX_ADV_IND message pack at 12 and 1 dB
      (S=8), 8 dB (S=2).

- **Protocol candidates (research, 2026-10-21; `protocols.py`, `research/drone_transmitters/03_rc_links.md` /
  `04_telemetry_remoteid.md`):** for FSK-family signals, the median symbol rate, deviation and carrier plus the
  shortest burst spacing (≥ 3 bursts) are matched against a table of RC / telemetry protocols. The output is a ranked
  `protocol_candidates` field, each candidate with matched and conflicting criteria (rate must agree within 5 %).
  - **Protocols:** FrSky D8 / D16 / v2 / LBT, RadioLink, Crossfire 150 Hz, mLRS FSK, FLARM, S-FHSS, HoTT, Hitec,
    ELRS GFSK / FLRC, AFHDS 2A, nRF24 / XN297, OpenLRS-ng, XBee 900HP, and SiK at all 13 air rates (deviation ≈ rate).
  - **Labels unchanged:** the existing `*_like` labels stay as they were.
  - **Known tie:** mLRS FSK vs FLARM (same rate / deviation / band); packet length and period would separate them.

- **SiK telemetry + MAVLink (research, 2026-10-21; `sik.py`, `core/mavlink.py`; `research/drone_transmitters/05_sik_mavlink_details.md`).**
  - **Gate:** a sub-GHz GFSK burst whose rate is within 5 % of a SiK air rate (2…250 kb/s) and whose deviation is
    0.6–1.4 × the rate.
  - **Slice:** re-sliced at 8 samples/bit from the burst start over the longest SiK packet, so a packet split by the
    energy detector still decodes.
  - **Decode:** sync 0x2DD4 after a 1010 preamble, in either polarity; PN9 de-whitening, LSB- or MSB-first per byte;
    NETID, length, data.
  - **Verification:** the MAVLink frames inside must pass X.25 + CRC_EXTRA. Five IBM CRC-16 variants are tried on the
    radio CRC and the matching one is reported, since the seed and bit order are not in any reachable source.
  - **Output:** label "SiK telemetry radio (MAVLink)"; fields `sik` (netid, air rate, whitening, hw_crc_variant,
    packets) and `mavlink` (vehicle type, autopilot, armed, flight mode, position, altitude, home, speeds, battery,
    attitude, status text, radio RSSI).
  - **Synthetic results** (`python/tests/test_sik_telemetry.py`): full decode at 20 / 12 / 9 dB; ~0.5 ms per attempt.
    C++ = Python (`c++/tests/vectors/sik`).
  - **Not decoded:** AES-encrypted links, Manchester mode.
- **SiK / MAVLink at low SNR (research, 2026-12-22; `sik_lowsnr.py`, `detector._sik_weak`).** Plain words first: a weak
  telemetry packet is too faint for the energy detector to cut out cleanly, so we look for its long, faint "hum" in
  the SiK bands, then read its bits with a matched receiver and only report it when its checksums prove it.
  - **Find:** spectrogram of the SiK band (414–490 / 849–935 MHz) at ~6 kHz bins; power over the floor averaged
    over ~1 ms and each air rate's occupied width (all 10 rates 16k–250k); z = (mean − 1) × sqrt(cells) ≥ 7; the
    rate is ranked by the burst's noise-corrected 90 % width (0.68 × (2 dev + rate)), the centre by its power centroid.
    Regions another receiver decoded are skipped.
  - **Sync:** two-tone non-coherent matched filter on a CFO grid ±rate/4 (rate/8 steps), 16 preamble bits + 0x2DD4
    correlated in either polarity (score ≥ 0.45), searched only inside the burst (±1 ms).
  - **Bits:** coherent detection with decision feedback: SiK's deviation ≈ rate (h ≈ 2) keeps the phase continuous,
    so 8 context templates (previous / current / next bit), timing ±1.5 samples, CFO refined from the decision-removed
    products, phase smoothed over ±16 bits (~10× fewer bit errors than non-coherent, ≈ 3 dB).
  - **Checks (never a wrong packet):** the radio CRC-16 (16 conventions; a packet passing only that needs sync score
    ≥ 0.58); **Golay (23,12) ECC=1** (generator 0xC75 checked against SiK's `golay23.h`, soft Chase 5 bits per word) +
    the SiK CRC-16 (0x1021, "123456789" → 0xBEEF); a failing MAVLink frame gets a 12-bit Chase (STX, length and msgid
    never flipped, X.25 tested vectorised) accepted only when the packet's radio CRC then passes. Frames that pass
    their own CRC while the header does not are kept as `frames_only` (NETID null).
  - **Output:** the same `sik_telemetry` emission (features `sik_lowsnr`, `search_z`), times from the sync; the energy
    pieces it covers are dropped. Plugin `sik` adds `ecc_golay`, `packets_radio_crc_ok`, `packets_frames_only`.
  - **Synthetic results (64 kb/s):** decoder alone plain 12 / 12 at 4 dB, Golay 12 / 12 at 2 dB, 10 / 12 at 0 dB;
    rc_link detect on a 61.44 MHz block: whole packet 4 / 4 at 5 dB, 2 full + 2 frames-only at 3 dB, 4 frames-only at
    2 dB; 0 wrong (20,000 random soft sets, 300 noise slices). `python/tests/test_mavlink_lowsnr.py`; C++ = Python
    (`c++/tests/vectors/mavlink_lowsnr`).
  - **Speed:** per 61.44 MHz block overlapping a SiK band ~0.47 s Python (was 0.75 s), ~0.33 s C++ (band slice
    0.14 s, burst finder 0.11 s, decode attempts 0.09 s). The burst finder keeps per-row maxima instead of copying its
    maps, and the sync search runs inside the burst only: same outputs. A fast FFT length for the band slice (−0.1 s)
    moved the spectrogram grid and lost packets at 2–3 dB on 24 seeds, so it was not kept.

**Frequency-label check:** a CRC-valid BLE advert only passes when de-whitened with its true channel index, so
adverts reveal a wrong capture centre-frequency label (`label_check.check_frequency_label`). The pipeline then
re-analyses the snapshot at the corrected frequency.

## How
- **LoRa:** a blind dechirp scan per sub-band (critically sampled, K-symbol coherent FFT), 2.25-downchirp SFD
  verification, a symbol walk, and a match to the ELRS channel grid. The payload chain follows gr-lora_sdr:
  symbol − 1, reduced rate (÷4) in the header block and with LDRO, Gray, diagonal deinterleaving, Hamming
  syndrome correction (4/7, 4/8), the 5-bit header checksum, de-whitening, CRC-16/CCITT. A header without a CRC
  pass is kept only when its symbol count matches the measured burst (the checksum alone passes 1 in 40 random
  implicit-header packets). The two sync symbols must be a sync word's nibbles × 8 (± 1): every real packet in
  testdata reads [8, 16] (0x12). A **preamble-only** report (no SFD confirmed) needs the SFD search window to run
  past the end of the capture, or the SFD itself to be seen with only the payload cut short: a real preamble is
  followed by its SFD. (2026-10-10: these removed 6 "LoRa / ExpressLRS preamble SF6" made of the Pluto's capture
  self-noise at 424–429 MHz, a "LoRa SF6" with sync symbols [0, 5] in the LTE B5 uplink and a "LoRa preamble SF7"
  inside an LTE downlink carrier; all 13 real packets in testdata are unchanged.)
- **GFSK/FSK:**
  - matched-area energy at 3 widths;
  - thresholds k_sigma x 1, 10, 100, 1000 and 10000 (2026-12-17, OLEE2: a 40 dB ESB link's skirts kept it 3.1 MHz
    wide, past the 3 MHz limit, up to 1000x; at 10000x its core is 2.6 MHz and the link decodes);
  - narrowband flank and constant-envelope tests (2026-12-17: a busy flank 0.4–2 MHz out rejects the burst as part of a
    wider signal only if the 0.4 MHz guard between them is busy too; a clipped BLE advert 2.4 MHz below an FLRC hop
    had hidden that hop);
  - instantaneous-frequency clusters for the deviation;
  - symbol rate from transition timing.
- **Rate classes (`FSK_CLASSES`, first match wins, 2.4 GHz rows not applied below 1.5 GHz):** a clean burst
  (constant envelope, clear symbol clock, ≥ 6 dB, ≥ 64 symbols) whose rate and deviation fall in a row gets that
  "-like" label (confidence 0.6). Radio-chip rows added 2026-12-16 (`bench/fsk_rate_table`; they named nothing
  before, or "ExpressLRS-like" at 250 / 325 kb/s): `flrc_1m04_like` 1.02–1.065 MBd (SX1280 FLRC 1.04), `gfsk_800k_like` 770–830 kBd (SX1280 GFSK 0.8),
  `flrc_520k_like` 510–535 kBd (SX1280 FLRC 0.52), `gfsk_400k_like` 385–415 kBd (SX1280 GFSK 0.4), `flrc_325k_like`
  315–335 kBd (SX1280 FLRC 0.325), `gfsk_250k_like` 240–270 kBd (nRF24 / XN297 250k, CC2500 MSK 250k, SX1280 0.25 /
  0.26), `gfsk_125k_like` 120–135 kBd (SX1280 GFSK 0.125, Futaba S-FHSS 128.1k), `fsk_100k_like` 95–105 kBd (FrSky
  D16 LBT). These name the radio class from the
  rate only; several chips share a rate, so all are listed in the label.
- **BLE:** preamble + access address, de-whitening for channels 37/38/39, CRC-24.
- **ESB-like:** a measured 2.4 GHz burst 0.5–3 MHz wide (40 µs – 1.1 ms, ≥ 6 dB) is re-sliced ±1.25 MHz at
  16 MSps from an FFT of the burst ± 50 µs only, cropped to the burst −2 / +6 µs (neighbouring packets would bias
  the threshold); bits at the widest-eye phase; a run of ≥ 14 alternating bits starting in the first 32 bits is
  the preamble (a 16-bit preamble measures 14–15; the bench link sends ~20 lead-in bits). The carrier is the
  discriminator's mid-level (the power centroid wanders ± 0.2 MHz); signals are grouped on the 1 MHz raster. A
  span one bit short of the true one has a signature (K in two classes 0x8810 apart) and is skipped; ties go to
  the shortest span (a fixed bit after the CRC makes E + 1 constant too).
- **Short packets in long boxes:** `fsk_scan`'s 800 µs integration smears a 1 kHz train of ~70–100 µs packets into
  ~870 µs boxes, where `fsk_refine` took the packet's level (75th percentile of the box) for noise and dropped it.
  The level then comes from the 98th percentile, if that is ≥ 4 × the noise (a noise-only box stays below 1.3 ×).

## API (depends on `spectrum_intel.core` only)
```python
from spectrum_intel.receivers.rc_link import detect, check_frequency_label
ems = detect(x, fs, fc)
print(check_frequency_label(ems))    # {"offset_mhz": ..., "suspect": bool, ...} or None
```
`synth.py` generates synthetic LoRa / GFSK links.

## Validation
- `tests/receivers/test_det_rc_link.py`: LoRa and GFSK Pd vs SNR on noise and on real backgrounds. It is long;
  use `--quick --procs 2`.
- `tests/receivers/test_det_lora.py`: payloads byte-exact against gr-lora_sdr's **transmitter** (SF7–SF11, CR
  4/5–4/8, CRC on/off, LDRO, two carrier offsets; `gen_lora_vectors.py` regenerates them under radioconda) and a
  real Pluto packet at 434.0 MHz whose payload gr-lora_sdr's **receiver** decoded (`testdata/lora/`).
- Live 433.92 MHz capture (2026-10-05, 25 × 0.8 s): a SF9/125 kHz, sync 0x12, CR 4/7 device at 434.000 MHz
  sending 18-byte packets; both decoders agree byte for byte. Only SF9 + 0x12 decodes; SF8/SF10 and sync words
  0x34/0x2B give nothing (controls).
- `tests/receivers/test_det_lora.py`: the live SF5 packet (`testdata/live/LIVE_LORA_SF5_890MHz`, exact payload, CR,
  length) and synthetic implicit SF5 packets at every CR (1–101 bytes, carrier offsets, noise). Synthesise SF5 at
  >= 4 MSps: at 2 MSps the chirp wraps alias in-band and the payload peaks drop ~60 % (an artefact of the synth).
- Walk end rule (2026-10-20): a following packet is recognised by `run` repeated symbol values, run = 3 for
  N >= 128, 4 for N = 64, 5 for N = 32 (a 3-run cut about half of all 85-symbol SF5 packets short).
- `synth.lora_packet` sends sync symbols as nibble x 8 at every SF (it used N/16, wrong except at SF7).
- Latency (2026-10-20): SF5 stage-1 threshold `ETA_SF5` = 40 (with 24, DMR/NXDN at 860 MHz gave ~170 false SF5
  candidates per 1.75 s dwell, 12 s of refinement; 40 is still ~-8 dB in-band SNR, SF5 decodes from ~0 dB where
  the stage-1 ratio is >= 108). `lora_refine(cache=)`: candidates of one sub-band share its full-capture slices
  (`_slice` is most of a refinement; 200 -> 87 slices on `LIVE_PMR_860.4MHz`, results bit-identical).
- Latency (2026-12-20, results bit-identical in Python and C++): one refinement keeps a memo of its streams by
  slice centre bin and t_adv (the hypothesis score and each CFO/timing step re-centre on the carrier; inside one bin
  the slice is the same) and of `_sym_spec` per (stream, start) (the score and the first CFO/timing step read the
  same symbols); the preamble profile is computed on first use. C++ also gained an exact vectorised `np::argmax` and
  cached FFT plans for transforms up to 16384 points (`core`). One ELRS 2.4 GHz SF7 packet in a 5 ms block at
  3.84 MSps (Mac M-series, C++): scan 0.77 -> 0.55 ms, refinement + walk 2.7 -> 1.55 ms, decode 0.02 ms; with the
  scan limited to the known carrier (`lora_scan(f_range=)`, +-BW/4) the scan is 0.17 ms, same packet. Python:
  ~16 -> ~12 ms. Still costly in the blind 2^20-sample case (~300 ms per block, C++): the scan over every sub-band
  and SF (~50%) and band slices whose length has a large prime factor (13867 = 7^2 x 283 at 61.44 MSps, Bluestein;
  ~35%).
- Fixed on the way (2026-10-06): payload symbol values were off by N/4 (the payload grid sits 2.25 symbols after
  the SFD, a quarter symbol off the preamble grid); the CFO/timing N/2 ambiguity is now settled by walking both
  hypotheses; a stage-1 window straddling the preamble start no longer loses the packet; preamble-only ghosts one
  BW from a confirmed packet are dropped (2026-12-08, also a weaker copy of the same kind: same SF / BW, carrier within 1.02 BW, over half overlapping in time, preamble correlation >= 4x weaker, `_chirp_ghost`; the ELRS 2.4 GHz bench capture had a walked copy at -BW/2 and a preamble copy at +BW, 7-10x weaker, their own band at the floor; `tests/test_lora_ghost.py`); FSK refinement and the image test work on a local segment (a 2.5 MSps
  block went from 389 s to under 40 s); the BLE decode is tried only on 2.37–2.52 GHz bursts of >= 120 µs (noise
  fragments at 433 MHz triggered 20,000 8-MSps re-slices per block; the P4/Herelink label corrections are
  unchanged); LoRa preamble-only detections were shown as "Bluetooth LE advertising-like" ("preamble" contains
  "ble"); FSK protocol labels need at least 64 symbols (90 µs blips were "SiK-like": 423 per 0.8 s block at 433 MHz,
  now 0). Trade-off, measured with `test_det_rc_link.py --quick`: FrSky-like is labelled from 12.5 dB instead of
  7.5 dB, because below that a packet is measured in 9–22-symbol fragments that rate agreement cannot tell from
  the artifact blips; it is still detected from 5 dB (as `nb_burst`). The other 15 checks are unchanged, and
  "LoRa 2g4_150hz embedded in p4" now passes. The three remaining FAILs (2g4_50hz Pd at −10 dB, ELRS in the
  Herelink capture, cfo_ppm p90 1.76 ppm) fail identically with the previous code.
- GSM bursts are not RC links (2026-10-16): GSM-900 traffic carriers (no FCCH, so the GSM receiver does not claim
  them) gave 554 µs constant-envelope GMSK bursts that the FSK classes labelled "sik_like" (957.0 / 958.0 MHz,
  `testdata/live/LIVE_GSM_958MHz_fsk`). A burst of 1–8 GSM time slots (k × 576.9 µs ± 60 µs) centred on the 200 kHz
  raster (± 15 kHz) inside a GSM-900 / 1800 uplink or downlink band is dropped (`_gsm_burst`). 865–867 MHz and the
  2.4 GHz band are not GSM bands, so RC and telemetry links there are unaffected.
- Label check: corrected the Phantom 4 capture by +20.0 MHz (8 adverts) and the Herelink capture by −10.0 MHz.
- ESB-like links (2026-10-17, `testdata/live/LIVE_ESB2M_2440MHz`, live LO 2440): a 1 kHz link on 2426 / 2450 MHz,
  two nodes 145 µs apart, found and CRC-checked with no per-device setting: CRC end at bit 124, init 0xDD19, frame
  period 999.97 µs; 44 of 47 packets CRC-valid (3 are inside Wi-Fi ch 10). On the bench the same CRC closed 86 of
  88 packets over three blocks. Before: 1–4 MHz `unknown` entries. Synthetic (`tests/test_core.py`): standard nRF
  ESB frames (5-byte address, PCF, CRC init 0xFFFF) give init 0xFFFF at the address and the exact span; random CRC
  fields never pass; a 1 kHz link on one channel for a whole block passes 16/16 at 15 dB in-band SNR, 7/16 at
  12 dB, none at 9 dB (before the box-level fix, a link that stays on one channel for the whole block was lost).

## Radio-chip rate classes (2026-12-16, `bench/fsk_rate_table`)
- **Bench:** synthetic 2.4 GHz FHSS links at every data-sheet rate of SX1280 (FLRC + GFSK), nRF24, CC2500 / A7105
  and BLE 2M, 20 dB, 16 packets each.
- **Measurement accuracy:** the measured rate is within 0.1 % of the true rate; deviation reads ~0.8 × true.
- **Before:**
  - 0.8 / 0.4 / 0.26 / 0.25 / 0.125 Mb/s and 100 kBd → `fsk_unknown`;
  - FLRC 0.325 and nRF24 250k → `elrs_gfsk_like`;
  - FLRC 1.04 → `bluetooth_like`;
  - FLRC 0.52 → `afhds2a_like`.
- **After:** each gets its own row. ELRS 300k, AFHDS 2A, FLRC 0.65 / 1.3 and FrSky D16 are unchanged. Pure
  noise: no labels.
- **Still missed:**
  - 1.6 and 2.6 Mb/s: `_symbol_rate` searches only up to 1.3 MBd, so no rate is measured;
  - 2.0 / 2.08 Mb/s go to the 2 Mb/s ESB slicer (`esb_like_2m`);
  - nRF24 1 Mb/s (±160 kHz) measures a deviation below the Bluetooth row and stays `nb_burst` / `fsk_unknown`.
- **Tests:** `tests/test_fsk_rate_classes.py`; C++ `tests/unit/test_fsk_rate_classes.cpp`.

## Research additions 2026-10-22 (synthetic validation; `schema/capabilities.json` research)
- **ExpressLRS identity:**
  - **2.4 GHz:** the SX1280 inverts IQ when UID[5] bit 0 = 1 (and always while binding) → `elrs_identity`. The
    sub-GHz SX127x driver never inverts.
  - **Sub-GHz SYNC** (`elrs.py`, `lora_phy.decode_implicit`):
    - Implicit-header LoRa payload: the first block is CR 4/8 at reduced rate, then 4+CR blocks. Validated against
      gr-lora_sdr implicit-header packets: SF7–9, CR 4/7 and 4/8, 8 and 13 B (`tests/receivers/gen_lora_implicit.py`,
      `testdata/lora/tx_implicit_*`).
    - OTA4 / OTA8: a SYNC packet's CRC-14 (0x2E57) / CRC-16 (0x3D65) is seeded by its own UID4 / UID5, for OTA
      version 4 or 3 and in binding mode. A pass verifies the packet and gives the hop index, nonce, rate, TLM ratio,
      UID4 / UID5 (+UID3 on 3.x) → `elrs_sync`.
    - Model-match SYNC packets are not searched (they would raise the false-pass rate) and stay unverified.
    - Synthetic: SF7 / 8 / 9 SYNC packets in a capture decode at 10 / 3 / 0 dB (`tests/test_elrs_sync.py`).
    - **Hop recovery** (`elrs.fhss_sequence`, `uid23_candidates`, `recover_hops`; detector post-pass `_elrs_hops`;
      research file 07 §4, PLAN R2d):
      - **Sequence:** seed = UID[2..5] ^ OTA version. The LCG (214013, 2531011, mod 2³¹, output >> 16) shuffles each
        block of `count` entries, whose first entry is the sync channel. It matches a transliteration of the
        reference on 350 seeds (`bench/elrs_fhss/oracle_check.py`).
      - **Search:** each packet after the SYNC gets its nonce from the packet interval and its sequence index from
        the hop interval. UID2 / UID3 are then searched (vectorised; the LCG jumps to each observed block; UID2 bit 7
        never matters).
      - **Domains:** overlapping grids (IN866 inside EU868, AU915 inside FCC915) are all tried with the on-grid
        packets, and a domain is kept when candidates remain.
      - **Output:** `elrs_sync.hop_recovery` = observations, candidate count, the first candidates, the domain, the
        next channels when the candidates agree.
      - **Limit:** one 34 ms block holds few hops, so the UID stays ambiguous (tens of candidates on FCC915);
        several blocks would narrow it.
    - **SF6 (900 200 Hz, PLAN R2e):** the SX127x SF6 first block is reduced-rate as at SF ≥ 7 (SX1276 datasheet, research
      file 12 §6), so `decode_implicit` accepts SF6. gr-lora_sdr SF6 packets (`testdata/lora/tx_implicit_sf6_cr3_len8`)
      decode byte-exact, and a 200 Hz SYNC packet decodes in a capture at 10 dB. The SX126x SF5 / 6 framing (2 extra
      symbols, full-rate first block) is not decoded.
    - **Non-SYNC packets: link-level CRC check** (bench 2026-12-08, `testdata/live/LIVE_ELRS_DUAL150_915MHz`;
      `elrs.crc_init`, `elrs.link_check`, `detector._elrs_link`):
      - RC data, link statistics and data packets seed their CRC with `((UID4 << 8) | UID5) ^ (OTA_VERSION << 8) ^
        nonce`; neither UID nor nonce is on air, so one packet cannot verify itself.
      - The CRC is affine in its seed: for a fixed length the seed that makes a packet pass is unique (14 bits for
        OTA4, since seed bits 14–15 never reach the register; 16 for OTA8), found by inverting a GF(2) matrix.
      - Every FEC-clean (0 detected Hamming errors) non-SYNC decode is a candidate (`features.elrs_ota_candidates`,
        not serialised). Per air mode, ≥ 3 candidates that share the seed's high byte (UID4 ^ version) and whose low
        bytes (UID5 ^ nonce) step with the slot count (+1 per packet interval, TX and RX alike) verify one another.
        Chance: ~2^-6 per extra packet on the high bits plus ~2^-8 on the nonce walk; 0 of 3000 random triples pass.
        The candidates must fill ≥ 3 distinct slots: copies of one packet seen on other carriers at the same time
        (2.4 GHz survey 2026-12-08: up to 9 per slot) are one transmission and count once.
      - Verified packets: `decoded.crc_ok` with `crc_basis: "link"`, `nonce_offset`, `direction`, the packet's
        fields (`ota4_fields`: RC data → 4 × 10-bit channels in µs, switch byte, arm bit; link statistics → uplink
        RSSI 1 / 2, antenna, model match, LQ, diversity, SNR; data → package index and the 5-byte chunk) and one
        shared `link` summary; the plugin reports it as `fields.elrs_link` (+ `packets_here`).
      - **Control vs telemetry** (`role`, `role_certainty`; research/drone_transmitters/23_control_vs_telemetry.md
        Part A, from tx_main / rx_main): the receiver transmits only in slots N % TlmDenom == 0 (TlmDenom 2–128,
        1 = no telemetry) and the handset is silent in those slots.
        - With a CRC-verified SYNC packet of the air mode in the block: its UID + slot nonce predict each packet's
          CRC seed (±1 slot tried), so single packets verify, and the SYNC's ratio code gives every role (certain).
        - Without one: `elrs.slot_roles` tries every UID5 (keeping the slot spacing under the XOR) × TlmDenom and keeps
          the hypotheses with one role per oscillator (carrier ppm groups split > 0.3 ppm; two groups = handset +
          receiver). A packet is `certain` when every surviving hypothesis agrees, else `unknown` (type-0 fields not
          parsed). No oscillator information is needed for some packets: an odd slot is never a receiver slot, and two
          adjacent slots from one radio are both handset slots.
        - `link.tlm_ratio` lists the surviving ratios, `link.role_basis` the reasoning, `link.verified_by` the check.
        - The earlier rule (more packets = handset) labelled the bench capture backwards (TLM 1:2: the receiver sends
          half the packets).
      - Bench: receiver link statistics 917.3 MHz (RSSI −66 / −66 dBm, LQ 100 %), handset RC data 917.3 MHz
        (1500 / 1500 / 2012 / 1500 µs, disarmed; +7.39 vs +6.79 ppm), receiver data 908.3 MHz (CRSF baro altitude);
        seeds 0x27f2 / 0x27f3 / 0x27f4; TLM 1:2.
      - Tests: `tests/test_elrs_link.py` (seed round trip, bench packets, random packets, a synthetic capture).
    - **Dual-band 150 Hz** (`dual_150hz`: LR1121 RATE_LORA_DUAL_150HZ, 900 MHz side SF6 / BW 500 kHz / CR 4/8 /
      preamble 12 / OTA4 / 6.666 ms, hop every 4): in `ELRS_LORA`; only that mode on sub-GHz → model "LR1121 dual-band
      (900 MHz + 2.4 GHz) module" (`decoded` with link-verified packets). The 2.4 GHz side (SF7, CR_LI) is not
      decoded; dual-band 100 Hz 8ch and the sub-GHz SF5 rows are not added (no capture).
- **FLARM beacons** (`flarm.py`; research file 10 §5, PLAN T5): detection and the clear header only.
  - **Gate:** a 100 kchip/s (±6 %) FSK burst with a deviation of 30–70 kHz in 865.5–866.5 or 867.9–868.7 MHz, at least
    128 chips long → ±150 kHz slice at 8 samples per chip.
  - **Decode:** Manchester pairs (01 → 1, 10 → 0), sync F5 31 FA B6 (≤ 2 bit errors; it matches the published
    Manchester bytes 55 99 A5 A9 55 66 65 96), then the 24-bit radio ID (little-endian) and the address type.
  - **Reliability:** no CRC verifies the header, so the ID is reported only when its 32 bits have no Manchester
    violation (a single chip error always shows as 00 / 11). Every phase, polarity and pair alignment is tried and
    the hit with the fewest violations wins. The obfuscated payload is not decoded.
  - **Results:** synthetic (`tests/test_flarm.py`): ID 40/40 at 10 dB, 39/40 at 6 dB, 3/40 at 3 dB (detected without
    an ID otherwise); never a wrong ID; 0.5 ms per burst.
- **mLRS** (`mlrs.py`; research file 12 §1, PLAN R3 / T6):
  - **Identification:** a LoRa burst with preamble 12 (±3), normal IQ and a payload length near 91 bytes for its SF / BW
    (`_mlrs_match`; the SX127x formula, ±10 % + 4 symbols for the SX126x / SX1280 framings) → `mlrs_like_lora_…`.
    ExpressLRS sub-GHz uses preamble 8 / 10 and 8 / 13-byte payloads, and inverts IQ for half of the UIDs.
  - **Decode:** the 19 Hz "7x" mode (SF6, SX127x framing) decodes with `lora_phy.decode_implicit` (91 bytes, CR 4/5).
    CRC-16/MCRF4XX over bytes 0–88 is tried with both byte orders and both uplink crc1 coverages, and the passing
    convention is reported → `mlrs_lora_…`, FrameSyncWord (16-bit per-binding ID), status bytes. SX126x SF5 / 6 and the
    SX1280 long interleaving are not decoded.
  - **Results:** synthetic (`tests/test_mlrs.py`): the SF6 frame decodes at 10 dB, burst 22.3 ms (as the firmware's air
    time); the SF5 2.4 GHz frame is identified as mLRS-like.
- **TBS Crossfire 150 Hz** (`crossfire.py`):
  - **Detection:** an 85.1 kBd, ±42.48 kHz FSK burst in 850–935 MHz → 24-bit sync 0x3E6B3E (≤ 2 bit errors) after
    the alternating preamble, either polarity.
  - **Packet read:** 23-byte uplink or 13-byte downlink, raw and PN9 de-whitened (MSB first), plus the 260 kHz grid
    channel and link. The read starts at the piece holding the sync and extends over the longest packet.
  - **Fragmentation:** a fragmented box gets one whole-box attempt.
  - **Limit:** the per-hop CRC init is unknown, so packets are reported but not verified.
  - **Results:** label "TBS Crossfire-like (150 Hz FSK, sync 0x3E6B3E)", field `crossfire`; synthetic 3/3 packets
    at 20 and 12 dB (≤ 3 bit errors at 12 dB).
- **FrSky D8 / D16, ACCST** (`cc2500.py`; research file 10, PLAN R6a):
  - **Gate:** a 2.37–2.52 GHz FSK burst whose rate is within 8 % of 31.04 k (D8), 70 k (D16 v1), 76.97 k (D16 v2) or
    99.98 k (D16 LBT) and whose deviation is 15–95 kHz → re-slice at 8 samples / bit, read over the longest packet.
  - **Identification:** CC2500 sync (D16 0xD391D391 tried first, then D8 0xD391; ≤ 2 bit errors, either polarity,
    after the preamble), length byte (D8 0x11; D16 0x1D or LBT 0x20), CRC. D8: hardware CRC-16 0x8005 / 0xFFFF over
    length + payload. D16: software CRC (reflected-0x1021 table applied MSB first, seed 0) over bytes 3 … L−3; v2
    adds the hardware CRC after it. Every timing phase and hit is tried; the first CRC pass wins.
  - **Output:** variant (D8, D16 v1 / v2 / LBT v1), TX ID (bytes 1–2), packet bytes → label `frsky_d8` / `frsky_d16`,
    pretty "FrSky D16 v2 (ACCST)" ("FrSky D16-like" without a CRC pass), field `frsky` (packets, CRC passes,
    variants, TX IDs). An exact 32-bit D16 sync with another length is reported as a sync-only match.
  - **Results:** synthetic, `tests/test_frsky.py`: 20/20 down to 8 dB (D16 18–19/20), 14/20 at 6 dB; 0.2–0.4 ms per
    burst; noise gives nothing. Not yet seen on a real FrSky transmitter.
- **FlySky AFHDS 2A, A7105** (`afhds2a.py`; research file 10 §3, PLAN R7):
  - **Gate:** a 2.37–2.52 GHz FSK burst at 450–550 kBd with 120–260 kHz deviation, ≥ 64 symbols, not claimed by
    BLE → re-slice at 4 MHz, read over the longest packet (32 + 32 + 560 bits).
  - **Identification:** the 32-bit ID code 0x5475C52A after the preamble, ≤ 3 bit errors (the chip's own tolerance),
    either polarity → label `afhds2a_id`, "FlySky AFHDS 2A-like (A7105 ID code)".
  - **Decode:** 38 payload bytes + CRC-16, (7,4) Hamming per nibble. **Verified on a live link (bench
    `bench/afhds2a_live`, 2026-12-16, `testdata/live/LIVE_AFHDS2A_2440MHz`):** layout "a7105" (data bits d3 d2 d1 d0
    first, then p0 = d3^d2^d1, p1 = d2^d1^d0, p2 = d3^d2^d0; high nibble first), CRC-16 poly 0x1021 init 0x1D0F
    (CRC-16/AUG-CCITT) over the 38 bytes, big-endian; that convention is tried first and reported with
    `convention_verified: true`. Sticks packets (0x58 / 0x56) give 14 channels as uint16 LE, low 12 bits = µs
    (`channels_us`; the high nibble of the last channels counts). The other layouts / CRC variants stay as fallbacks; a decode is reported
    only on a CRC pass with a known packet type (0x58 / 0x56 / 0xAA / 0xAC / 0xBB / 0xBC) and names the convention
    that passed → label `afhds2a`, "FlySky AFHDS 2A (A7105)", packet type, TX ID (bytes 1–4), RX ID (bytes 5–8,
    FF×4 = binding), FEC corrections; field `afhds2a`.
  - **Results:** synthetic (`tests/test_afhds2a.py`): decode 20/20 at 12 dB, 16–20/20 at 8 dB; 0.3–0.8 ms per burst;
    noise gives nothing. Live (29 OLEE snapshots, 2026-12-15, folder label wrong): 131 hops CRC-verified (TX ID
    1bb24477, RX ID 75e3b241, sticks 1499 / 1499 / 1476 / 1502 / 1000 / 1000 / 1500 × 8 µs, packets every ~3.85 ms),
    49 ID-only (demodulation bit errors); one 0xAA receiver telemetry packet also passes the CRC.
- **XN297 toy drones and Bayang** (`xn297.py`; research file 10 §4, PLAN R8):
  - **Gates:** the 1 Mb/s 2.4 GHz branch when BLE does not decode. Also any undecoded constant-envelope 2.4 GHz burst
    of 100–600 µs and 0.3–1.6 MHz, because the symbol-rate estimate fails at h ≈ 0.3 (one attempt, ~0.2 ms).
  - **Decode:** prefix 0x710F55 (≤ 1 bit error, either polarity), then the 5-byte address (reverse byte order,
    scrambled) and the 15-byte payload (bit-reversed, scrambled). The scramble table comes from a 7-bit Fibonacci LFSR
    (taps 6 and 2, seed 0x71). It was found independently: it reproduces the published start E3 B1 4B EA 85 BC E5 66.
  - **Verification:** Bayang verifies itself (header A1–A6 / 0x53, byte 14 = 8-bit sum) → label `bayang`, "Bayang
    (XN297)". Bind packets give the TX ID and 4 hop channels; data packets give the sticks and flags. The CRC length
    constant is unverified, so `crc_residual` is reported; it should be the same for every packet of one length.
    **Measured constant (bench `bench/xn297_2462`, 2026-12-16):** a live 2462 / 2468 MHz XN297 link (4-byte address
    50367094, 15-byte payload, ~200 µs carrier lead-in before the prefix) gives residual 0x3917 over 19 CRC-covered
    bytes on 8 packets with different payloads (`CRC_XOR`). A packet that meets it → label `xn297`, "XN297 link (CRC
    ok)", status success, address, payload (`crc_ok`, `payloads` in field `xn297`); the payload protocol is unknown.
    Another payload protocol → `xn297_like` with the address (5-byte reading).
  - **Demodulation (PLAN L1c):** first the phase change over each whole bit (CPFSK at h ≈ 0.3), at every timing
    phase, with the decision level set from the 24 known prefix bits; then the discriminator slicer as a fallback.
  - **Results:** synthetic (`tests/test_xn297.py`): clean 20/20; 40/38/30/10 of 40 at 9/7/5/3 dB in 8 MHz (≈ +7 dB
    in-band). The half-bit slicer alone gave 38/33/10/1. 0.3 ms per packet, 0.7 ms per noise burst.
- **IEEE 802.15.4, XBee / Zigbee** (`ieee802154.py`; research file 10 §6, PLAN T4):
  - **Gate:** a 2.4 GHz burst on an 802.15.4 channel (2405 + 5k MHz, ±300 kHz), 1.2–4 MHz wide, ≥ 250 µs, ≥ 3 dB. It
    is tried before the 2 Mb/s ESB slicer; a frame found there skips ESB.
  - **Receiver:** a ±1.6 MHz slice at 8 MHz (4 samples per chip). The FM discriminator is summed over each chip. The
    16 symbol templates are made by modulating each 32-chip sequence (half-sine O-QPSK) through the same
    discriminator, so no analytic MSK sign rule is assumed. Timing comes from the preamble template, then the SFD
    (symbols 7, A), the PHR length and the symbols by template correlation.
  - **Output:** FCS CRC-16 KERMIT pass → label `ieee802154`, MAC header (frame type, sequence, PAN IDs, addresses);
    a 64-bit address with the Digi OUI 00 13 A2 → vendor "Digi International (XBee)". No CRC pass →
    `ieee802154_like`. Field `ieee802154` (frames, CRC passes, channels, PANs, addresses, vendors); model block
    (XBee 802.15.4 / Zigbee 3.0 / DigiMesh share the PHY → unresolved).
  - **Results:** synthetic (`tests/test_ieee802154.py`): 10/10 frames down to ~7 dB in-band, 8/10 at ~4 dB; 0.7 ms per
    frame; 3/3 XBee frames through `detect` at 12 dB.
- **Blind frame structure of any other FSK packet** (`fsk_frame.py`; PLAN F1):
  - **Gate:** an FSK burst with a symbol rate of 20 kBd–1.2 MBd and a deviation, ≥ 10 dB, long enough for 12 + 32 + 16
    bits, that no protocol decoder (BLE, SiK, Crossfire, FrSky) claimed.
  - **Method:** hard decisions at 8 samples / bit at every timing phase; the longest alternating run near the start is
    the preamble. The run can absorb the sync word's first bits when they continue the alternation, so the 32-bit
    candidate may start a few bits into the sync word.
  - **Output:** `features.frame` = preamble bits, last preamble bit, 32-bit sync candidate, payload bits; `known_sync`
    when a published sync word (FrSky D16 / D8, A7105 ID code, Crossfire, SiK) is found within ±4 bits of the
    preamble end, either polarity (≤ 1 bit error for 24 / 32-bit words, exact for 16-bit). Per signal, field
    `fsk_frame`: packets, the top four 24-bit sync candidates with counts, preamble lengths, known sync names.
  - **Results:** synthetic (`tests/test_fsk_frame.py`): the same unknown sync gives the same 24-bit candidate on 3/3
    hops; the A7105 ID code is named at 18 dB. Nothing is decoded or verified ("-like" names only).
- **Catch-all for unknown FSK control / telemetry links** (2026-12-19, after the Pelikan miss; research):
  - **Why:** a Pelikan RC link (a RadioMaster Boxer mode) stayed "unknown": no decoder existed, and the generic path
    failed. Its packets sit mostly on one tone (h ≈ 1.5, payload mostly zero bits), so the median split of the
    discriminator put the threshold on that tone, and noise crossings hid the symbol clock (concentration 0.13–0.48
    at 27 dB → `nb_burst`).
  - **Fixes:** (1) `_symbol_rate` retries at the midpoint of the two tone clusters when the median gives no clear clock
    (< 0.5); balanced packets never reach the retry. (2) `fsk_frame` slices bits at the tone midpoint
    (`sik.demod_bits_mid`), knows the A7105 ID codes (Pelikan, Height, MJX Bugs bind, Hubsan bind, Kyosho Hype bind,
    WFLY2 bind; research file 19 section 6.2) and searches a 32-bit ID code in every timing phase within 12 bits of
    the preamble end, or 8–72 bits in when no preamble run is found (≤ 1 bit error after an alternating byte).
    (3) `fsk_refine`: at 2.4 GHz a box measured only as narrow pieces (< 300 kHz; ≥ 3, or none with a clear clock) is
    measured again in a ±500 kHz first slice (one tone of a high-h packet), kept when it gives fewer, cleaner pieces.
    (4) The local noise floor takes the 20th percentile when it is under half the median (a dense packet train on the
    same channel, e.g. Kyosho Hype bind 0.83 ms every 1.42 ms). (5) `gfsk_250k_like` accepts deviation up to 260 kHz;
    `afhds2a_like` is named "500 kb/s FSK link-like (A7105-class: …)", not FlySky. (6) An AFHDS 2A ID-code-only hit
    (no CRC) is dropped when the blind frame finds a different published A7105 ID code (a synthetic WFLY2 bind
    packet matched 0x5475C52A with 3 errors). (7) `protocols.py`: 11 A7105 rows; the plugin reports
    `packet_interval_ms` and appends ", sync word <name>" to a rate-class label when one known sync word is found.
  - **Results:** synthetic (`tests/receivers/test_fsk_catchall.py`): Height 21/21, Bugs bind 6/6, Hype bind 17–19/22,
    WFLY2 bind 9/9 packets named with their ID codes (15 dB); weak 10 dB Pelikan-like 3–4/4; no false AFHDS claim.
    Live `LIVE_PELIKAN_2417MHz` with the Pelikan decoder off: "250 kb/s FSK link-like (…), sync word Pelikan-like
    (A7105 ID code)", 7.98 ms, top candidate Pelikan Pro (A7105). Phantom 4 (`vectors/rc_link`): every named label
    unchanged. `vectors/rc_more`: an MJXQ toy packet that was missed is now decoded, and an AFHDS 1 packet's TX ID is
    now right. Cost: `detect_fsk` +8 % on the busy Phantom 4 block (9.0 → 9.7 s), +2.5 % on the Pelikan capture.
  - **Not covered:** real captures of Height / Bugs / Hype / WFLY2 / Joysway (only synthetic); their payloads are not
    decoded; Joysway (ID top byte 0xF8 only) and WFLY2 / Bugs data packets (per-TX ID codes) are named only by rate.


## Market-gap batch 2026-10-22 (PLAN G2-G6; synthetic validation, `schema/capabilities.json` research)
Specs from research file 14 (DIY Multiprotocol / ExpressLRS sources read as GPL references only; implemented
independently).
- **RadioLink** (`radiolink.py`): CC2500 GFSK 37.99 kBd ±38.09 kHz on f = 2401.99994 + n × 0.3999 MHz; 4 × 0xAA, the
  sync word twice (0xABCD surface / air, 0xBADC DumboRC, 0xABA5 RC4G), PN9-whitened length + payload + CRC-16 (0x8005 /
  0xFFFF). Data packet (33 bytes): header (0x01 surface / 0x21 air, | 0x02 telemetry request), TX ID, 16 × 11-bit
  channels, hop counter, replaced slot, sum checksum; the TX ID's 16-channel hop table (12 i + inc, two LCG shuffles)
  predicts the packet's channel (`hop_check`). Receiver telemetry and RC4G parsed. Detector: a 38 kBd GFSK burst at
  2.4 GHz; the 9.3 ms packet's later pieces join the decoded emission. Model: air → T8FB / T8S, surface → RC4GS V3 /
  RC6GS V3 / RC8X (the AT9S / AT10 protocol is not published).
- **FlySky AFHDS 1** (in `afhds2a.py`): same A7105 PHY and ID code as AFHDS 2A; 21 bytes, no FEC: 0x55 / 0xAA, TX ID
  (LE), 8 channels (µs); reported when a CRC convention passes, or when the header, all channel values and the TX ID's
  hop table (8 × 4 nibble table) containing the measured channel agree ("-like"). TX IDs in the field come from
  CRC-verified packets when there are any.
- **Hubsan** (`hubsan.py`): A7105 2-FSK 100 kb/s ±186 kHz, 12 channels 2410–2465 MHz; the session ID code is read where
  the preamble ends; 16 bytes summing to 0 mod 256 plus a known header and, for data, a model's constant bytes (H107,
  H107 Plus, H301, H501 class). Gated on deviation and burst length (the symbol-rate estimate reads 35–100 kHz at h ≈ 3.7).
- **Toy drones** (`toys.py`): XN297 protocols (MJXQ, CX10, JJRC345, H8_3D, E016H, Potensic) matched on the XN297
  decoder's address + payload (10–21 bytes now read); plain nRF24 (V2x2, SymaX, SymaX X5C) by correlation with the
  fixed address, then nRF CRC-16 over address [+ 9-bit ESB control field] + payload and the protocol checksum. The
  nRF24 path uses a full-bit phase demodulator (an isolated bit is missed by the half-bit discriminator at h ≈ 0.3).
- **ExpressLRS LR1121 GFSK** (`elrs.gfsk_try_decode`): 300 kb/s ±100 kHz, 16-bit 0x55 preamble, sync UID5 UID4, fixed
  OTA4 / OTA8; a SYNC packet verifies itself (CRC with its own UID bytes) and its UID bytes must equal the sync word.
  The whitening bit order is not published: the CC2500-style PN9 bytes and their bit-reversed form are tried.
- **MAVLink over transparent LoRa** (`lora_phy.mavlink_in`): any explicit-header LoRa payload with CRC_EXTRA-verified
  MAVLink frames → "MAVLink over LoRa (transparent serial link)" (Ebyte E22 / E32 / E220-class links). Frames cut at
  the module's packet size are joined: packets with the same SF, BW, sync word and channel (within BW / 4) in time
  order (`_lora_mavlink_streams`, `decoded.mavlink_stream` on the first one when the join finds more frames).
- **ExpressLRS MAVLink link mode** (3.5+, `elrs.mavlink_from_messages`): SYNC `link_mode` from `ota_protocol`;
  stream messages [0xFD handset / 0x12 receiver, count, raw MAVLink] joined across messages, frames verified by their
  own CRC, head and frame direction checked against the slot role (`link.streams[].mavlink_mode`).
- Shared: `sik.demod_bits_mid` / `two_level_threshold` (a 2-means decision level for unbalanced payloads, used by
  Hubsan and the nRF24 toys); decodes of the new protocols found on one piece of a split burst are carried to the
  merged burst (`_CARRY_KEYS`).
- Not covered yet: 250 kb/s XN297 toys, HS6200 / RF2500 toy chips, ELRS Gemini Xrossband pairing (PLAN G3b / G6b).

## Second market-gap batch 2026-10-23 (PLAN G10 / G12; synthetic validation, `schema/capabilities.json` research)
Specs from research files 16 and 17 (DIY Multiprotocol, SoftRF and the OGN tracker read as GPL / unlicensed references
only; the EASA ADS-L spec, TI DN504 and the FANET protocol text as specifications; implemented independently).
- **Graupner HoTT** (`hott.py`): CC2500 MSK 249.94 kBd, sync D391 twice; the CC2500 FEC (K = 4 rate-½ convolutional
  code, 4 × 4 symbol interleaver, terminator 0x0B) decoded by a hard-decision Viterbi that reproduces the TI DN504 test
  vector; PN9 de-whitening; CRC-16. TX packet (50 bytes): hop-table tag (one of 16 tables), hop index, 12 channels in
  0.5 µs, TX ID, RX ID (bind: FA × 5); receiver telemetry (22 bytes, sync 2C6E in "Sync" mode). Both MSK polarities.
- **Hitec Optima / Minima** (`hitec.py`): CC2500 MSK 249.94 kBd, 24-byte preamble, sync word = the TX ID (id3 id2 sent
  twice; bind D391): every 16-bit word sent twice after the preamble is a candidate; PN9, variable length, CRC-16, and
  the sync must equal the TX ID's bytes 3, 2. Data (9 channels, repeat flag), bind (hop table / 2), telemetry.
- **Futaba S-FHSS** (`hitec.py`): CC2500 2-FSK 128.14 kBd ±38 kHz, sync D391 (32 or 16 bits), 13 bytes, no whitening,
  CRC-16 in CC2400 mode (init undocumented: 0xFFFF then 0x0000; the passing one is reported). TX ID, model-hint bytes
  (T8J / T10J / TM-FH), hop index checked against the channel, hop code, 4 × 12-bit channels, command bits.
- **ADS-L SRD-860 M-band** (`adsl.py`): the FLARM PHY with sync F5 72 4B + length; CRC-24 (Mode-S polynomial) over
  header + data; XXTEA with the zero key, 6 rounds (checked against a reference implementation); Traffic fields with the
  spec's exponential encodings (checked against its examples); aircraft category 11–13 = UAS.
- **OGN tracker** (`ogn.py`): the FLARM PHY with sync 0A F3 65 6C; the LDPC (208,160) matrix is not used (unlicensed /
  GPL only): a packet needs zero Manchester violations over all 208 coded bits, the header's even parity and a
  plausible de-whitened position (TEA zero key, 8 loops; checked against a reference implementation): "-like".
- **FANET** (`lora_phy.fanet_parse`): CRC-valid LoRa payloads with sync 0xF1 (the deprecated 0x12 only for a strictly
  valid tracking packet): header, manufacturer + device ID, tracking (aircraft type 7 = UAV, position, altitude, speed,
  climb, heading), name, ground tracking, service position.
- Detector: the FLARM-PHY decoders try a piece of ≥ 40 chips (a packet split into pieces is read from the piece holding
  the preamble + sync; later pieces join the decoded emission); HoTT / Hitec run on 200–310 kBd, 30–110 kHz bursts of
  0.6–4.4 ms at 2.4 GHz, S-FHSS on 100–160 kBd, 20–60 kHz bursts of 0.4–1.9 ms below 2450 MHz.
- Not covered: FrSky R9 (PLAN R4, dropped), DSM / DEVO / M-LINK decode (PLAN R5: timing only), ADS-L O-band.

## Model level (`fields.model`, research, PLAN M5)
`models.py` applies the rules of `research/drone_transmitters/11_model_level_identification.md` §4–5 to what the
detector already decoded or measured. ELRS: the radio chip class from the air mode, plus the domain from the channel
grid. FrSky: the variant (v1 FCC / v2 / LBT = firmware generation or region build). AFHDS 2A, Crossfire: transmitters
differ only in power, so the candidates are listed and the model stays unresolved. SiK: the air-rate set separates
RFD 3.x radios from the 100 mW boards. Tests: `tests/test_drone_models.py`; C++ == Python on `vectors/rc_models`.

## Signal gaps S7 (2026-10-25; research, synthetic validation)

**Bluetooth LE trackers and notable devices** (`core/ble_trackers.py`, called by `core/remote_id.parse_ble_ad`):
byte-level recognizers on a CRC-valid advert's AD structures with strict length / constant checks: Apple Find My
(AirTag, AirPods, Apple devices; battery, maintained), iBeacon, AirPods proximity pairing (model), Apple Continuity,
Samsung SmartTag (state, battery, UWB), Google Find My Device Network (FMDN) and Eddystone, Google Fast Pair, Tile,
Chipolo, Microsoft Swift Pair, IETF DULT. `ad.device` = {vendor, kind, label, tracker, …}; the signal carries
`ble_devices` and an item tracker is labelled "Bluetooth LE tracker (<label>)". No stable identity is recovered: the
trackers broadcast rotating tokens.

**Bluetooth BR/EDR access codes** (`bredr.py`): on a 1 Mb/s GFSK hop that is not a BLE advert (nor XN297 / nRF24),
±0.6 MHz filter, discriminator integrated over one symbol, threshold between its 10th / 90th percentiles, 8 phases,
both polarities; a 64-bit window within 3 bits of the (64,30) BCH codeword of its own LAP (PN 0x83848D96BBCC54FC,
generator 0o260534236651; the LAP 0 and GIAC codewords reproduce the published ones) is an access code (chance
match ~2.5e-5 per burst). Label "Bluetooth BR/EDR (LAP <hex>[, inquiry])" (GIAC / LIAC = inquiry), 0.9, status
`partial`; fields `bredr` {laps, packets, inquiry, max_access_code_errors}. The UAP needs the master clock and
several packets, and the NAP is never sent: no vendor is claimed. Synthetic: 6/6 at 20 dB, 4/6 at 12 dB in-band
(below that the 1 Mb/s rate gate drops the hop, as for BLE); 0 LAPs on random GFSK bursts; ~1 ms per hop. Real: hops in the Phantom 4 testdata capture
(`testdata/DJI_Phantom_4_20251119-182450`) carry BR/EDR access codes that match with 0 bit errors (LAP DA7476,
B4BDD9): Bluetooth Classic devices near the bench.
**EDR packets** (bench 2026-12-16, OLEE captures, `testdata/live/LIVE_AFHDS2A_2440MHz`): the 1 Mb/s GFSK access code +
header is followed by the 2 / 3 Mb/s DPSK payload, so the burst measures ~2 Mbaud and reached the ESB slicer; 16 of
19 "ESB-like" bursts there carried access code E52CDC (0–2 bit errors). An ESB-sliced burst keeps its BR/EDR access
code (found on the 1 Mb/s branch, or by one search on the nearest 1 MHz channel) → `bluetooth_bredr` with
`edr_like: true`, never ESB. The real ESB link (`LIVE_ESB2M_2440MHz`) is unchanged.

## ExpressLRS 2.4 GHz: SX1280 long interleaving (bench 2026-12-08)
- Every ExpressLRS 2.4 GHz LoRa rate uses the SX1280 / LR1121 "long interleaving" coding rates (CR_LI), which Semtech
  does not describe. Measured from signal-vault Pluto captures at 2440 MHz (`bench/elrs_li/`; the fmcomms5 captures
  of that day are not used: their 2^20-sample buffers are not contiguous in time):
  - `extract.py` walks every LoRa packet and keeps its raw symbols; `gf2.py` / `isd.py` measure the GF(2) rank of the
    payload bits over many packets (16-symbol SF7 packets: rank 57 of 97 bit positions, exact over 449 packets) and
    find sparse affine relations; pairs of weight-4 relations sharing 2 bits are the two checks of one Hamming 4/6
    codeword, and their bit positions follow one rule;
  - rule (`lora_phy.decode_li`, inverse `synth.lora_li_symbols`): symbols -> bits as legacy LoRa ((s - 1) mod 2^SF,
    Gray; SF >= 7: the first 8 symbols carry SF-2 bits, SF 5 / 6: 2 leading symbols, then full SF); the frame's coded
    bits are numbered g symbol by symbol, LSB first; codeword c = g mod (2 x bytes), bit k = g // (2 x bytes); legacy
    Hamming 4/5..4/8, bytes low nibble first, legacy whitening;
  - proof: 498 of 499 SF7 packets decode FEC-clean and share one CRC seed byte (0x27, the same link as
    `LIVE_ELRS_DUAL150_915MHz`); SF5 (500 Hz, 333 Hz 8ch), SF6 (250 Hz) and SF8 (50 Hz) packets decode with the same
    rule and seed; every clean packet re-encodes to the exact captured symbols (245 / 245).
- `_elrs_match` uses `lora_phy.n_symbols_li` for 2.4 GHz modes, `_elrs_ota` decodes 2.4 GHz packets with `decode_li`,
  and `_elrs_link` verifies them and gives roles exactly as on 900 MHz. The dual-band 150 Hz rate's 2.4 GHz side
  (`dual_150hz_2g4`: SF7, CR_LI 4/6, 16 symbols, 6.666 ms; the SX1280 150 Hz rate is CR_LI 4/8, 21 symbols) names the
  LR1121 dual-band module (`models.py`).
- `_is_raw_image` no longer tests walked LoRa packets: their parent would itself be a LoRa detection, and raw power
  at the mirror is often another signal (Wi-Fi channels 1-3 at the mirror of 2460 MHz ELRS packets dropped 4 of 5
  real, IQ-inverted packets).
- Tests: `tests/test_elrs_li.py` (bench packets, symbol counts, round trips, a 2.4 GHz link with roles);
  `testdata/live/LIVE_ELRS_DUAL150_2G4_2440MHz`.

## ExpressLRS roles from a single packet (2026-12-08, PLAN CT9; research file 24)
Most snapshots hold fewer than 3 packets of a link, so no link check runs. One FEC-clean OTA4 packet still gives:
- **slot parity:** CRC seed low byte = UID5 ^ N, and UID5 bit 0 = IQ inversion (firmware: both radios invert when
  `UID[5] & 1`). The sign of our `iq_inverted` is measured per mode (`elrs.UID5_BIT0_WHEN_INVERTED`): on the LR1121
  dual-band 2.4 GHz side, inverted ⇔ bit 0 = 0 (34 / 34 links whose nonce walk fixes the bit); since 2026-12-21 the
  same on the SX1280 (every 2.4 GHz LoRa mode). Sub-GHz modes: unmeasured, no single-packet role;
- **role** (`elrs.single_role`): odd slot → control (the receiver sends only when N % TlmDenom == 0); even slot →
  content: link statistics (`link_stats_shaped`: LQ ≤ 100, SNR −80..60 quarter-dB) or a data chunk → telemetry, RC data
  → control (ExpressLRS changes the telemetry ratio while running, so the handset uses even slots too).
- Output: `crc_basis: "single"`, `crc_ok: null`, `role_certainty: "high"`, `role_basis`; listed in
  `elrs_link.packets_here` with `crc_basis`. Inside a verified link the polarity also constrains the UID5 hypotheses,
  and packets the schedule leaves open get the single-packet role ("high").
- Bench (`bench/elrs_li/single.py`, data in `bench/elrs_li/data/`): 240 dual-band packets, no contradiction; the 57
  data chunks are all in even slots with the receiver's carrier ppm.
- `_osc_groups`: two groups only when the largest ppm gap is > 0.3 and > twice the spread inside either side, else
  unknown. A small spread is NOT one oscillator: the receiver follows the handset's frequency (~0.25 ppm apart; the old
  rule labelled 9 telemetry packets control).
- `link_check` counts distinct slots: copies of one packet on other carriers at the same time count once.

## ExpressLRS 2.4 GHz OTA8 and packets cut by the capture end (2026-12-21, bench/elrs_sx1280)
Request: decode every ExpressLRS packet at the user's signal strength (5.5 dB) or weaker, with its role. The user's
capture `20261221_180215_753` held one packet that the pipeline matched to the wrong mode and did not decode.
- **Why it failed:** it is a 13-byte OTA8 packet (SX1280 "100Hz Full", CR_LI 4/8, 32 symbols) and the capture ended
  after 22 symbols. Also, a whole OTA8 packet decoded FEC-clean but was dropped: `_elrs_single` / `_elrs_unverified`
  handled OTA4 only, and a 32 ms block holds at most 3 packets 10 ms apart, so the 3-packet link check rarely runs.
- **Bench** (`bench/elrs_sx1280/`, 270 captures of the 2420MHz_TELEMETRY folder, `walks2420.jsonl` from
  `bench/elrs_li/extract.py`): `decode_li(vals, 7, 8, 13)` is FEC-clean on 167 / 168 packets at SNR ≥ 0 dB and on
  2 of 3 at −9…−3 dB; all share the CRC seed byte 0x27 (the same binding as the dual-band captures). Several
  handsets on the same binding run at once (own nonces, own channels).
- **Slot schedule** (rx_main `HandleSendDataDl`: the receiver sends only when `OtaNonce % TlmDenom == 0`): all 38
  type-1 (DATA) packets sit in slots whose seed low bits are 00, RC packets in all four classes (links with telemetry
  off or sparser). So UID5 bits 1:0 = 00 with `iq_inverted` true: the SX1280 sign equals the LR1121 one, and
  `UID5_BIT0_WHEN_INVERTED` now covers every 2.4 GHz LoRa mode (the SX1280 driver inverts alike at every rate).
- **Single OTA8 roles** (`single_role`): odd slot → control; even slot: data → telemetry; type 0 → **unknown** (OTA8
  RC data reads as plausible link statistics too: bench RC packets give LQ 71, SNR 7.5 dB). Fields: `ota8_fields`
  (OTA.h `OTA_Packet8_s`: RC data = stubbornAck, uplink power level, isHighAux, armed, two 4 × 10-bit channel blocks =
  CRSF / 2 → µs; data / link statistics = package index bits 7:3). The link path gives OTA8 fields too, and an
  unknown-role packet gets both readings.
- **Cut packets** (`lora_phy.decode_li_partial`, `_li_partial`): in long interleaving bit k of every codeword is sent
  before bit k + 1, and bits 0-3 are the data nibble, so the first 4 × (2 × bytes) coded bits (18 of 32 SF7 OTA8
  symbols) hold the whole payload; parity rows 4-6 that arrived check it (no correction). The walk marks `cut` when
  the capture ends while the packet is still on (`cut_by_capture_end`); `_elrs_match` then accepts any longer mode.
  Accepted when ≥ 20 arrived parity bits all pass (`LI_PARTIAL_MIN_CHECKS`: noise passes 16 / 5955 with 6 checks,
  0 with ≥ 20); every clean bench packet cut to 18-31 symbols gives its own bytes (3090 / 3090). Reported:
  `truncated`, `parity_checked`, `data_bits_unchecked`, `codewords_partly_checked` (codewords missing one of their
  parity rows 4-6: two errors in one could cancel), `symbols_present / needed`; role certainty `medium` unless no
  codeword is partly checked. A 4/6 packet is the prefix of a 4/8 one (same data and first two parity rows), so the
  prefix read runs only when no mode decodes whole and clean, and modes reading the same bytes share one candidate.
- **Not done (tried):** re-reading a *whole* packet with FEC errors from its first symbols added 8 bench packets but
  gave one wrong payload in the synthetic sweep at −9 dB (25 data bits had no check); removed.
- **Result:** the user's packet: OTA8 DATA, package index 1, payload 0x51, role telemetry (`medium`: 22 / 32
  symbols). Synthetic sweep (single OTA8 packets in white noise through `detect`, 40 per SNR): detected, decoded and
  role right 40 / 40 at −3 and −5 dB, 39 / 40 at −7 dB, 22 / 40 at −9 dB, 1 / 40 at −11 dB; packets cut after 22 of 32 symbols: 40 / 40 at −3 and −5 dB, 39 / 40 at −7 dB, 19 / 40 at −9 dB (all role `medium`); no wrong payload.
  `decode_li_partial` costs ~70 µs per call (Python), and runs only for cut packets.
- Tests: `tests/test_elrs_ota8.py`; testdata `LIVE_ELRS_OTA8_CUT_2420MHz`, `LIVE_ELRS_OTA8_LINK_2420MHz`.

## ExpressLRS Gemini pairs and unverified packets (2026-12-09, PLAN CT10; bench/elrs_gemini)
A two-radio ExpressLRS transmitter in Gemini mode sends every packet twice at the same instant: on channel i and on
(i + N/2) mod N (firmware `FHSSGeminiFreq`; on ISM2G4, 40 MHz apart).
- Bench (`bench/elrs_gemini/survey.py` + `pairs.py`, the 2440 MHz control-only folder of 2026-12-08): 22 simultaneous
  pairs exactly 40 channels apart. The weaker copy is above in 9 and below in 13, so it is not a receiver spur or a
  reflection (a reflection arrives on the same frequency, microseconds later). Payloads are identical in 18 of 18
  pairs where both decoded. Pairs appear in SF8 (50 Hz) and SF5 (500 Hz) modes.
- `_elrs_gemini` (after `detect_lora`): for each decoded ELRS packet (`_elrs_ota_ok`: verified SYNC or an FEC-clean
  candidate) it looks at the twin channel. If a decodable LoRa packet is already there it is the twin. Otherwise the
  twin is decoded at the first copy's SFD time (`lora_walk.sfd_us`): the blind refine can pick a peak one symbol
  early on a weaker copy and then decode nothing (sample `CONTROL_ONLY_20261208_131655_887`, row "decoded None").
  Both get `gemini_pair_channel`, `gemini_pair_mhz`, `gemini_payload_match`.
- `_elrs_unverified`: an FEC-clean OTA4 packet of one air mode that neither the link check nor the single-packet rule
  covers is shown, not dropped: `crc_basis: "unverified"`, `crc_ok: null`, role / direction unknown; a type-0 packet
  (RC data from the handset or link statistics from the receiver) gets both readings (`as_rc_data`,
  `as_link_statistics`). Every decoded ELRS packet with a twin carries `decoded.gemini`; `elrs_identity.gemini`
  counts the pairs; `elrs_link.packets_here` lists unverified packets with their `gemini`.
- `suppress_images`: two LoRa packets with the same IQ polarity are never image and parent (conjugation flips the
  chirp direction). A Gemini twin lands exactly on the mirror when the centre is midway between the two channels.
- `_elrs_hops`: preamble-only LoRa detections (no carrier) are skipped; they made hop recovery fail next to a SYNC
  packet and stopped rc_link on 18 snapshots of the folder.
- Tests: `tests/test_elrs_gemini.py`; C++ `vectors/elrs_link/capture_gemini.cf32`.

## Control vs telemetry for every protocol (2026-12-08, PLAN CT1-CT6; research-driven)
Every rule comes from `research/drone_transmitters/23_control_vs_telemetry.md` (primary sources: firmware, specs, one
reverse-engineering source for Crossfire). Packets carry `role` (`control` = ground → aircraft, `telemetry` =
aircraft → ground, `unknown`), `role_certainty` (`certain` / `high` / `unknown`) and `role_basis`; the plugin's
protocol fields add `roles` counts (`_add_roles`). Synthetic validation except the ExpressLRS bench capture.
- **ExpressLRS slot schedule** (CT1): see the ExpressLRS section above.
- **CRSF in the ELRS data stream** (CT2, `elrs.ota4_chunk` / `reassemble` / `crsf_frames`, detector `_elrs_streams`):
  per role, the DATA chunks (and the 1 data byte of downlink link statistics) are rejoined in slot order as the
  stubborn receiver does: index 1 starts a message, index 0 ends it, the next index continues it, a repeat (same
  index and bytes) is dropped, a gap or index = max (127 downlink / 14 uplink) ends it incomplete. The buffer is read
  as CRSF frames: sync (an address), length 2–62, type, CRC-8 0xD5 over type..payload when the frame is whole; a cut
  frame keeps the bytes present (`crc_ok` null); the next frame is read only after a CRC-valid one. Direction per
  frame: extended dest 0xEC / 0xC8 → control, 0xEA / 0xEE → telemetry (ELRS routing, certain); GPS 0x02, RPM 0x0C,
  GPS home 0x23 → telemetry (spec, certain); other sensors (0x03, 0x06–0x0A, 0x0E, 0x1E, 0x21) → telemetry (high).
  Decoded: GPS (lat / lon deg, ground speed km/h, heading, altitude m, satellites) and baro altitude (3-byte spec
  form with the packed vertical speed raw, 4-byte ELRS form in cm/s). `link.streams[].messages[].crsf_frames[]`,
  `agrees_with_slot_role`. Bench: one partial baro frame, +0.2 m, telemetry, agrees.
- **Crossfire** (CT3, `crossfire.length_cue` / `packet_role`): mean power over payload bytes 15–21 / bytes 1–11 after
  the sync: ≥ 0.5 → 23 bytes (uplink, control), ≤ 0.1 → 13 bytes (downlink, telemetry), else unknown; the packet bytes
  are read at that length. The channel only corroborates (normal mode < 50 up, ≥ 50 down); RACE keeps one channel both
  ways, CE has no published split, and 915 channels 50–99 are the AU grid (`grid.au_overlap`, link unknown). One
  source (g3gg0): at most "high".
- **MAVLink** (CT4, `core/mavlink.frame_role` / `packet_role`, used by `sik.py`, `lora_phy`, `wifi/mac80211` through
  `summary`): HEARTBEAT type 6 + autopilot 8 → control, certain; a valid autopilot → telemetry, certain; autopilot 8
  without type 6 → unknown (gimbal, camera, companion). Messages the spec sends to the vehicle (70, 76, 75, 80, 69,
  21, 20, 23, 43, 45, 41, 11, 233, 134) → control, high; vehicle-state messages (1, 24, 30, 33, 74, 147, 22, 42, 46,
  62, 65, 35, 36, 27, 29, 245, 87, 49, 242, 148, 162, 178) → telemetry, high; any other frame from sysid 255 →
  control, high (convention); both-way messages → unknown. A packet takes the certain frame's role (else high);
  frames pointing both ways → unknown. `summary` adds `frame_roles` and the combined role.
- **FrSky** (CT5, `cc2500.py`): D16 telemetry length 0x0E is now decoded (same software CRC over bytes 3..; v2 adds
  the hardware CRC): `telemetry` = RSSI | 0x80 or A1, sequence, S.Port byte count + bytes; certain. D16 control
  0x1D / 0x20: certain. D8: unknown (no field separates the directions).
- **HoTT** (`hott.py`): the 22-byte receiver reply is now also tried under sync D391 (2C6E only in Sync mode); 50 bytes
  → control, 22 → telemetry, certain.
- **Hitec** (`hitec.py`): length 0x1A / 0x16 → control, 0x0C / 0x0A → telemetry, certain. **S-FHSS**: control, certain
  (one-way).
- **RadioLink** (`radiolink.py`): 33-byte data → control; 15-byte reply → telemetry, certain under sync 0xABCD when it
  echoes a transmitter header, else high (DumboRC 0xBADC: frames vary); RC4G → control.
- **FlySky** (`afhds2a.py`): AFHDS 2A 0x58 / 0x56 / 0xBB → control, 0xAC → telemetry (certain); 0xAA with byte 9 =
  0xFD → control (high; a receiver may echo it), other 0xAA → telemetry (high); 0xBC → unknown. AFHDS 1 data →
  control (certain), bind → control (high).
- **Pelikan** (`pelikan.py`): every packet → control (high; the link is one-way, no receiver path is known).
- **Hubsan** (`hubsan.py`): 0xE0 / 0xE1 → telemetry, 0x20 / 0x40 / 0xE8 / 0xE9 → control (certain); bind → unknown.
- **Bayang** (`xn297.py`): header 0x85 + the 8-bit sum (Silverware telemetry) is now accepted → telemetry, certain
  (`telemetry_hex`); A1–A6 / 0x53 → control, certain.
- **mLRS** (CT6, `mlrs.frame_role`): status frame_type = bits 4–6 of frame byte 2 (LSB-first bitfields: GCC on ARM;
  not confirmed on a capture, hence "high"): 0 TX and 3 encrypted command → control, 1 RX → telemetry, 2 command →
  unknown, 4–7 undefined → unknown.
- **FrSky R9** (SX1276 LoRa): rule documented only (control 26 / 14 bytes, telemetry 13 bytes with the TX-ID-seeded
  CRC-16, research Part D §4); the library has no R9 decoder.
- **OpenLRSng**: rule documented only (9-byte downlink vs 7 / 11 / 12 / 16 / 17 / 21-byte uplink); the library has no
  OpenLRSng decoder.
- Tests: `tests/test_elrs_link.py` (streams, CRSF), `tests/test_crossfire.py`, `tests/test_sik_telemetry.py`
  (MAVLink roles), `tests/test_rc_roles.py`, `tests/test_mlrs.py`.

## Low SNR (2026-12-23, `research/lowsnr/notes_rc_link.md`)
SNR is in-band (signal power over its on-windows / noise floor in its band, `bench/lowsnr/sweep.py`); a threshold is the lowest level passing in ≥ 2 of 3 noise seeds.
- **LoRa refinement** (`detector._refine_walk` / `_local_peaks`): each preamble / SFD symbol's peak is searched
  within ±max(2, N/16) bins of the bin the current CFO / timing estimate predicts, not over all N bins (at low SNR a
  symbol's global argmax is often a noise bin). Strong packets are unchanged.
- **Sync word only when confident** (`_sync_sure`): the "sync symbols are nibble × 8" test rejects a packet only when
  the sync symbol was read confidently (peak / noise bin > 2 (ln N + 2)); otherwise `sync_word` is null.
- **Payload end** (`_walk_packet`): an 8-symbol moving mean instead of 4 when the preamble tone is below twice the
  noise-only peak (the 4-symbol mean cut weak packets to 1–3 symbols).
- **Copies dropped:** slice-leak ghosts (`_chirp_ghost`, `GHOST_LEAK_BW` 1.5, `GHOST_LEAK_RATIO` 30); squared-chirp
  copies from a receiver nonlinearity (`_nonlinear_copy`, `NL_COPY_DB` 20: same 2^SF/BW, other BW, preamble within
  one symbol of a ≥ 20 dB stronger packet); SF aliases (`_twin_ratio`, `TWIN_MAX` 0.4: an SF s chirp at B read as
  SF s+2 at 2B).
- **FlySky AFHDS 2A soft path** (`afhds2a.try_identify_soft` / `find_id_soft` / `_bit_soft`, `detector._afhds2a_soft`):
  the last 16 preamble bits + the 32-bit ID code (48 known bits) by normalised correlation of the bit-integrated
  discriminator on a ±300 kHz slice (5× fewer bit errors than the old slice at 3 dB), then soft Hamming (7,4) on the
  verified convention and CRC-16. Runs where the symbol rate was measured (replacing a hard result only with a
  CRC-verified packet) and on 2.4 GHz pieces 0.4–1.4 MHz wide, ≥ 100 µs, with no measured rate. An ID-only report
  needs ncorr ≥ 0.80 (noise max 0.74).
- **Pelikan narrow slice** (`_pelikan_narrow`): `pelikan.try_decode` on a ±300 kHz slice when the wide slice fails.
- **Speed (same values):** `fsk_scan` shares the time pass of its box filters between the three widths and stops the
  ascending thresholds at the first one no cell exceeds; `lora_scan` builds its 2×2 bin sums without `np.roll`.
- **Results (synthetic, direct detector call):** SF7 / 812.5 kHz walked to about −12 dB (before about −8), SF5 to
  about −5 / −6 dB (before −4), SF6 / 500 kHz to −9 dB (before −6); no LoRa in 20 noise blocks. AFHDS 2A decoded from
  about 3 dB, ID (-like) from about 0 dB (before 10 / 6 dB). Pelikan 9/10 decoded at 5 dB (3/10 on the old slice).
- **Sweep (live captures + noise), detect / decode before → after:** LoRa SF5 −3 → −6 / 0 → 0 dB; ELRS 900 SF6
  −10 → −10 / 3 → 0 dB; ELRS 2.4 GHz LI −6 → −10 / 3 → 3 dB; ELRS OTA8 decode 0 → −3 dB; AFHDS 2A > 10 → 6 dB both;
  Pelikan, FLRC, ESB, BLE, BR/EDR unchanged. Python 3–20 s, C++ 0.9–3.8 s per block (loaded machine).
- **Real captures:** 9 of 12 rc_link inputs identical; `LIVE_BLE_CONN_2440MHz` gains a CRC-verified AFHDS 2A packet
  (2448.06 MHz) and an AFHDS 2A-like ID (2413.6 MHz).
- **Limits:** payload values at the walk limit are often wrong (no soft payload decoding), so a packet walked at
  −10 dB is detected and measured but its CRC usually fails; the AFHDS 2A soft path uses the verified convention
  only; ESB, FLRC and BLE connection packets keep their `snr_db ≥ 6` gate.
- **Tests:** `tests/test_rc_link_lowsnr.py`, `tests/test_lora_ghost.py`; rc_link-related pytest 851 passed.

## ExpressLRS 2.4 GHz: every air mode, FSK modes, slot timing, soft decoding (2026-12-23, bench/elrs_20261223)
Data: the 2026-12-23 signal-vault Pluto captures `2440MHz_EXPRESSELRS_*` (one capture per folder used for the before /
after runs and the AWGN sweeps; ground truth for all 659 by an independent finder, `bench/elrs_20261223/gt.py`,
`fsk_gt2.py`, `gt_report.py`). One binding throughout: UID4 0x23, UID5 0xF0 (the FSK sync word; the LoRa CRC-seed high
byte 0x27 = UID4 ^ 4 agrees).
- **FSK modes decoded (`elrs.fsk2g4_decode`, `fec_encode`, `fec_decode_soft`, `lr11xx_whitening`).** LR1121
  K1000 / DK500 / DK250 (the folders labelled "BK"): 300 kb/s 2-FSK +-100 kHz; preamble 1010 x 8; sync word = UID5, UID4;
  14 bytes = the 8-byte OTA4 packet Hamming(7,4)-coded (nibble 2i = low nibble of byte i; parity bits 4/5/6 =
  d0^d2^d3, d0^d1^d3, d0^d1^d2) and bit-interleaved (air byte 2r bit j = bit r of codeword j, byte 2r+1 = codewords
  8-15), whitened with x^9 + x^5 + 1 (state 0x100, bit 0 out). Measured, then checked against the firmware facts
  (LR1121.cpp, lib/FEC, read as reference only): all 16 codeword syndromes agree on 33 packets only for this layout, the
  whitening leaves zero corrections, and 3,034 packets carry CRC-14 seeds = the sync word's UID ^ (4 << 8) ^ nonce.
  Since the sync word gives UID5, each packet's slot nonce is exact; bits are read by noncoherent tone energy at the
  preamble's carrier +- deviation; packets of one UID4 whose nonces step with their times (1 ms) verify each other
  (`crc_basis` "link"); a packet alone needs <= 2 FEC changes. Roles (`detector._elrs_fsk_link`): SYNC ratio when present
  (certain), else odd nonce = control (certain), even nonce by content (link statistics / data -> telemetry, RC ->
  control; high). A packet the energy scan missed (merged into a Wi-Fi blob, DVDA pairs on one channel) is found by the
  guided raster search (`_elrs_fsk_guided`: every ISM2G4 channel, discriminator correlation with preamble + the decoded
  sync word, triggered only by a decoded packet in the block).
- **Receiver timing as role evidence (`_elrs_timing_roles`).** The handset's packets sit within +-2 us of its slot grid
  at every LoRa rate (about 2,000 ground-truth packets); the receiver's are timed by the receiver: 100 Hz Full -1.82 ms,
  150 Hz -231 us, 250 Hz -127 us, 333 Hz Full -98 us (5-95 % never inside +-54 us). A link packet the schedule left open
  (OTA8 type 0 in an even slot) or read only from its content is telemetry when >= 40 us off the grid fixed by the
  link's certain-control packets, control when within 10 us (certainty high). FSK modes are not timed (receiver -10 us).
- **Fixed-length read (`_elrs_fixed_length`).** The receiver's telemetry packets start with ~1 ms of weak, smeared
  symbols (PLL settling after its RX -> TX switch): the energy end cut them to 1 symbol and the SFD grid could land one
  symbol early, so strong telemetry packets were reported as preambles only. Now each ExpressLRS 2.4 GHz mode's fixed
  length is read at the walked start and one symbol later (kept on an FEC-clean decode, or by signal span for the soft
  decode).
- **Soft-decision LI decoding (`lora_phy.decode_li_soft`).** Max-log bit LLRs from the walk's per-value de-chirped power
  (`walk["pay_soft"]`, first 64 payload symbols), ML codeword per Hamming block. No error detection of its own: a SYNC
  must pass its CRC; any other soft packet is a candidate only a link (>= 3 packets sharing the CRC seed's UID byte and
  nonce walk) verifies; never the single-packet rules (`_one_candidate`, `_elrs_ota_ok` skip soft candidates).
- Results (ten captures, one per folder; ground truth = independently found, CRC-verified packets): detected 91 -> 106
  and decoded 48 -> 106 of 109; roles right 48 -> 106 (0 wrong; before, the 60 FSK packets had no decode and no role).
  AWGN on the same captures (per-packet in-band SNR, >= 90 % decoded): SF5 -3 -> about -4 dB, SF7 -3 -> about -6.5 dB,
  SF8 -10 dB (unchanged), FSK not decoded -> about +10 dB (detected from +12 -> +10 dB). Noise-only blocks: no
  ExpressLRS or LoRa packet (6 x 2 M samples).
- Limits: the FSK decode needs ~+10 dB in-band (discriminator-correlated preamble; ELRS quotes ~+5 dB); the guided
  search runs only after one FSK packet decoded in the block. A Gemini receiver sends two different telemetry buffers on
  the pair channels (same nonce, both CRC-valid). DK250 / DK500 / K1000 differ only in repetition and SYNC rate_enum: the
  air mode is named only when a SYNC is in the block. rc_link stays at 11-22 s per 2 M-sample block in Python (the
  generic FSK path dominates); not addressed here.

## Box mode (2026-12-24)

`Engine.analyze_box` on one detection box (detector + extractor cut). `RcLinkDecoder.box_signals`:
1. pads the box with pseudo-noise at the box's own floor (`core/boxnoise.noise_padded`): the burst measures
   (`_fsk_refine_at`, `_flrc_dwell`, LoRa) take their noise from before and after the burst, which zeros would set
   to 0 (division by zero, every gate open);
2. runs `detect()` with `box` = the box's span: the box is the one FSK candidate (`detect_fsk(box=...)`; `fsk_scan`'s
   per-bin floor over time is the burst itself in a box);
3. moves every burst to box time (`EmissionReceiver.box_signals`, `box_mode = True`).

| Bursts in the testdata boxes (box = span x1.5) | 61.44 MSps | 122.88 MSps |
|---|---|---|
| BLE adverts, CRC | 55/56 | 56/56 |
| AFHDS 2A, CRC | 10/10 | found 10/10, packet longer than 0.81 ms |
| Pelikan / XN297, CRC | 4/4, 1/1 | 4/4, 1/1 |
| BR/EDR, ESB-like | 38/52, 21/34 | 36/52, 20/34 |
| FLRC 1.3 Mb/s | 18/18 found, "FLRC-like" (CRC found jointly over packets) | same |
| ELRS LoRa | preamble only (packet > box) | 2/16 |

Bluetooth in a box (2026-12-27, Py + C++, box mode only: full-block reports unchanged). Plain words: a short
Bluetooth packet in a box was often thrown away even when it decoded, or never decoded because its band estimate was
off. Two fixes:
- `_bt_box_try`: a 2.4 GHz burst left without a verified decode is decoded on fixed Bluetooth channel slices over
  the whole box (BR/EDR: the nearest 1 MHz channel, `_bredr_try`; LE: the nearest 2 MHz channel, +-0.75 MHz at
  8 samples/bit). On a ~0.15 ms burst the occupied-band estimate (a few 256-point PSD segments) moved 560-906 kHz
  with the box width, and the rate-gated decode attempts followed it.
- `box_code_verified`: the extractor's passband (1.5 x the detection width) trims the packet's spectrum, which
  ripples its envelope, so the constant-envelope gate dropped packets the full block keeps. A BCH-verified BR/EDR
  access code, or an LE advert whose CRC passed on the channel its whitening names (a receiver copy sits elsewhere),
  now wins over the gate in box mode.

Measured burst by burst (each burst the full block proved, cut as a
control detection box, same packet = same advertiser address / LAP): BLE 66 → 73 of 78, BR/EDR 40 → 60 of 66, no wrong
address, none lost; `box_parity.py --lane ctrl` 262/262 identical. ESB bursts are found in boxes (12/12) but proved
only jointly over packets (needs the cross-box collector).

A box tighter than the packet's occupied band (the decoder's own span x1.0) loses BR/EDR and ESB (15 and 11 of the
same bursts): the extractor's filter then cuts into the signal. Not in box mode: joint verification across packets
(FLRC CRC-32 seeds, ESB CRC-16) needs a cross-box collector (not built yet).

## Identity: same transmitter / same link (2026-12-28, schema 1.8.0, Py + C++)

Plain words: a hopping control link sends its packets on many channels. To know that two packets (or two hops, or
the 900 MHz and 2.4 GHz halves of one link) come from the same transmitter, we read an identifier from the packet
itself, and only when the packet's CRC / BCH / checksum passed in that block. We never guess one from the frequency
or the timing.

`spectrum_intel.api.identity.derive(fields, decoder)` (C++ `si::api::derive_identity`, `src/api/identity.cpp`) reads
the summaries this plugin builds in `summarise()` and puts prefixed tokens into the signal's `identifiers`
(`unit_ids`, `link_ids`, `partial_ids`, `configured_ids`). `api.identity_tokens(signal)` (C++ `si::identity_tokens`)
returns them with their scope. Scopes: **unit** = one transmitter; **link** = chosen at binding / pairing or per
connection, >= 16 bits: separates concurrent links, changes on re-pair; **partial** = a pairing value too short or
not stable enough to be unique: different values prove different links, equal values prove nothing; **configured** = user /
operator set, often the default. Only unit and link may merge or split tracks (EmitterTracker).

| Protocol | Field (decode.fields) | Token | Scope | Gate (integrity in this block) | Evidence |
|---|---|---|---|---|---|
| ExpressLRS (LoRa / FSK, any band) | `elrs_sync.uid4/uid5` | `elrs.uid:<uid4><uid5>` | link (binding phrase) | SYNC CRC seeded with its own UID bytes (`elrs.parse`); not while binding (the seed is then the constant OTA version) | `LIVE_ELRS_50HZ_SF8_SYNC_2440MHz`: `elrs.uid:23f0` |
| ExpressLRS 2.4 GHz FSK | `elrs_link.uid4/uid5` (verified link), `elrs_gfsk.uid4/uid5` | `elrs.uid:<uid4><uid5>` | link | `elrs_link.verified_by` set (CRC-14 seed = UID4, nonces stepping), or `elrs_gfsk.sync_packets` >= 1 (a CRC-verified SYNC in the signal) | `LIVE_ELRS_FSK_DK500_SYNC_2440MHz`, `LIVE_ELRS_FSK_TLM2_2440MHz`: `elrs.uid:23f0` on every hop |
| ExpressLRS OTA8 | `elrs_link.crc_seed_uid4_xor_version` | `elrs.seed8:<byte>` | **partial** (8 bits: two links share it with probability 1/256) | verified link (>= 3 packets), or one FEC-clean packet ("unverified": the CRC is solved for the seed, so only the LoRa FEC vouches for the bits) | `LIVE_ELRS_333FULL_SF5_2440MHz`, `LIVE_ELRS_OTA8_LINK_2420MHz`: 27 (= 0x23 ^ 4) |
| ExpressLRS OTA4 (LoRa) and 2.4 GHz FSK | `elrs_link` seed "(low 6 bits[, unverified])"; FSK: `elrs_gfsk.uid4` ^ `ota_version` | `elrs.seed6:<6 bits>` | **partial** (6 bits: 1/64 per pair of links) | LoRa as OTA8; FSK: every decoded packet passed its CRC with the seed bits of the sync word's UID4 | 150 / 250 / 500 Hz, DUAL150 2.4 GHz, FSK DK500 / TLM2: 27 |
| FrSky D8 / D16 | `frsky.tx_ids` | `frsky.tx:<id>` | link | only CRC-ok packets enter `tx_ids` | synthetic (`test_frsky.py`) |
| FlySky AFHDS 2A | `afhds2a.tx_ids` | `afhds2a.tx:<id>` | link | only CRC-ok packets | `LIVE_AFHDS2A_2440MHz`, `LIVE_BLE_CONN_2440MHz`: `afhds2a.tx:1bb24477` on every hop |
| FlySky AFHDS 1 | `afhds1.tx_ids` | `afhds1.tx:<id>` | link | `afhds1.crc_ok` >= 1 (then `tx_ids` come from CRC-ok packets only) | synthetic |
| RadioLink | `radiolink.tx_ids` | `radiolink.tx:<id>` | link | CC2500 CRC-16 (`radiolink.py` returns nothing otherwise) | synthetic |
| HoTT / Hitec / S-FHSS | `cc2500_rc.tx_ids` | `cc2500rc.tx:<id>` | link | protocol CRC (Hitec: also sync word = TX ID) | synthetic |
| Pelikan | `pelikan.tx_ids` | `pelikan.tx:<id>` | link | 8-bit sums (`pelikan.parse`) | `LIVE_PELIKAN_2417MHz` |
| Bayang (XN297) | `xn297.tx_ids` | `bayang.tx:<id>` | link | Bayang checksum ok | synthetic |
| Hubsan | `hubsan.id_codes` (not the bind codes 0x55201041 / 0xAA201041) | `hubsan.id:<code>` | link (session) | checksum + header + model constants | synthetic |
| mLRS | `mlrs.frame_sync_words` | `mlrs.sync:<word>` | link (16 bits, per binding) | CRC (`mlrs.parse`) | synthetic |
| Bluetooth LE connection | `ble_connection.access_addresses` | `ble.aa:<aa>` | link (per connection) | >= 2 packets of distinct content share AA + CRCInit (`ble_conn.verify_links`) | `LIVE_BLE_CONN_2440MHz` (AA 50654AAD per its README row; in the 2026-12-28 working tree that signal comes out `unknown` in Python and C++ alike, so no token there: an rc_link issue, not identity) |
| Bluetooth BR/EDR | `bredr.laps` (not the inquiry LAPs 9E8B00–9E8B3F) | `bt.lap:<lap>` | link (piconet: master's LAP, 24 bits) | access code within 3 bits of the LAP's (64,30) BCH codeword | many 2.4 GHz captures, e.g. `LIVE_ELRS_2G4_2440MHz` |
| Bluetooth LE advertiser | `bursts[].decoded.adv_addr` + `tx_addr_random` | `ble.addr:<addr>` | unit (public, group bit clear; a public address with the group bit set, e.g. C5:21:E8:DF:38:FE in `EXPRESSELRS_150HZ_20261223_130828_212`, is invalid: none) / link (random static, new on power cycle); resolvable / non-resolvable private: none (they rotate) | CRC ok; no token for an address that sent Remote ID, nor for a BT5 ADV_EXT_IND without AdvData (its Remote ID content may be in the AUX_ADV_IND) | `LIVE_DJI_O4_MINI4PRO_2480MHz`, `D_20251119-183758` |
| IEEE 802.15.4 | `ieee802154.addresses` (64-bit only) | `802154.ext:<addr>` | link (the summary merges source and destination: a node of the link) | FCS ok | synthetic |
| IEEE 802.15.4 | `ieee802154.pan_ids` | `802154.pan:<pan>` | configured | FCS ok | synthetic |
| SiK | `sik.netid` | `sik.netid:<n>` | configured (default 25) | `sik.packets_radio_crc_ok` >= 1 | `test_sik_telemetry.py` |
| MAVLink (any carrier) | `mavlink.sysid` | `mavlink.sysid:<n>` | configured (default 1, GCS 255) | MAVLink CRC with CRC_EXTRA | `test_sik_telemetry.py` |
| Semtech FLRC | `flrc_link.nodes[].sync_hex` + `crc_inits` | `flrc.link:<sync>/<init>` | configured (product registers, not shown to be per unit) | CRC-32 groups only | `LIVE_FLRC_1M3_2440MHz` |
| DJI OcuSync 2 video (15 kHz, `dji` receiver) | `bursts[].features.zc_root` of `video_*` (not `video_o4_*`) | `dji.o2.video_root:<root>` | **partial** | exact ZC correlation (`_zc_exact` ok): a correlation result, not a CRC | `LIVE_DJI_O2_MINI2SE_X4_2437MHz`: 365 / 399 / 44 / 502 = the 4 drones. **But** the 2026-12-23 fmcomms5 flights show the root depends on the video bandwidth mode of the same drone (flight 1: 20 MHz root 122, 10 MHz root 502; flight 2: 423 / 214; flight 3: 154 / 399; 61 of 61 blocks), and root values repeat across pairings (502 / 399 also on the X4 testdata drones; re-pairs gave 375, 399, 399, 375): one drone would be two links, two drones one link |
| DJI OcuSync 2 uplink | `bursts[].features.zc_root` of `uplink` | `dji.o2.uplink_root:<root>` | **partial** (1 of 72) | two same-root ZC symbols 428.6 us apart | same capture: 6 / 4 / 54 / 22 |
| Wi-Fi (`identity_tokens` only) | `identifiers.bssids`, `device_macs` | `wifi.bssid:<mac>`, `wifi.mac:<mac>` | unit (public), link (locally administered); group addresses: none | MAC only from FCS-ok frames; no token for a transmitter whose frames carry Remote ID / DroneID (`identity_excluded`, from the Wi-Fi receivers' `remote_id_macs`: every frame of the signal) | `LIVE_WIFI_5755MHz`, CDRF captures |
| ADS-B / Mode S (`identity_tokens` only) | `identifiers.icao` | `icao:<addr>` | unit | CRC-24 / confirmed address-parity | `LIVE_ADSB_1090MHz` |
| Cellular / PMR (`identity_tokens` only) | EARFCN + PCI, NR-ARFCN + PCI, ARFCN + BSIC, MCC + MNC + colour code, colour code, CTCSS, DCS | `<technology>.cell:...` etc. | configured (operator / user set, reused) | as decoded | cellular / voice testdata |

**Implied partials (`implied_partials(signal, token)`, Py + C++, `identifiers.implied_ids`,
`tests/vectors/identity_implied.json`):** a link token states the partial tokens the same transmitter shows when a
block or box decodes only the partial. Proven relation (the receiver's own CRC seed rule, `elrs.parse`: seed =
(UID4 << 8 | UID5) ^ (OTA version << 8)): `elrs.uid:<UID4><UID5>` implies `elrs.seed8:<UID4 ^ v>` and
`elrs.seed6:<(UID4 ^ v) & 0x3F>` for the one OTA version v the signal's SYNC / FSK packets were decoded with
(`elrs_sync.ota_version`, `elrs_gfsk.ota_version`); with no decoded version, or two different ones, it implies nothing.
Real data: uid 23f0, version 4 (every SYNC in `LIVE_ELRS_50HZ_SF8_SYNC_2440MHz` and `LIVE_ELRS_FSK_DK500_SYNC_2440MHz`)
-> seed 27, the seed of every ExpressLRS capture (2026-12-08..23). In control boxes (one packet each, testdata, 2026-12-28):
of 63 ExpressLRS boxes, 2 carry `elrs.uid` (SYNC) and 45 of the other 61 carry a seed partial (FSK 15 / 18, LoRa
2.4 GHz 30 / 40); 16 carry nothing (no decode in the box, and the 3 DUAL150 900 MHz packets: no single-packet seed). A tracker can use the tie
to put a link's keyless boxes on its keyed link; two links with equal UID4 ^ version cannot be told apart this way:
probability 1 / 64 per pair of OTA4 links, 1 / 256 per pair of OTA8 links (one version, one seed per link).

**No usable identity (why):**
- **DJI DroneID, Remote ID (ASTM F3411, BLE / Wi-Fi beacon / NAN), ADS-L and FANET broadcasters:** excluded by design
  (user decision 2026-12-28 for ADS-L / FANET; they are still decoded and reported). A signal with
  `remote_id` / `uas_id` / `serial` / `droneid_*` / `adsl` / `fanet` fields gives `identity_excluded: ["*"]` and no token at all; a Wi-Fi
  frame or BLE advert carrying Remote ID puts its transmitter's addresses in `identity_excluded`, and those addresses
  give no token. `serial` / `uas_id` stay in `identifiers` (EmitterTracker still uses them).
- **DJI O2 ZC roots (video and uplink):** partial only (above): bandwidth-dependent, small root space, correlation
  not CRC.
- **DJI O4 / O4+ video roots** (`video_o4_*`, digital_vtx sync roots): the sync sequences are per model / firmware
  (Mini 4 Pro root 155 vs 291 by firmware), common to all units: no link identity.
- **TBS Crossfire:** packets not CRC-verified (per-hop CRC init unknown); the sync word is a protocol constant.
- **FrSky / Crossfire `sync`, AFHDS 2A / Pelikan ID code, toy-drone addresses (MJXQ, JJRC, CX10, H8 3D):** protocol
  constants shared by every unit.
- **Toy drones (`toy_drone`):** the summary mixes checksum-less packets (CX10) and falls back to the constant address.
- **XN297 `addresses`:** taken from prefix-only packets too (not verified).
- **OGN, FLARM:** no CRC / FEC check is run (LDPC not checked; FLARM payload obfuscated).
- **ExpressLRS `elrs_identity.uid5_bit0`:** one bit from the IQ polarity.
- **`fsk_frame` sync candidates, `protocol_candidates`:** blind framing, no integrity check.
- **ESB / unknown GFSK links, analog video, jammers, LoRa without a known protocol:** nothing decoded identifies the
  transmitter.

Limitations: the ELRS CRC seed is only 6 (OTA4) or 8 (OTA8) bits (partial): an ELRS LoRa link gets a link token only
in blocks holding a verified SYNC packet (`elrs.uid`). DJI O2 links have no link token. `elrs_link` summarises only
the first link of a signal. DJI uplink roots (72 values) are partial. Advertiser addresses come from the first 100
bursts of a signal (the `bursts` list).

## Symbol-rate clock needs 16 symbols (2026-12-28, Py + C++)

Plain words: the Bluetooth LE connection in `LIVE_BLE_CONN_2440MHz` (AA 50654AAD at 2422 MHz) was lost. Its first
packet is an 81 us empty PDU, mostly zero bits. The tone-midpoint retry of the symbol-rate estimate (added for Pelikan,
2026-12-19) found a "clock" of 21 kHz there (concentration 0.62): fewer than 2 symbols in the burst. The rate gate of
the connection decoder then skipped the packet, and one verified packet is not enough for `ble_conn.verify_links`.
Now the midpoint result replaces the median one only when the burst holds at least `MIN_CLOCK_SYMBOLS` (16) of its
symbols (`_symbol_rate`; C++ `symbol_rate` in `fsk.cpp`). Result: the connection decodes again (`success`, AA 50654AAD,
identity `ble.aa:50654aad`); on 13 rc_link captures (BLE, BR/EDR, AFHDS 2A, Pelikan, ESB, FLRC, ELRS LoRa / FSK / Gemini,
ISM, 868 MHz, Walksnail uplink) nothing was lost; one more BCH-verified BR/EDR packet (LAP 53381D at 2455.9 MHz) in
`LIVE_ISM_2452MHz`; parity rc_link 11 / 11 identical.
On the 2026-12-23 capture `EXPRESSELRS_500HZ_20261223_130133_325` (signal-vault-data) the rule removes a "2.4 GHz GFSK
link (ESB-like, 2 Mb/s)" `partial` at 2452.82 MHz (18.35-18.63 ms, no CRC, no address). It was not a link: the burst is
the end of a 1.6+ ms emission centred near 2452 MHz (802.11b channel 9; the energy pipeline reports a Wi-Fi 802.11b
DSSS-like region 2437-2462 MHz there) whose first measurement had no clock (median 51 kHz at 0.37, midpoint 45 kHz at
0.55 over 274 us = 12 symbols). The old midpoint clock led to the 1 Mbaud ESB guess. The rule is kept.
