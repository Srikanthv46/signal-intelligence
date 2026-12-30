# Drone transmitters: the single tracking file

**This is the only plan to follow (user, 2026-10-22).** Read it first after a context reset. Every item lives here
with its status; update this file whenever an item changes state. Research details live in the numbered files of this
folder; this file only tracks them.

## Goal (user, 2026-10-21 / 22)
- Detect **any drone transmitter**: analog video, digital video, RC links (controller and receiver), telemetry, Remote
  ID / DroneID. Decode where possible and extract the **maximum information**: system, generation, **model**,
  channel, mode, antenna count, unit fingerprint (ppm), hop pattern, IDs and decoded fields.
- **Model level, for every family** (user, 2026-10-22): within a family, identify the model (e.g. Walksnail Avatar
  Pro / Mini 1S / Moonlight / GT; DJI O3 / O4 / O4 Pro; ELRS hardware; Crossfire Micro / Nano), or say "model
  unresolved" with the candidate set; never guess.
- **Low SNR** (synthetic SNR sweep per capability, threshold in the receiver README) and **milliseconds** (time every
  capability, Python and C++).

## Rules for this work
- Build from **research** (published specs; GPL code only as a reference / oracle, never copied; the C++ stays GPL-free).
  Validate on **synthetic** signals made from the specs.
- Tag every new capability `research` in `schema/capabilities.json` (technology or field capability, with
  `sources: research/drone_transmitters/<file>`) and add a `schema/technologies.json` rule for each new label.
  Labels are "-like" unless a CRC verifies them. Promotion to `proven` needs a real-transmitter capture (add `proof`).
- Python first, then the C++ port with unit-test vectors (`c++/tests/vectors/<rx>/`), identical output.
- Update `README.md`, the receiver README and `c++/README.md` for every item.
- **Batch workflow** (user, 2026-10-22): implement every item of the batch with its own unit tests and vectors; run
  the full regression (`bench/regress.py`) and parity (`c++/tools/parity.py --refresh --threads 2`) **once** at the
  end of the batch, under `nice -n 19`, 2 workers at most. Testdata may be used for regression and parity only.

## Research files (this folder)
| File | Topic |
|---|---|
| `01_analog_video.md` | NTSC / PAL / PAL-M / PAL-N timings, VTX RF, channel tables |
| `02_digital_video.md` | DJI, Walksnail, HDZero, Shark Byte, Autel, Siyi, Skydroid, COFDM, Wi-Fi FPV |
| `03_rc_links.md` | ELRS, Crossfire, Tracer, Ghost, FrSky, FlySky, DSM, Futaba, Hitec (+ `src_gpl_reference/`, oracle only) |
| `04_telemetry_remoteid.md` | SiK / RFD, Microhard, Doodle Labs, XBee, Remote ID, DroneID, ADS-B, FLARM (+ `src_sik/`, BSD-2) |
| `05_sik_mavlink_details.md` | Si443x packet, MAVLink framing / CRC_EXTRA |
| `06_dvbt_cofdm.md` | DVB-T, DVB-T2 P1, drone COFDM products (+ `src_etsi/`) |
| `07_elrs_details.md` | ELRS FLRC, OTA packets, SYNC, CRCs, IQ polarity |
| `08_crossfire_dsm.md` | Crossfire 150 Hz FSK, CYRF6936 DSM2 / DSMX |
| `09_ble_coded_droneid_legacy.md` | BLE LE Coded PHY, DroneID 8 vs 9 symbols |
| `10_cc2500_a7105_xn297_flarm_xbee.md` | FrSky D8 / D16, AFHDS 2A, XN297 / Bayang, FLARM, 802.15.4 / XBee |
| `12_rc_links_more.md` | mLRS, FrSky R9, S-FHSS / Hitec / HoTT / RadioLink, OpenLRS-ng, AFHDS 3 / FASST / Tracer / Ghost (unpublished), SX127x SF6 framing |
| `13_model_gaps_droneid.md` | FAA DOC manufacturer codes (~140 more) and serial prefixes -> model (~55 DJI models + other makers), DJI AeroScope product-type map (codes to 173), 8 vs 9 DroneID symbols by model, Walksnail header (GPL-only) |
| `14_market_gap_survey.md` | market gap survey 2026-10-22: VTXs, RC links, telemetry not yet covered, with priorities |
| `16_uat_adsl_fanet_ogn.md` | UAT 978 (DO-282B, RS constants), ADS-L SRD-860 (EASA Issue 2), FANET, OGN tracker (LDPC matrix GPL / unlicensed only), China GB 46750-2025 RID |
| `18_wifi_field_gaps.md` | Wi-Fi field gaps (batch W): what existed, drone-by-behaviour literature, hotspot names, Tello SDK, MAC randomisation |
| `17_hott_hitec_r9.md` | HoTT (CC2500 MSK + FEC, 16 hop tables), Hitec Optima / Minima, Futaba S-FHSS, FrSky R9, CC2500 FEC (DN504) |
| `11_model_level_identification.md` | per-family model discriminators: decision tables, models that look identical on air, cited sources |
| `19_radiomaster_boxer_4in1.md` | **research** 2026-10-28: RadioMaster Boxer 4in1 (internal STM32 DIY Multiprotocol: CC2500, A7105, CYRF6936, nRF24L01): hardware, every protocol's PHY (appendices A–D, MPM GPL-3 read as oracle), two-way links, fixed IDs / MPM fingerprints, library coverage map |
| `20_non_dji_links.md` | **research** 2026-11-27: non-DJI links (Autel SkyLink, SIYI, Skydroid / YunZhuo, FIMI / Hubsan / Potensic on Artosyn, Parrot, Skydio, Herelink, Doodle Labs / Silvus / Microhard, XAG and Indian agri makers via DGCA type certificates), rows ready for the catalogs, per-make bench capture plan |
| `21_fcc_hop_parameters.md` | **research** 2026-11-28: FCC test-report values (stated / derived / unknown, with pages) for Skydroid T12 / H12 / T10 / G12 / H16, SIYI MK15 / MK32 / HM30, Autel; checks of the `hop_model` rows (Autel width agrees; Skydroid H12 / T10 widths contradict RFUAV; T12 and SIYI 2.4 GHz timing not filed) |
| `22_india_defence_drones.md` | **research** 2026-12-07: Indian defence drone makers (DRDO / ADE, HAL, ideaForge, Tata, Adani-Elbit, Solar, Johnnette, Asteria, IG Drones, Zuppa, Army FPVs, IAI / Elbit / GA-ASI types in Indian service): what each radiates, library coverage per maker, gaps → batch I, bench captures. Evidence in `22a_india_defence_platforms.md`, `22b_india_tactical_drones.md` (incl. CRPF / MHA / Army buyer specifications), `22c_india_datalinks_spectrum.md` (HAL UDLU / CDLS, DEAL, Exicom, Silvus / MPU5, Indian delicensed bands, Chinese-part ban) |
| `23_control_vs_telemetry.md` | control vs telemetry per packet, all RC / telemetry links: slot schedules, channels, lengths, type bytes, CRSF / MAVLink direction, verdicts (2026-12-08) |
| `24_telemetry_detection_PARKED.md` | **PARKED** 2026-12-08: per-box IQ classifier control vs telemetry, then telemetry protocol, to find autonomous drones (YOLO boxes); the ELRS single-packet roles in it are done (CT9) |

## 1. Added (in the library)
Status "regressed" = covered by a full regression + parity run; "batch" = unit tests + vectors pass, waiting for the
end-of-batch regression.

| # | Capability | Py | C++ | Status |
|---|---|---|---|---|
| CT1 | ExpressLRS control vs telemetry per packet (slot schedule, SYNC path, `role` / `role_certainty`; file 23 Part A); link-level CRC check of non-SYNC packets; dual-band 150 Hz mode (2026-12-08) | yes | yes | batch (bench `LIVE_ELRS_DUAL150_915MHz` proven: TLM 1:2, roles certain; Py == C++) |
| V1 | validation tag (`capabilities.json`, API `validation`) | yes | yes | regressed |
| A1–A4 | analog PAL-M / PAL-N synth, line-locked chroma standard, Lowband channel table | yes | yes | regressed |
| A5 | analog audio subcarrier FM demod: level, tone (real NTSC VTX: 239 Hz) | yes | yes | regressed |
| A6 | sync-phase late lock | closed, not reproduced (54/54 within 0.1 µs) | – | closed |
| A7 | analog SECAM (Db / Dr line alternation) | yes | yes | regressed |
| D1 | digital_vtx system catalog → `system_candidates` | yes | yes | regressed |
| D4 | DroneID 8 vs 9 symbols (`droneid_frame`), carrier fix | yes | yes | regressed |
| D5 | COFDM DVB-T (TPS) + DVB-T2 P1 (S1 / S2, margin gate) | yes | yes | regressed |
| D7 | Walksnail frame period (fold R²; real 7.162 ms) | yes | yes | regressed |
| R1 | RC protocol catalog → `protocol_candidates` | yes | yes | regressed |
| R2a | ELRS 2.4 GHz UID[5] bit 0 from IQ polarity (`elrs_identity`) | yes | yes | regressed |
| R2c | ELRS sub-GHz SYNC decode + self-verify (`elrs_sync`), implicit LoRa vs gr-lora_sdr | yes | yes | regressed |
| R6a | **FrSky D8 / D16 v1 / v2 / LBT**: sync + length + CRC → variant, TX ID (`frsky`) | yes | yes (`vectors/frsky`) | regressed |
| R7 | **FlySky AFHDS 2A**: ID code 0x5475C52A → "-like"; FEC + CRC under candidate conventions → type, TX / RX IDs (`afhds2a`) | yes | yes (`vectors/afhds2a`) | regressed |
| M0 | **model level, common output** `fields.model` {family, model, candidates, basis, evidence, unresolved_reason} (`core/drone_models`) | yes | yes (`vectors/drone_models`) | regressed |
| M1 | DJI DroneID product-type byte → model (codes 1–70; unknown stays unknown); frame layout → generation only | yes | yes (C++ has no DroneID payload decoder: generation path only) | regressed |
| M2 | Remote ID serial → CTA-2063-A manufacturer (`remote_id.manufacturer`, model block; BLE + Wi-Fi beacon / NAN / DSSS) | yes | yes (remote_id / ble / wifi_nan vectors regenerated) | regressed |
| M3–M4 | digital video model level: catalog systems → model lists, DJI O3 / O4 channel centres, `tx_antennas` (Walksnail 1 vs 2 antenna kits, O4 Lite), HDZero 17 MHz (`catalog.model_candidates`) | yes | yes (`vectors/digital_vtx` catalog cases) | regressed |
| M5 | RC / telemetry model level: ELRS chip class + domain, FrSky variant, AFHDS / Crossfire candidates, SiK RFD 3.x rate set (`rc_link/models.py`) | yes | yes (`vectors/rc_models`) | regressed |
| M8 | analog VTX model level: channel, audio subcarrier, pit-mode 5584 MHz, 1.2 / 1.3 GHz 2-channel units; otherwise unresolved | yes | yes (parity on analog testdata at batch end) | regressed |
| R8 | **XN297 / Bayang**: prefix 0x710F55, LFSR scrambler (matches the published table), Bayang checksum → address, TX ID, hop channels, sticks; CRC residual (`xn297`) | yes | yes (`vectors/xn297`) | regressed |
| T4 | **IEEE 802.15.4 / XBee**: non-coherent O-QPSK template demod, SFD, PHR, FCS, MAC header, Digi OUI → vendor + model block (`ieee802154`) | yes | yes (`vectors/ieee802154` incl. pipeline) | regressed |
| R2d | **ELRS hop recovery**: LCG block-shuffled sequence (matches the reference transliteration), UID2 / UID3 search, domain disambiguation, next channels (`elrs_sync.hop_recovery`) | yes | yes (`vectors/elrs_fhss` incl. pipeline) | regressed |
| M6 | DJI uplink hop timing → model candidates (`catalog.hop_model`; RFUAV table, low confidence; the hop-width definition is unconfirmed on a real Mini 4 Pro / Avata 2 uplink) | yes | yes (`vectors/digital_vtx` hop_model cases) | regressed |
| D3 | hop signatures → Herelink / Skydroid / Siyi / DJI OcuSync 2 / O4-range candidates (generalised `catalog.hop_model`) | yes | yes (`vectors/digital_vtx` hop_model cases) | regressed |
| L1c | XN297 full-bit soft demod + prefix-set decision level (~2.5 dB; 30/40 vs 10/40 at 5 dB in 8 MHz) | yes | yes (`vectors/xn297` low-SNR standalone cases) | regressed |
| T5 | **FLARM** detection + clear header: Manchester, sync F5 31 FA B6, radio ID + address type (only with a violation-free header), payload not decoded (`flarm`) | yes | yes (`vectors/flarm`) | regressed |
| M7a–d | FAA DOC manufacturer codes (142 in all), serial prefix → model (`serial_model`), DroneID product codes to 173 (DJI map, unconfirmed > 70), 8-symbol frame → Mavic Pro / Mavic 2 candidates | yes | yes (`vectors/drone_models`, regenerated remote_id / wifi_nan / ble / droneid vectors) | regressed |
| R2e | ELRS SF6 (200 Hz) SYNC: `decode_implicit` from SF6 (SX127x framing), gr-lora_sdr SF6 vectors byte-exact | yes | yes (`vectors/elrs_sync` SF6 cases) | regressed |
| R3 / T6 | **mLRS**: air-mode identification (kept apart from ELRS), SX127x SF6 frame decode + CRC → FrameSyncWord (`mlrs`) | yes | yes (`vectors/mlrs`) | regressed |
| R9 | TBS Crossfire 150 Hz: sync → packet bytes, grid channel / link | yes | yes | regressed |
| F1 | blind FSK frame: preamble length, sync candidate, payload bits (`features.frame`), known sync names, field `fsk_frame` | yes | yes (`vectors/fsk_frame`) | regressed |
| S1 | **sync fingerprint** (`digital_vtx/sync.py`, `catalog.SYNC_SYSTEMS` / `sync_match`): per-symbol ZC test (second difference) on contiguous / even / odd subcarriers, off-grid burst-start symbol, length / root / cadence → `fields.sync`, `fields.system_id`, label `<system> video link (<model>-like)`, carried to a DJI-hosted link. Measured 2026-10-31 on user-labelled captures (`testdata/live/LIVE_DJI_*`): O4+ Mini 5 Pro (ZC-1201 root 232, dual-comb ZC-601 136 / 116), O4 Mini 4 Pro 2026-10 firmware (ZC-601 root 155 at each frame start), O2 Mini 2 SE (ZC-601 root 365 every slot; model unresolved). Closes B2 (O4+ numerology) | yes | yes (`vectors/digital_vtx/sync_*`; parity LIVE_DJI_* 3/3) | batch |
| D8 | **HDZero** 27 MHz mode (measured 2026-10-22 on a user-confirmed HDZero Freestyle V2, `LIVE_HDZERO_5658MHz`): 1024 FFT at 27 MSps, CP 32 (1/32), 889 sc, 26 continual pilots, scattered pilots every 32 carriers shifting 8 per symbol, ~17-symbol preamble once per video frame (426 symbols = 16.66 ms, 60 fps), 1 TX, continuous. Detection on the HDZero channels by continual-pilot coherence vs neighbouring data carriers (down to about −6 dB link SNR on 32 ms; frame rate to −3 dB; 1 ms blocks work) → channel, carrier / ppm, frame rate, model block (every HDZero VTX: unresolved). Catalog + numerology table updated (`hdzero`) | yes | yes (`vectors/digital_vtx` hdzero cases) | regressed |
| S5 | **O4+ RC uplink beside its video** (2026-11-27, user-annotated `LIVE_DJI_O4PLUS_MINI5PRO_5770MHz`): 15 kHz CP-OFDM, 4.39 MHz × 0.8 ms hops at 5752.5 / 5792.5 MHz on the video's 5 ms frame. `blind_hops` missed them: (1) `core.ofdm15k_scan` threshold statistics included the same-numerology video (a third of the grid) → `stats_exclude` (the blind links' bands; ≥ 25 % of slices kept); (2) `refine_hop` band window re-centred only once → widened ×1.5 per pass up to 8 MHz; (3) the first of two fits of one burst kept → the stronger CP fold; plus a pre-refine gate for hits inside the own link's bursts. 3 of 4 hops found (the 4th collides with MikroTik PPDUs in its band); `HOP_MODELS` "DJI Mini 5 Pro (O4+)" 4.39 MHz / 0.80 ms / 5.0 ms (one unit). Bench: 9 captures current vs patched, no new false hops; Mini 4 Pro 2480 hops now 4.4 MHz wide (were 1.5–1.7) | yes | yes (`vectors/digital_vtx/hops_*`, `hop_model` case) | batch |
| A1 | **Blind CP-OFDM emitter association of any make** (2026-11-27): `emitters` measures `digital_vtx` links / hops modulo the SCS against the 0.5 MHz raster (`_cp_wrapped`, `_share_nominals`), wrapped-oscillator cue, hop lattice (period sigma, symbol slips), outlier-robust fingerprint, controller <-> drone link with p_chance. Bench: Mini 5 Pro hops = 1 controller linked to its video; Mini 4 Pro hops / video = 2 emitters, not locked | yes (`test_assoc_ofdm.py`) | yes (`vectors/emitters/assoc_ofdm*`) | regressed |
| A2 | **EmitterTracker across blocks** (api, schema 1.5.0 `tracks`): identity -> fingerprint -> channel | yes (`test_tracker.py`) | yes (`vectors/tracker`) | regressed |
| A3 | **Non-DJI catalog rows** (file 20 section 5): Autel 13.5 MHz mode; `hop_model` Autel EVO II Pro / Lite 1.2 MHz x 0.8 ms, YunZhuo H16 / H30 / second H12 recording; SIYI MK15 / MK32 -> MK15E / MK32E (2.4 GHz) | yes (`test_drone_models.py`) | yes (`vectors/digital_vtx` hop_model) | regressed |
| A4 | **Hop trains of any modulation** (2026-11-28, files 20 / 21): `digital_vtx/hoptrain` energy boxes gated, re-measured from the IQ (merged boxes split), grouped with a hop lattice, `hop_model` -> "-like hopping link (hop timing)", technology `drone_hopping_link` (research); FCC rows Skydroid H12 / T10 FHSS 1.49 / 1.45 MHz x 0.33 ms (contradict RFUAV ~6 MHz, both kept); T12 timing not published: needs a recording | yes (`test_hoptrain.py`, `test_drone_models.py`) | yes (`vectors/digital_vtx/hoptrain*`) | regressed |
| G1 | **wfb-ng / OpenIPC / OpenHD** in the 802.11 parser: TA = BSSID = 57:42 + link_id + radio port, packet type, FEC block / fragment; default link domain named (`mac80211`) | yes | yes (`vectors/drone_links`) | regressed |
| G2 | **MAVLink over transparent LoRa** (`lora_phy.mavlink_in`) and **open Wi-Fi UDP / TCP** (`mac80211`), CRC_EXTRA-verified | yes | yes (`vectors/drone_links`) | regressed |
| G3 | **ExpressLRS LR1121 GFSK**: self-verifying SYNC packet whose UID bytes = the sync word (`elrs.gfsk_try_decode`); Gemini Xrossband leg pairing not done | yes | yes (`vectors/rc_more`) | regressed |
| G4 | **RadioLink** CC2500 (sync 0xABCD / 0xBADC / 0xABA5, PN9, CRC + checksum, hop-table check; `radiolink`) | yes | yes (`vectors/rc_more`) | regressed |
| G5 | **FlySky AFHDS 1** (in `afhds2a`) and **Hubsan** (`hubsan`) | yes | yes (`vectors/rc_more`) | regressed |
| G6 | **toy drones**: XN297 MJXQ / CX10 / JJRC345 / H8_3D / E016H / Potensic, nRF24 V2x2 / SymaX / X5C (`toys`) | yes | yes (`vectors/rc_more`) | regressed |
| G7 | **ESP-NOW + ELRS Backpack** (bind UID, MSP command, VTX band / channel; `mac80211`) | yes | yes (`vectors/drone_links`) | regressed |
| G8 | **wider blind-OFDM bands** 1.35–1.444 / 1.6–2.53 / 4.4–6.0 GHz, `band_context` + label suffix (1.4 GHz UAV band, L-band, government / professional bands); cellular band gate in the blind scan (LIVE_1840MHz digital_vtx 3.8 → 0.2 s Python, ~2.6 → ~0.65 s C++) | yes | yes (`vectors/digital_vtx`) | regressed |
| G9 | **3.3 GHz analog** range 3150–3490 MHz + channel groups 3G3A / 3G3B; the wide 4.9–6.0 GHz 80 / 96-channel tables are image-only: detected, no channel names | yes | yes (unit test) | regressed |
| G10 | **ADS-L SRD-860 M-band** (CRC-24, XXTEA zero key; UAS categories), **OGN tracker** (-like: no LDPC; Manchester-clean + parity + plausibility), **FANET** (LoRa 0xF1; India 866.2 MHz); O-band not done | yes | yes (`vectors/g10_g14`) | regressed |
| G12 | **Graupner HoTT** (CC2500 FEC Viterbi, DN504 vector), **Hitec** Optima / Minima (sync = TX ID), **Futaba S-FHSS** (CC2400 CRC, model hint); FrSky R9 not done (R4) | yes | yes (`vectors/g10_g14`) | regressed |
| G13 | **off-grid 802.11 sensitivity**: windowed (250 µs) CP trigger, gated on a whole-capture ratio ≥ 2; Mimosa in `LIVE_MIMOSA_4880MHz_weak` (new testdata) now decoded (21 PPDUs, 14 FCS-ok) | yes | yes (unit test; parity on the new input) | regressed |
| G14 | **UAT 978** (own Reed-Solomon `core/rs`, dump978 sample messages; emitter category 14 = UAV) and **China GB 46750-2025** RID in the F3411 element (DJI Mini 5 Pro frame) | yes | yes (`vectors/g10_g14`) | regressed |
| T1 | SiK telemetry + MAVLink | yes | yes | regressed |
| T2 | Remote ID over BLE legacy adverts | yes | yes | regressed |
| T2b | Remote ID over BLE Long Range (LE Coded S=8 / S=2, extended adverts) | yes | yes | regressed |
| T3 | Remote ID over Wi-Fi NAN | yes | yes | regressed |
| T7 | ADS-B emitter category B6 = UAV | yes | yes | regressed |
| T8 | DroneID payload state (decoded / opaque) | yes | no (no C++ DroneID payload decoder) | partial |
| L1 | coherent GFSK demod (BLE, Chase CRC): Remote ID 12 → 8 dB | yes | yes | regressed |

## 2. Next to add (researched; ready to implement), in this order
**Batch CT: control vs telemetry per packet, every link (user 2026-12-08, research file `23_control_vs_telemetry.md`).**
Per packet `role` (control / telemetry / unknown), `role_certainty` (certain / high / unknown) and the deciding cue; a
rule is `certain` in the library only after a real capture confirms it.

| # | Item | Notes | Status |
|---|---|---|---|
| CT2 | CRSF frame reassembly (stubborn-sender chunks per direction) + CRSF frame reader (sync / length / type / dest-origin / CRC-8 0xD5; GPS 0x02 and baro 0x09 decoded — the layouts the research confirmed); each frame's own direction (dest, spec-stated types; sensors high) checked against the slot role (`link.streams`) | file 23 Part B §2–3; bench: partial baro frame +0.2 m; a 1–2 s ELRS capture still needed for whole frames / GPS | batch (Py + C++ 2026-12-08) |
| CT3 | Crossfire: role from packet length (23 / 13 B, measured from the burst power after the sync), channel only corroborates; AU overlap (915 n ≥ 50 → link unknown, `au_overlap`); certainty max high (one source) | file 23 Part B §1 | batch (Py + C++ 2026-12-08) |
| CT4 | MAVLink role per frame (HEARTBEAT identity certain; spec message classes high; sysid 255 convention high) and per packet (frames must agree); in `scan` / `summary` (SiK, LoRa, Wi-Fi) and SiK packets; SiK radio layer itself has no role cue | file 23 Part C §1–2 | batch (Py + C++ 2026-12-08) |
| CT5 | FrSky D16 / LBT telemetry 0x0E decoded (certain), D8 role unknown; HoTT 22 B also under sync D391; Hitec, RadioLink, AFHDS 2A / 1, S-FHSS, Hubsan roles; Bayang 0x85 telemetry recognised; plugin `roles` counts. FrSky R9: no decoder (rule documented) | file 23 Part D | batch (Py + C++ 2026-12-08) |
| CT6 | mLRS status frame_type role (high: bitfield packing unconfirmed on a capture); OpenLRSng: no decoder (rule documented) | file 23 Part C §3–4 | batch (Py + C++ 2026-12-08) |
| CT7 | LoRa sub-band chirp ghosts (copy up to one BW away, >= 4x weaker preamble correlation) dropped in `_dedup` / `detail::dedup`; bench ELRS 2.4 GHz SF7 capture 2026-12-08 (TELEMTRYY_20261208_191958_257): 18 -> 16 signals, Py = C++ | bench + `tests/test_lora_ghost.py` | batch (Py + C++ 2026-12-08) |
| CT8 | ExpressLRS 2.4 GHz LoRa payloads: SX1280 / LR1121 long interleaving measured from captures (GF(2) code recognition; all clean packets share the link CRC seed and re-encode exactly), `lora_phy.decode_li`, mode `dual_150hz_2g4`, link check + slot roles as 900 MHz; walked LoRa packets skip the raw mirror-power test (Wi-Fi at the mirror dropped real packets); testdata `LIVE_ELRS_DUAL150_2G4_2440MHz` | bench `bench/elrs_li/` + `tests/test_elrs_li.py` + C++ vectors | batch (Py + C++ 2026-12-08) |
| CT9 | ExpressLRS single-packet roles (research file 24): slot parity from the CRC seed + UID5 bit 0 from the IQ polarity (sign measured: LR1121 2.4 GHz, iq_inverted <=> bit 0 = 0), then content (odd -> control; even: link stats / data -> telemetry, RC -> control), certainty high, `crc_basis: single`; `link_check` counts distinct slots (same-slot copies once); `_osc_groups` no longer reads one oscillator from a small spread (receiver follows the handset: 9 telemetry packets were control); `elrs_identity` sign per mode | bench `bench/elrs_li/single.py` + data, `tests/test_elrs_li.py`, C++ vectors | batch (Py + C++ 2026-12-08) |
| CT10 | ExpressLRS Gemini (two radios, same packet on channel i and (i + N/2) mod N at once, firmware `FHSSGeminiFreq`): twin decoded at the first copy's SFD time, pair marked (`gemini_pair_channel`, `decoded.gemini`, `elrs_identity.gemini`); FEC-clean packets no rule verifies shown `crc_basis: unverified`; same-polarity LoRa never image + parent; hop-recovery crash on preamble-only detections fixed | bench `bench/elrs_gemini/` (22 pairs 40 ch apart, weaker copy above 9 / below 13, payloads 18 / 18 identical), `tests/test_elrs_gemini.py`, C++ vectors | batch (Py + C++ 2026-12-09) |

**Batch I: Indian defence drone links (user 2026-12-07, research file `22_india_defence_drones.md` §3).** Detect and
measure only (every military link is encrypted, no PHY published); no make / model without a bench capture (file 22 §4).

| # | Item | Notes | Status |
|---|---|---|---|
| I6 | README limitations: fibre-optic / tethered drones RF-silent; satcom above 6 GHz; military links detected and measured, never decoded | docs | done 2026-12-07 (Python + C++, synthetic; testdata regression pending) |
| I5 | ELRS 915 MHz in India: finding note (902–928 MHz is not delicensed; an Army GeM bid buys 915 MHz ELRS) | docs + finding text | done 2026-12-07 (Python + C++, synthetic; testdata regression pending) |
| I2 | band context for Indian military / UAS bands: UHF 300–512 MHz (HAL UDLU 450–500, Silvus UHF), 806–826 (iWave), L 1444–1525, S 2530–2700 (Mobilicom), C 4900–5150 incl. 5030–5091 UAS CNPC; widen the blind-link ranges behind the energy-detector gate; time it | file 22 §3 | done 2026-12-07 (Python + C++, synthetic; testdata regression pending) |
| I3 | unknown frequency-hopping links: report hop trains with a hop lattice that match no `hop_model` row (width, dwell, period, hop rate, span); hoptrain also in sub-GHz non-ISM and L / S; false-alarm check on bursty Wi-Fi / BLE / LTE TDD testdata | ideaForge FHSS, Army ≥ 100 hops/s sub-GHz bid, Exicom / FleetRF / IAI FHSS modes | done 2026-12-07 (Python + C++, synthetic; testdata regression pending) |
| I1 | blind DSSS link detector: chip-rate cyclostationary line, chip rate, bandwidth; "DSSS data link-like"; gated to flat wide emissions not claimed by Wi-Fi / GNSS / cellular; synthetic BPSK / QPSK 1–20 Mchip/s SNR sweep | HAL UDLU / CDLS uplink, IAI backup links, DRDO command links | done 2026-12-07 (Python + C++, synthetic; testdata regression pending) |
| I4 | FDD pair association (wide downlink + narrow uplink at a fixed offset) | HAL CDLS / C-band LOS; one Pluto block rarely spans both: across snapshots (`emitters`) | deferred: needs a real C-band FDD capture |

**Batch W: Wi-Fi field gaps + drone-vs-regular Wi-Fi (user 2026-10-25, research file `18_wifi_field_gaps.md`).**

| # | Item | Notes | Status |
|---|---|---|---|
| W1 | drone Wi-Fi **link profile** per BSS (`wifi/field.py`, both PHYs): AP, clients, PPDUs / airtime / bytes per direction, downlink gaps, video payloads; `drone_links` verdict from identity or behaviour (0.55 "-like", caveat), label suffix; `devices` finding `drone_link_behaviour`. Cross-block accumulation (video frame rate over ~1 s) not done: needs a real Wi-Fi drone capture first | Alipour-Fanid (TIFS), Alsoliman (ICDCN 2021) | regressed (Py + C++ `vectors/wifi_field`, `vectors/devices`) |
| W2 | **HE-SIG-A** (802.11ax): SU / MU / TB (ER SU not decoded), BSS colour, UL / DL, MCS, NSS, bandwidth, GI, TXOP, CRC-4; colour → BSSID (beacon HE Operation). **Real: 44 / 44 HE PPDUs of LIVE_WIFI_5755MHz pass** (proven); synthetic 100 % from 8 dB | 802.11ax-2021 27.3.11.7 | regressed (Py + C++) |
| W3 | drone / DIY hotspot SSIDs from vendor documents (RMTT-, HolyStoneFPV-, WiFi-720P-, ExpressLRS TX/RX, ArduPilot / PixRacer, CUAVWLINK, DroneBridge), "-like"; model level for the user's 12 Wi-Fi drones (Mavic Air, Mavic Mini, Spark RC, Phantom 3 Standard / 4K, Anafi, Yuneec CGO3, Ruko F11; file 18 §12 drones); GCS hotspots (Herelink / SIYI / Skydroid) have no fixed default name, cameras are not drones | file 18 | regressed (Py + C++) |
| W4 | open-link payloads: Tello SDK command / state (UDP 8889 / 8890; credentials withheld) → drone flag; video datagrams by NAL units (H.264 / H.265 Annex B, RTP dynamic PT + H.264) | file 18 | regressed (Py + C++) |
| W5 | single-stream 40 MHz HT and VHT 20 / 40 MHz payloads (fit in 56 MHz) | 802.11-2020 cl. 19 / 21 | **deferred**: no such PPDU in any testdata (every real VHT is 80 MHz or 2–3 streams); take up with a capture that has them |
| W6 | alerts: deauth flood and duplicate SSID / evil twin **already existed** (`receivers/devices`); added beacon flood (≥ 15 unregistered beaconing BSSIDs, ≥ 8 prefixes) | – | regressed (Py + C++) |
| W7 | MAC randomisation: probe signature + CFO linking **already existed** (`devices.link_randomized`); added sequence-counter continuity (`sequence_continues`, confidence 0.9), `seq_first` / `seq_last` per device | Vanhoef 2016 | regressed (Py + C++) |
| W8 | ESP-NOW Long Range, 802.11ah HaLow (865–868 MHz India) | research first | deferred (no PHY spec for ESP-LR; no captures) |
| W9 | **drone vs regular Wi-Fi** (user 2026-12-21): clues per BSS (`wifi/clues.py`: identity, 5 / 10 MHz clock, behaviour, AP uptime from the beacon TSF, infrastructure maker, several SSIDs on one radio, WPS) and a verdict ladder (identity > counter-evidence > radio > behaviour); cross-block `api.WifiJudge` (`wifi_networks`, schema 1.6.0) with sticky identity / counter-evidence and a steady-behaviour step (the W1 open item). Thresholds measured on the 36 testdata networks | CDRF samples + testdata | done 2026-12-21 (Py + C++, `vectors/wifi_field`, `vectors/wifi_judge`, Wi-Fi parity); full regression owed |

**Batch K: RadioMaster Boxer 4in1 / DIY Multiprotocol (research 2026-10-28, file `19_radiomaster_boxer_4in1.md` §7).**

| # | Item | Notes | Status |
|---|---|---|---|
| K1 | **Kyosho FHSS vs AFHDS 2A** in `afhds2a.py`: 0x58 packets with RX ID FF×4 + hop range 2401–2437 MHz + no RX telemetry → "Kyosho FHSS / Syncro (A7105)" (today: "AFHDS 2A, binding", wrong); Joysway 0x5475C52A beacon (6 ms, 2405 MHz) not called AFHDS | file 19 §6.1 | ready |
| K2 | **A7105 ID-word table**: Height 0x25A53C45, Pelikan 0x06230623, Bugs bind 0xAC59A453, Hubsan bind 0x55/0xAA201041, Hype bind 0xAF00FF00, WFLY2 0x50FFFFFE / 0x50xxxxxx, Joysway 0xF8xxxxxx → "-like" labels with rate / period checks; decode where the layout + CRC / sum is known | file 19 §3.2, App. B | **partly done 2026-12-19**: Pelikan decoded (`pelikan`); the catch-all names Height, Bugs bind, Hubsan bind, Hype bind, WFLY2 bind by ID code in `fsk_frame` + catalog rows (synthetic only); payload decoders for Height / Bugs / Hype / WFLY2 / Joysway not built |
| K3 | **250 kb/s XN297 / XN297L** (+ unscrambled XN297, plain nRF 250k frame): KF606, V911S, GD00X, BumbleB, OMP, Q90C, Q303, MJXQ E010 / Phoenix, MT99 YZ / F949G, XK X450 / MoFly, XK2, WL91X, UDIRC, SLT, Bluefly; CC2500 grid 0.99976 MHz × n | = G6b part 1; file 19 App. C / D | ready |
| K4 | HS6200 (E01X), RF2500 (E010R5, E129), LT8900 (Shenqi), SSV7241 (FQ777) frame layouts | = G6b part 2; file 19 App. A / D | ready (PHY researched) |
| K5 | MPM fingerprints: fixed-ID protocols (WPL, UDIRC, Kyosho2, BumbleB) → "Multiprotocol module" model block; FrSky D8 fixed 47-ch hop order (MPM) vs genuine D8 | file 19 §6.2; D8 part needs a genuine D8 capture | fixed-ID part ready; D8 part blocked (K6) |

| # | Item | Source | Notes |
|---|---|---|---|
| G11 | CYRF6936 DSSS demod: DSM2 / DSMX / DSMR, DEVO, M-LINK | files 03 / 08 / 14 | **not pursued** (2026-10-23): follows R5 (DSM: passive timing detection only, already in the `protocols` catalog); the research write-up was stopped by a safety check |
| R4 | FrSky R9: not pursued | – | dropped |
| R6b | not pursued | – | dropped |
| R10 | not pursued | – | dropped |
| R11 | not pursued | – | dropped |
| R5 | DSM2 / DSMX: deferred (passive burst-timing detection only if taken up later; no identity work) | file 08 | deferred |
| R2f | ELRS cross-block tracking: not pursued | – | dropped |
| L1b | combining repeated Remote ID adverts: deferred. In one 34 ms block an aircraft sends ~1 advert per advertising channel, the 3 channels whiten differently, message types rotate and Location content changes, so identical adverts to combine are rare; worth it only across blocks (StreamAnalyzer) for static messages (Basic ID, Operator ID) | – | deferred |
| P1 | whole-pipeline latency to ms. **Measured (C++, 2 threads, one 2^21 block):** 10–16 s per block; front-end detection 0.15 s; receivers: digital_vtx 6–13 s, rc_link 4.8 s (2.4 GHz), dji ~3 s, wifi_ofdm(_scaled) 0.6–1.9 s. **Done:** Herelink PSS fold search only for carrier hypotheses in 2370–2520 MHz (Herelink is 2.4 GHz only): digital_vtx 12.7 → 8.9 s (5.8 GHz Walksnail), 7.6 → 3.5 s (5.8 GHz Wi-Fi); identical results at 2.4 GHz. **Cost map (C++ ms per 2^21 block, 2 threads):** 5.8 GHz: digital_vtx 3.5–8.9 s (blind_links ~60 %, blind_hops ~40 %, both dominated by slice IFFTs of lengths with large prime factors), dji ~2.9 s (band-gated already: 2.4 / 5.1 / 5.8 GHz only), wifi 0.6–1.9 s; 2.4 GHz: digital_vtx 6.2 s, rc_link 4.8 s, dji 2.8 s; 940 MHz: nr_ssb 5.7 s, rc_link 4.9 s, lte 3.4 s; 3.5 GHz: nr_ssb 6.5 s. **Finding:** the slice lengths cannot simply be rounded to FFT-friendly sizes: rate_for() ties the rate to an integer number of samples per Tu. **Done 2026-10-23 (exact: identical results):** NR SSB PSS correlation over next_fast_len(L) instead of the next power of two above L + 256 (the lags used never wrap): nr_ssb 6.8 → 3.65 s (n78), 10.1 → 5.4 s (1840), 5.8 → 3.1 s (940), PCI / MIB unchanged; digital_vtx blind band gate for cellular bands (G8): 1840 MHz 2.6 → 0.65 s; digital_vtx slice cache (6 most recent, read-only) + exact fma remainder in window_phases (replaces fmod, bit-identical on 57 M cases): 5805 MHz 8.75 → 7.66 s. **Measured limits:** digital_vtx slices have medium prime factors (rate_for), Bluestein is no faster; the rc_link cost is the LoRa stage-1 scan (every BW/4 sub-band x 8 SFs x 2 polarities x 3 BWs) and the fsk_scan local median filter; LTE already uses next_fast_len. Larger gains need algorithm changes that alter detection statistics (validate on testdata + synthetic SNR sweeps first). **Next targets, by gain:** nr_ssb (5.7–6.5 s wherever NR can exist), rc_link LoRa scan (~4.8 s), lte (3.4 s), digital_vtx blind slices (cache / reuse identical slices, batch IFFTs), dji (2.9 s) | – | in progress |

## 3. To research before adding
| # | Item | Why it is blocked |
|---|---|---|
| M7r | remaining model gaps: ICAO register (403), sub-250 g DJI models have no DOC serial range, product codes > 70 not confirmed: bench 2026-10-22 on 65 real recordings (file 13 §7): Mini 2 decodes (63 confirmed again); the Mini 4 Pro sends 8-symbol DroneID frames that do not decode (O4 encryption), so 93 stays unconfirmed; needs a decodable newer DJI (O3: Mini 3 Pro, Air 2S, Mavic 3, Avata) | sources blocked / need real decodes |
| D2 | Walksnail BPSK header symbols (one per antenna) + 6-bit frame counter | bench 2026-10-22 (`bench/walksnail_header/FINDINGS.md`): the 34 ms capture holds 4 frames; a ~9-symbol block per frame start is partly structured but not clean BPSK; needs a >= 0.5 s continuous Walksnail capture (64-frame counter cycle), ideally known 1- / 2-antenna units |
| R2b | ELRS FLRC sync word → UID[2..5] | the fixed 21-bit field is unpublished: needs a real FLRC capture |
| D6 / M4b | O4 Air Unit (Lite, 1 TX) vs Pro (2 TX) via tx_antennas | bench 2026-10-22 (`bench/o4_streams/FINDINGS.md`): the real Mini 4 Pro O4 bursts give kurtosis 1.70 with no Alamouti pairing (spatial multiplexing / DFT-spread / reference symbols): no verdict; needs the O4 reference-symbol map and known 1-TX / 2-TX O4 captures |
| T8b | DroneID 8-symbol payload layout | layout unverified |
| G3b | ELRS Gemini Xrossband: pair the simultaneous 900 MHz SF6 and 2.4 GHz SF7 legs | both legs are already seen separately; needs a capture to set the pairing rule |
| G6b | 250 kb/s XN297 toys (V911S, KF606, MJXQ E010 / Phoenix) and non-nRF toy chips (E012 / E015 HS6200, E129 / E010 r5 RF2500, E016H v2) | new PHY work (250 kb/s path, HS6200 scrambler / guard bytes, RF2500 4x FEC); **2026-10-28: PHY researched in file 19 (App. A / C / D) → batch K3 / K4** |
| B1 | Skydroid (H12 / H16 / T10 / T12 / G12 / H30) and SIYI (MK15 / MK32 / HM30) video downlinks: numerology, TDD (2026-11-27, file 20: DGCA type certificates show Skydroid T12 / T10 / H12 on 7 of 9 Indian agri drones: bench T12 first; capture plan in file 20 section 6) | unpublished; the dominant Indian agri links: need bench captures of the air units |
| B2 | DJI Neo / Flip Wi-Fi signatures; Mavic 4 Pro (O4+: same root 232 as the Mini 5 Pro?) | O4+ numerology done (S1, 2026-10-31); need captures |
| S2 | sync roots per product: confirm with a second unit of each model (O4 Mini 4 Pro 155, Air 3S 330) and add Air 3, Neo, Flip, Avata 2, Mavic 4 Pro; O4 root 155 (2026-10 fw) vs 291 (older fw): per firmware or per unit? (re-pair / update test on one unit); the O4 10 MHz-mode frame-start chirp (u/L ≈ 0.487) is not a plain ZC-601 / 301 | needs labelled captures |
| S3 | non-ZC fixed symbols in the fingerprint: first-difference pattern D = A[n+1]A*[n] per symbol, similarity |mean D_i D_j*| (timing / channel phase cancel; data ~1/sqrt(T)) → repeated-symbol groups. Bench 2026-11-01 (`fixed_syms.py`, 20–230 ms per link): Mini 4 Pro = ZC at position 0 + comb-4 reference symbols every 4 (and a 12-symbol repeating payload in 4 bursts: repeats ≠ sync, so require the same position in most bursts); Mini 2 = per-slot ZC every 7 in all bursts; Walksnail-like 5805 MHz = **two consecutive comb-2 symbols once per 70-symbol (7.2 ms) frame** (sim 0.89; comb-3 flat, so not an 802.16e preamble despite the WiMAX numerology); Phantom 4 LB2-like = weak (2 of 4 bursts) | bench; needs labelled Walksnail / Autel / AR8030 captures before a library field |
| S4 | issues found 2026-10-31: DJI receiver drops the O4+ burst-start ZC (`_local_bursts` lead limit P + 256 < P + 272); a hopped O2 link reported as two links (2430.5 / 2435.5 MHz); false 'unknown OFDM link (38.17 kHz)' on the Mini 2 SE capture; swept-jammer false alarm on bursty Wi-Fi (5743 MHz, Mini 5 Pro capture); O4 video band placed at 2443–2459 MHz instead of ~2451.8–2469 (Mini 4 Pro capture); a continuous 1 Mb/s 802.11b client on ch 6 labelled 'unknown OFDM' (2440 MHz Pluto capture 20261026_173103_441). 2026-11-27: the 5743 MHz "swept jammer" on the Mini 5 Pro capture is a MikroTik point-to-point link in TDMA (two radios, ~2 ms frame, 32 FCS-valid MPDUs), and Wi-Fi below the lower band edge folds in as "unknown" at 5796.7–5800.7 MHz. 2026-11-01: the 38.17 kHz link is the whole-capture path on the O2 video after its hop, now labelled 'short or hopping bursts' (still to merge into the hopped link); the 2081 MHz 15 kHz link in D_20260211-161341 (PLAN G8 note) has no LTE PSS (normalised 0.07 vs 0.51 on LTE B40) and no repeated symbols: not an aliased B1 downlink, identity open | to fix (bench first) |
| B3 | analog-receiver LO leakage (RX5808 / RTC6715: CW on even MHz = channel − 479 MHz, scanning) as a ground-station detector | hypothesis from UNKNOWN_SIGNAL_4 (2026-10-22); needs a goggles-only capture |
| B4 | Ghost / Tracer, ACCESS, AFHDS 3, FASST, Parrot MARS, Skydio Connect MH, RubyFPV | unpublished / encrypted: timing or band "-like" labels after bench captures |
| B5 | **Indian defence links, bench** (file 22 §4): ideaForge SWITCH / NETRA / Q6 (2420 + 2460 MHz: hop width / dwell / period, video numerology, unit ppm), Army FPV kit (915 / 2440 / 5800), Asteria / Zuppa / IG Drones video, HAL UDLU 1000A (450–500 MHz, validates I1), C-band LOS links (only with authorisation), a Silvus / MPU5 / Mobilicom radio | no PHY published for any Indian link; make-level labels need captures |
| D8b | HDZero 17 MHz narrow mode (RunCam Nano 90) and Shark Byte numerology | no capture: needs an HDZero VTX with the Nano 90 camera in 540p90 (expect 11.1 ms frames) and a Shark Byte TX |
| D8c | HDZero video picture from the JSCC subcarriers | the sample-to-subcarrier mapping is unpublished; research only (would need equalisation via the pilots, then the mapping) |
| K6 | **Boxer 4in1 bench captures** into `testdata/live` (one per family: FrSky D8 / X / X2 / L, AFHDS 2A, FlySky, Hubsan, DSM2 / DSMX, Devo, Bayang, a 250k XN297 protocol, Kyosho, HoTT, Hitec; LOs 2420 + 2460 MHz; record protocol + RX_num); plus one genuine FrSky D8 TX for K5 | nothing in testdata holds a Multiprotocol signal: every K item stays synthetic-only until then (file 19 §7) |

## 4. Validation log
- Batch W (2026-10-25, Wi-Fi field gaps): pytest 380 (+1 skip), si_tests 129/129 (23 253 assertions; `vectors/wifi_field`
  new, `vectors/wifi` and `vectors/devices` regenerated), modularity 0. Cost (Python): HE-SIG-A ~2 ms per HE PPDU, BSS
  link profiles 0.34 ms per 150 PPDUs. Regression vs g8to14 (`out/regress_wbatch_diff.log`, with P1 and the DroneID
  fixes): changed on 4 of 50 inputs, all intended: D_20251119-183758 (real DJI Enhanced Wi-Fi, 5 MHz) gains
  ", drone link-like (DJI-like)" (identity: SZ DJI OUI); HE PPDUs at their HE-SIG-A bandwidth (80 MHz) form their own
  "(HE)" signals on LIVE_WIFI_5755MHz / LIVE_OFDM_VTX_5805MHz / real_ht_mcs1_5240 (two unknown energy pieces at
  5753 / 5755 MHz become one at 5751 MHz). Parity (`--refresh --threads 2`): **50 / 50 identical**.
- Batch G1–G14 (2026-10-23): pytest 368 (+1 skip), si_tests 124/124, modularity 0. Regression G1–G7 vs pal1 changed 0/0
  on all 49 inputs; G8–G14 vs G1–G7 changed 0 on 49 of 50 inputs, the one change being the intended G8 band widening:
  D_20260211-161341 gains a 15 kHz-SCS CP-OFDM link at 2081.0 MHz (14 MHz, ~10 % duty, 7 dB; "-like", not the documented
  Microhard link at 2069 MHz; unknown, worth a bench check). New input LIVE_MIMOSA_4880MHz_weak (G13) decodes. Parity
  (`--refresh --threads 2`) **50 / 50 identical** (rc_link 44/44, digital_vtx 6/6, adsb 2/2). Earlier parity attempt
  stalled only because the Mac slept on battery: runs now under `caffeinate -i`.
- 2026-10-21: pytest 224/224; regression diff only fixed 5 false COFDM links; parity 47/47.
- 2026-10-22 (after L1 / D7 / T7 / A7 / A5): pytest 242/242, si_tests 91/91, regression only BLE gains, parity 47/47.
- 2026-10-22 evening, batch 2 (FrSky, AFHDS 2A, XN297, blind frame, model level M0–M5 / M8, + earlier batch items):
  pytest 315/315, si_tests 105/105. Regression vs l1b: no change from the new RC decoders or the model fields; the
  DVB-T2 P1 search (D5) gave 6 false links on real captures (ADS-B, weak analog VTX, clipped 940 / 899 MHz) → fixed
  with an S1 / S2 margin gate (≥ 0.4; real P1 ≥ 0.74 at −6 dB); re-run on those inputs: changed 0/0. Parity (`--refresh --threads 2`): **47 / 47 identical** (rc_link 44/44).
- 2026-11-28, batch A (A1-A4 association / tracker / non-DJI rows / hop trains, LTE MIB + SIB1, Mini 5 Pro uplink): pytest 528 passed (1 skipped); si_tests 176/177 (only the known stale rc_link Phantom 4 vectors); regression vs hops_after: only LTE changes (SIB1 decoded -> operator, status success; LIVE_760MHz PLMN 404-999 flagged lte_network_anomaly; LIVE_LTE_B40_2344MHz unknown fragments inside the MIB-measured 20 / 10 MHz carriers absorbed, 13 -> 5 signals); no hop-train label on any testdata capture (none holds a non-DJI hopping link); C++ parity 55/55 identical.
- 2026-10-22 late, batch 3 (T4 802.15.4, R2d ELRS hop recovery, M6 DJI hop timing): pytest 326/326, si_tests all pass;
  regression vs batch2: no change from the batch; the only differences are the DVB-T2 P1 false links removed by the
  margin gate (8 in total: also 3 on Analog_20260804 near 5 GHz and 1 on D_20251119-165139). Parity 47 / 47 identical.
- Batch 4 (P1 step 1: Herelink band gate): regression vs batch3 changed 0/0 on every input (Python wall time e.g.
  Wi-Fi 5755 33.9 → 16.1 s, Mimosa 4880 39.1 → 23.5 s; the 5805 Walksnail run rose 48 → 75 s under 2-worker load, 15 s
  alone); parity 47 / 47 identical. C++ digital_vtx 12.7 → 8.9 s (5805), 7.6 → 3.5 s (5755).
- User 2026-10-22: complete every PLAN item first; keep each new capability in milliseconds (time it); broader
  optimisation (P1) later, when needed for specific signals.
- Batch 5 (D3 hop signatures, L1c XN297 soft demod, T5 FLARM): pytest 329, si_tests all pass; regression vs batch4
  changed 0/0 on every input; parity 47 / 47 identical.
- After batch 6 (2026-10-22): real-recording check of DroneID codes (file 13 §7) -> fixes: 8-symbol candidates include
  the Mini 4 Pro (measured), and a decoded product name from the external decoder ("Mini 2") is used as the model
  (it was reported as an unknown code). Unit tests + vectors pass; regression on the 3 DJI inputs changed 0/0, parity
  47 / 47 identical.
- Analog PAL colour (2026-10-22, user-confirmed PAL colour camera, `LIVE_ANALOG_VTX_PAL_5740MHz`): the colour test
  missed the real PAL burst (energy −0.7 dB: porch / sync-edge leakage in the 1.8 µs gate, references aliased);
  fixed with a per-line detrend and an in-band reference grid (Py + C++) → PAL, coherence 0.875, 6.7 dB. Regression vs hdzero1
  changed 0/0 on all 48 inputs; parity **49 / 49 identical**.
- D8 HDZero (2026-10-22): pytest 343 (+1 skip), si_tests 113/113; regression vs batch6 changed 0/0 on all 47 inputs;
  parity **48 / 48 identical** (new input LIVE_HDZERO_5658MHz: digital_vtx 5/5).
- Batch 6 (M7a–d, R2e, R3/T6; R4 / R6b / R10 / R11 not pursued): pytest 337, si_tests all pass; regression vs batch5
  changed 0/0 on every input; parity 47 / 47 identical.
- Batch S (2026-10-31, sync fingerprint S1): pytest 489 passed (+1 skip), si_tests 161/163 (the 2 failures are the stale rc_link FSK/BLE Phantom 4 vectors, pre-existing, untouched); digital_vtx vectors regenerated (only the additive `sync` / `system_id` fields changed), `test_rx_digital_vtx_sync` == python; modularity 0 violations; parity LIVE_DJI_* 3/3 identical. Full regression + parity of all testdata pending (with the low-SNR batch).
- Batch S+ (2026-11-01, old-firmware Mini 4 Pro `LIVE_DJI_O4_MINI4PRO_OLDFW_5770MHz`): ZC-601 root 291 at the frame start (2026-10 firmware: 155) at link SNR 4.8 dB; sync.py gains the burst-start first-difference test (2b), frame refinement from the sync times (`frame_us`; bursts gave 2.406 ms, true 2.5; a 1.8 ms frame-timing jump in the capture) and drops unresolved clusters < 3 symbols; catalog root 291 → Mini 4 Pro-like. pytest 491 passed (+1 skip), si_tests 162/163 (the stale rc_link Phantom 4 vectors), sync vectors + o4_low / o4_jump == python, digital_vtx ref unchanged, modularity 0, parity LIVE_DJI_* 4/4. Open: the O4 10 MHz-mode frame-start chirp (u/L ≈ 0.487 on the 2025-11 capture) is not a plain ZC-601 / 301 (unresolved); root 155 vs 291 per firmware or per unit unknown (needs a second unit on either firmware).
- Batch R (2026-11-01, review of the research OFDM items with the recipe): the regression syncS (before R) vs wbatch showed the DJI_Mini_2 O2 capture labelled '(DJI O4+)' and 3 whole-capture 'low SNR' links, all strong (23.6–34.6 dB) artifacts / uplinks. Fixes: O4+ ZC-1201 cadence 'lead' (position −1), O2 slot = 7 or all multiples of 7; numerology catalog O4+ row (Mini 5 Pro measured) and O2 x.5 MHz raster; catalog frame from a sync sequence on the frame grid; whole-capture links >= 20 dB → 'OFDM link-like (...), short or hopping bursts' (`unsegmented`), conf 0.45. Tests: catalog cadence cases (Py + C++ vectors), strong-unsegmented plugin label. 2b on every symbol tried: 49 vs 6 Mini 2 slot ZCs but ~2x the fingerprint cost and the answer was already right → burst starts only.
- Batch M3 (2026-11-27, first user-confirmed **DJI Mini 3**: `testdata/live/LIVE_DJI_O2_MINI3_5840MHz`, FPGA recording
  `news_drone_recordings/test_signal-20261119_113225_5840MHz` ch 1 chunk 10): O2 20 MHz video at 5835.505 MHz,
  contiguous ZC-1201 root 1025 every 0.5 ms slot, 5 ms frames, SNR 9.3 dB; library: "DJI OcuSync video_20MHz (DJI
  OcuSync 2 (O2))", model unresolved (correct: no DroneID / uplink in the 33 ms block). The Mini 2 roots 820 / 754 /
  218 all come from one aircraft (DroneID serial 3NZCK1H0), so the O2 root is per link, not per unit / model; catalog
  evidence text updated (Py + C++ + sync_ref.json). Label fixes (Py + C++ + ref.json): O3 system name listed "Mini 3"
  (it is O2; only the Mini 3 Pro is O3); O2 system name now "Mini 2, Mini 2 SE, Mini 3, Air 2, Mavic 2". Open: model
  from the same session's DroneID (code 87) / uplink hops (RFUAV Mini 3 3.5 MHz / 0.56 ms / 5.96 ms) to validate the
  HOP rule on a real Mini 3. pytest (sync, drone_models, modularity) 64 pass; si_tests digital_vtx / sync / catalog
  17/17 (full suite: only the pre-existing rc_link Phantom 4 vector case fails). Regression m3_before vs m3_after on
  the 5 DJI inputs (Mini 2, Mini 2 SE, Mini 3, Mini 4 Pro x2): changed 0/0 on every input, the new O2 evidence text in
  6 places; parity 5/5 identical (68 signals).
