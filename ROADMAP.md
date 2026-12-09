# Signal intelligence system: global roadmap

**Last synced:** 2026-12-09 14:00. Sources: 24 sessions up to 07445bae, the trackers, `git status`.
**How to use:** run `/si-roadmap` (status), `/si-roadmap gaps`, `prioritise`, `next` or `data`.
This file is an **index**. The detail lives in the files it links to. Keep it under about 400 lines.
Every session that finishes a significant piece updates "In flight" and the change log.

## 0. Mission
> "ultimately we are trying to build a signal intelligence system … you will do the research and add all the
> features, I will help you in getting the data" (user, 2026-12-09)

The system must:
- detect, localise, identify and decode **every** signal from 300 MHz to 6 GHz in India, not only the strongest;
- work from IQ samples, never from spectrogram images;
- be research-driven;
- reach model and unit level where possible;
- find drones, including autonomous ones with no video link;
- run in milliseconds on edge hardware (C++);
- give the same output on any board.

Two repositories:
- `spectrum_intelligence`: the library (Python reference plus a C++ production port);
- `../signal-vault`: acquisition, the Signal Intelligence viewer and the review boxes.

## 1. Where we are (2026-12-09)

**Summary:** 23 receivers and 27 plugins. In `schema/capabilities.json`, 42 technologies are proven on real
captures and 47 are research-only (spec plus synthetic signals). Everything is ported to C++ except the DroneID
payload decoder. A lot of recent work has passed tests but not yet the full regression and parity check, and
the work is committed locally (2026-12-09) but still unverified on testdata.

| Domain | Have, proven on real captures | Have, research-only | In pipeline | Missing |
|---|---|---|---|---|
| Wi-Fi / BLE / ISM | 802.11a/g/n/ac/ax headers, HT payloads + MAC; non-standard clock; 802.11b; BLE adverts; ESB 2 Mb/s; LoRa | BLE Remote ID and trackers, BR/EDR LAP; 433 MHz remotes / TPMS; drone-over-Wi-Fi verdict | 802.11b with no header; BT bursts on top of Wi-Fi; more TPMS; BR/EDR UAP / EDR | VHT/HE payloads (80 MHz does not fit the Pluto); HaLow; ESP-NOW LR |
| Drone video | DJI O2/O3/O4/O4+ (ZC root, model-like); Herelink; HDZero; blind CP-OFDM any make; analog video (colour picture) | COFDM/DVB-T; sync catalogue; tx_antennas | HDZero picture (D8b/c); DJI bug list (DT S4) | Skydroid / SIYI / Autel PHY (B1); Walksnail header (D2); O4 1-TX vs 2-TX |
| Drone RC / telemetry | ExpressLRS (link CRC, roles per packet, 2.4 GHz CR_LI); DJI uplink hops; FSK RC links | Crossfire, FrSky, AFHDS, toy protocols, SiK/MAVLink, mLRS, hop trains, DSSS links | batch K (Boxer 4in1 / toy drones); CT2 whole CRSF frames | FLRC UID (R2b); Gemini pairing (G3b); Ghost / Tracer / ACCESS (B4) |
| DroneID / Remote ID | DJI DroneID O2/O3 (Python only) | F3411 Wi-Fi/BLE, GB 46750 | C++ DroneID payload (T8) | O4 DroneID (encrypted); 8-symbol layout (T8b) |
| Cellular | LTE PCI + MIB + SIB1 (operator); NR SSB + MIB; GSM FCCH/SCH, uplink TSC | network-anomaly checks | LTE TDD SSS; NR carrier fragments | GSM MLSE + BCCH SI; NR SIB1; UMTS CPICH; NB-IoT/LTE-M; phone uplinks (on hold) |
| PMR | analog FM + DCS/CTCSS; TETRA BSCH; DMR CC/CSBK; NXDN | AM voice, APRS | – | TETRA SYSINFO; DMR LC; NXDN LICH; dPMR; P25 |
| Aviation / maritime / navigation | ADS-B / Mode S; S-band radar | UAT, Mode A/C, ILS/VOR, AIS, radio altimeter, named radars | ADS-L O-band | ACARS / VDL2 / DSC (blocked); everything below 300 MHz needs another receiver |
| GNSS / satellite | – | GPS, BeiDou, GLONASS, NavIC acquisition, spoofing and jamming checks | GPS L5, Galileo E1, NavIC S/L1 | satphone detection (research file `satcom/01` §8, not built); decode blocked |
| Jammers / EW | swept jammer | barrage / noise-FM; oven detector (1 capture) | spot jammer, multi-band counter-UAS jammer | hopping jammers |
| System | StreamAnalyzer, EmitterTracker, emitter association, sweep tools, review queue, viewer, C++ video library | control vs telemetry rules | latency P1 (C++ takes **10–16 s per block**; goal is ms) | **grouping unknowns + ML classifier; geolocation / DOA (no research yet); alerting** |

Details:
- what we have: `README.md`, `c++/README.md`, `testdata/README.md`;
- pipeline: `research/drone_transmitters/PLAN.md` (DT), `research/signal_gaps/PLAN.md` (SG), `research/satcom/01_satphones.md`, `bench/live_lo/FINDINGS.md`.

## 2. Agreed priorities
None agreed yet. **Proposed** (Claude, 2026-12-09), awaiting `/si-roadmap prioritise`:

| # | Item | Why | Needs data? |
|---|---|---|---|
| 1 | ~~**Secure the work**~~ **DONE 2026-12-09:** 7 commits in spectrum_intelligence (c459160..76e3378), 2 in signal-vault (56d6f24, 379d461), local only, not pushed | – | – |
| 2 | **One combined regression + parity run** that closes batches CT, I, S, the oven v3, the 802.11b edge fix and the blind OFDM multi-link fix. Regenerate `vectors/rc_link/ref.json` first; fix the stale docs (§8) | everything since 11-28 is unverified on testdata; the docs contradict the code | no (your approval, about 1–2 h) |
| 3 | **Unknowns:** group them across snapshots, then classify them | "detect every signal": unknowns are where the system is blind; this multiplies coverage | uses existing captures + review boxes |
| 4 | **Latency P1:** the heaviest receivers (nr_ssb, LoRa scan, lte, digital_vtx, dji) from seconds to ms | an edge system that takes 10–16 s per block cannot work live | no |
| 5 | **Drone links India actually flies:** Skydroid T12 / SIYI (agri), Walksnail, Boxer 4in1 protocols (batch K is ready now without data) | the biggest blind spots for drone detection in India | yes (§6) |
| 6 | **Autonomous drones from telemetry** (parked, research file 24): prove SiK/MAVLink on real captures, then the per-box classifier | the stated end goal: drones without a video link | yes: a SiK radio + flight controller |
| 7 | **Geolocation / DOA research:** you have a 4-channel FMCOMMS5 and a `DOA-Estimation` project | SIGINT needs *where*, not only *what*; there is no research file yet | multi-channel captures (after the FMCOMMS5 buffer fix) |
| 8 | **Cellular depth:** GSM MLSE → BSIC / SI; NR SIB1; LTE TDD SSS | operator and cell identity on every carrier | no (testdata) |
| 9 | **Fewer false signals:** own-clock spurs (LIVE #3/7/11/13), image confirmation, duplicate reports | false labels across the whole sweep | no |
| 10 | **PMR network identity:** TETRA SYSINFO, DMR LC, NXDN LICH | public-safety network identity | maybe |

## 3. In flight / incomplete (by session)
Resume with `claude --resume <id>`. State: DONE, INCOMPLETE, or WAITING (on you).

| Session | Topic | State | Next step |
|---|---|---|---|
| 07445bae | ExpressLRS 2.4 GHz CR_LI, control/telemetry roles CT1–CT9, single-packet roles; skills `/park-topic`, `/review-queue`, `/si-roadmap` | WAITING | approve regression + parity (§4) |
| 602da10c | Indian defence links, batch I (I1 dsss_link, I2, I3, I5, I6) | INCOMPLETE | Python regression ran (`out/regress/batchI`); diff against batchA, parity and data tests never ran |
| efd6b13a | 4 review boxes on `CONTROL_ONLY_20261208_131654_675` (2443–2449 MHz, 0.6–1.1 ms, every ~4 ms) | INCOMPLETE (hit the 5 h limit) | `/review-queue`: the boxes are in `spectrum_intelligence/signal-vault-data/review/` |
| b79d08cb | oven v3, review-box tool, 802.11b edge fix | WAITING | fix the 802.11b no-header case and BT-on-Wi-Fi first, then run the regression? |
| bad7fbe2 | analog video quality + latency (Py + C++ + libsi_video) | WAITING | decode the 70 fmcomms5 snapshots from their first piece only? All analog work is uncommitted |
| c6df4e23 | HDZero picture decode | WAITING | run Kepyur (GPL, oracle only) once on `LIVE_HDZERO_5658MHz`? |
| a23d8a7d | fmcomms5 2440 MHz Bluetooth hopper LAP 7F319C | INCOMPLETE (connection lost) | finish, or drop if the later BR/EDR work covers it |
| 9d8646e5 (signal-vault) | ci16 saving; fmcomms5 16 MiB tear | WAITING (your hardware test) | new Ethernet adapter: 4 ch × 2M, then 2 ch × 2M |
| 34d317a5 (signal-vault) | dataset standardisation, GCS push (`docs/dataset-plan.md`) | INCOMPLETE | push tool not built; partly continued on the other machine |
| d6c6b3fe (signal-vault / SAM pipeline) | control-signal spectrogram renderer | WAITING | port the renderer into signal-vault + per-burst features? |
| 39f70ee7 | 12-08 analog flight metadata from the OSD | DONE | optional: conceal lines hit by Wi-Fi bursts |
| 892170ed, 98c12100, 5941ff43, 8b45088e | firmware / multi-drone; batch A; Pluto tuning | DONE | – |

## 4. Waiting on you
1. ~~Commit~~ done 2026-12-09 (local). Still to decide: push? `python/w1200.jpg` (stray image) and signal-vault `news_drone_recordings/` (6.4 GB data) were left untracked.
2. **Regression + parity** on all of `testdata/`. It covers CT1–CT9, batch I, batch S, the oven, the 802.11b fix and the blind OFDM fix. About 1–2 h on the charger.
3. Session questions: b79d08cb (fix order), bad7fbe2 (first-piece decode), c6df4e23 (Kepyur oracle run), d6c6b3fe (renderer port).
4. **Blocked by a decision, not data:** satphone decode (SG S1/S2), phone uplinks and fake base stations (SG S4/S5), ACARS / VDL2 / DSC (SG S16–S18), DSM demodulator (G11).
5. **Agree the priorities** in §2.

## 5. Pipeline (pointers only)
- **Done, needing the regression:**
  - DT batch CT (CT1–CT9) and batch I;
  - DT S1 (sync fingerprint), S5 (O4+ uplink);
  - SG batch S (S3, S6–S15, S19–S21);
  - GSM uplink detector; LTE edge gate.
- **Ready to implement:**
  - DT batch K (K1–K5);
  - DT S4 (DJI bug list);
  - LIVE fixes #3/4/5/6/7/9/11/13 and the 896–2012 #5;
  - SG extras (TPMS families, BR/EDR UAP / EDR, spot and multi-band jammers, GNSS L5 / E1 / NavIC);
  - LTE extended CP / segmentation;
  - analog cross-block averaging;
  - COFDM TPS across blocks.
- **Long-standing list** (CLAUDE.md "Next work"): TETRA / DMR / NXDN fields, GSM MLSE, NR SIB1, UMTS CPICH, DVB-T2 L1, grouping unknowns + ML, acquisition fixes.
- **In progress:** P1 latency (DT).

## 6. Data I need from you (merged capture plan)
Rules for every capture:
- SigMF ci16;
- note the make, model, firmware, mode and distance;
- folder labels are only claims and are checked on arrival;
- capture tool: `capture_testdata.py` for testdata, signal-vault for sessions.

Session plans:

| # | Session plan | Unblocks |
|---|---|---|
| D1 | **Skydroid T12** (then H12 / T10 / H16, SIYI MK15, Autel): LOs 2420 + 2460, types A + B + C (research file 20 §6) | B1, A4: the main Indian agri links |
| D2 | **Walksnail ≥ 0.5 s continuous** at 5.8 GHz, a known 1-antenna and a known 2-antenna unit | D2, tx_antennas |
| D3 | **ExpressLRS extras:** FLRC mode (F500/F1000); Gemini Xrossband (900 + 2.4 GHz together); 1–2 s with a GPS receiver; SX1280 2.4 GHz for about 1 s | R2b, G3b, CT2, the CT9 sign |
| D4 | **RadioMaster Boxer 4in1:** one capture per protocol (FrSky D8/X, AFHDS 2A, Hubsan, DSM2/X, Devo, Bayang, 250k XN297, Kyosho, HoTT, Hitec) + a genuine FrSky D8 | batch K, K6 |
| D5 | **SiK / RFD900 + flight controller** (433 / 868 / 915 MHz), ≥ 1 s, vehicle and GCS both on | autonomous-drone telemetry (file 24), CT4 proof |
| D6 | **DJI:** a decodable O3-era drone (Mini 3 Pro / Air 2S / Avata) DroneID; second units of the Mini 4 Pro and Air 3S; a re-pair test; known 1-TX / 2-TX O4 air units | M7r, T8b, DT S2, D6 |
| D7 | **GNSS L1** with an active antenna + bias-tee, sky view, ≥ 1 s | SG S3 thresholds, proof |
| D8 | **433 MHz:** remotes, a KeeLoq car key, TPMS; a phone + BT headset streaming at 2440 MHz | SG S6, S7 proof |
| D9 | **Iridium** 1621.25 MHz, open-sky antenna, 10–30 s (promised 11-28; still missing) | satphone detection (`satcom/01` C1–C2) |
| D10 | **Re-capture the 300–6000 MHz sweep** with flushed buffers | replaces the stale 2026-10-04 sweep |
| D11 | Analog flight at 50–55 dB gain, away from Wi-Fi ch149; PMR446 **with speech**; a goggles-only capture (B3) | analog / voice / B3 |
| D12 | **fmcomms5** after the adapter test: 2 or 4 synchronised channels, clean | DOA research (§2 #7), board-agnostic proof |

## 7. Candidates: gaps found, not yet in any tracker
| Gap | Why it matters | Value | Effort |
|---|---|---|---|
| Geolocation / DOA (multi-channel phase, TDOA across boxes) | SIGINT needs position | H | L |
| Unknown grouping + classifier (features → clusters → learned labels) | coverage of the unknown | H | M |
| Alerting / threat scoring (drone present, jammer, fake cell) | turns detections into decisions | H | M |
| NB-IoT / LTE-M, n79 | IoT trackers and modems on drones | M | M |
| dPMR / P25 detection | public-safety coverage | M | S |
| Cellular-modem drones (LTE dongle, Elsight) | autonomous drones over LTE | M | L (needs uplink work, on hold) |
| Meteorological satellites 1675–1710 MHz | band otherwise unexplained | L | S |

## 8. Housekeeping / doc debt (fix with the next regression)
- **ExpressLRS 2.4 GHz** is decoded (CT8), but these still say it is not: README limitations (~L971), the rc_link README (L31–33, L278), `testdata/README.md` `LIVE_ELRS_2G4_2440MHz`, and the `expresslrs` proof in `schema/capabilities.json`.
- **LTE MIB/SIB1** has been decoded since 11-28, but README L894 and CLAUDE.md "Next work" still list it as missing.
- **GNSS:** the gnss README L56 and the C++ README row say GPS only; the last commit added BeiDou, GLONASS and NavIC.
- **README:** schema 1.3.0 → 1.5.0; the digital_vtx search range in the limitations is old; the parity counts are mixed (25 / 47 / 55 / 65).
- **CLAUDE.md:** "continue the live sweep from 3000 MHz" is stale (3000–6000 MHz was done 2026-10-16). The review folder: the boxes are in `spectrum_intelligence/signal-vault-data/review/`, but the docs say `../signal-vault/...`.
- **Proven tags to re-check:** `dmr` (live CSBKs fail the CRC); `fsk_rc_link`; the `dji_droneid` proof capture.
- **Rule tensions:**
  - C++ has no DroneID payload decoder (T8);
  - the Python NR receiver uses py3gpp (AGPL) against the import rule;
  - the C++ README rc_link row omits CR_LI.

## 9. Parked / blocked
- **PARKED** 2026-12-08: per-box (YOLO) control vs telemetry → protocol classifier. Research file 24; resume with `/park-topic resume`.
- **Blocked by decision:** see §4 item 4.
- **Dropped or deferred** (DT): R4, R6b, R10, R11, R2f, R5, L1b, W5, W8, I4.

## 10. Sessions index
Digests: `python3 ~/.claude/skills/si-roadmap/session_digest.py --out <dir>`.
- **Relevant sessions:** 07445bae, 602da10c, efd6b13a, b79d08cb, bad7fbe2, c6df4e23, a23d8a7d, 39f70ee7, 892170ed, 98c12100, 5941ff43, 9d8646e5, 42d96650, 34d317a5, d6c6b3fe, 8b45088e.
- **Not about this system:** alarm, player (3), ping (2), the Wi-Fi password question, disk cleanup.
- **Other project folders with no sessions:** DOA-Estimation, fpga-records, qc-plateform, wifi-decoding, Annotation-tool, droneid-release.

## 11. Change log
- 2026-12-09: committed all work in both repos (9 local commits, not pushed).
- 2026-12-09: roadmap created from 24 session digests and the trackers (session 07445bae).
