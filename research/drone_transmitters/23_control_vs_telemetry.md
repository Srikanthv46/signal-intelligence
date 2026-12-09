# 23 — Control vs telemetry on air: which packet is which, per protocol

Research 2026-12-08 (user request: "I should be able to understand whether any packet is control or telemetry",
"for all the protocols", "to be certain", "you can keep confidence if needed"; everything research-driven).
Read only: GPL firmware (ExpressLRS, Multiprotocol, mLRS, OpenLRSng, Betaflight, EdgeTX) was read as a reference,
described in prose with exact constants, **never copied**; the C++ library stays GPL-free.

**Direction words.** *Control* = ground side → aircraft (handset / TX module / ground station: sticks, commands,
SYNC). *Telemetry* = aircraft → ground (receiver / flight controller / vehicle: link statistics, sensors, position).

**Verdict scale used below** (the library's per-packet `role_certainty` should use the same words):
- **certain** — a protocol-defined structure that cannot occur in the other direction (a slot schedule, a
  direction-only channel, length, sync word or type byte, an addressed frame), read in firmware code or a spec;
- **high** — firm evidence that is not a protocol invariant (a convention, the meaning of a message, one reverse-
  engineering source, timing order);
- **inference only** — oscillator grouping, traffic volume or plausibility; the library reports `unknown` unless
  combined with a certain / high cue.
Every claim carries its tag: [code], [spec], [paper], [doc], [notes] (our notes / bench only), [calc], [U].
"Certain" in the library additionally needs one real capture (PLAN rule: proven only with a real transmitter).

## Overview

| Protocol | Aircraft transmits? | Strongest cue | Visible without decoding | Verdict | Real capture |
|---|---|---|---|---|---|
| **ExpressLRS** (all PHYs) | when TLM ratio ≠ off | slot N is the aircraft's iff N % TlmDenom == 0; handset silent then (Part A) | the periodic gap, a second oscillator | **certain** with a SYNC packet, or ≥ 2 link-verified packets + two oscillators (sub-GHz LoRa / GFSK, payload decodable) | **yes** — `LIVE_ELRS_DUAL150_915MHz`: RX, TX, RX at TLM 1:2 |
| ExpressLRS SYNC packet | – | type 0b10 is uplink-only | no | **certain** | no (SYNC decode validated on synthetic packets) |
| ExpressLRS 2.4 GHz LoRa (CR_LI) | yes | slot rule with the nonce: CR_LI decoded since 2026-12-08 (07 §5, `lora_phy.decode_li`) | gap + oscillator | **certain** (bench captures, link CRC seed) | yes (bench) |
| ExpressLRS 2.4 GHz FLRC | yes | slot rule needs the nonce, payload not decodable here | gap + oscillator | **inference only** today | no |
| **CRSF payload** (in ELRS / Crossfire telemetry) | – | extended frames (type ≥ 0x28) carry destination/origin addresses; sensor frames (GPS 0x02, battery 0x08, baro 0x09, attitude 0x1E, flight mode 0x21 …) | no | **certain** (addressed) / **high** (sensor types) | baro 0x09 chunk on the bench |
| **TBS Crossfire** 150 Hz normal | yes | uplink channels 0–49, downlink n+50; 23 B vs 13 B (≈2.9 vs 2.0 ms) | **yes** (channel, duration) | **high** (one RE source) | no |
| Crossfire RACE / 868 CE / AU / 50 Hz | yes | plan unpublished | order, oscillator | **inference only** | no |
| **MAVLink** (over SiK, mLRS, Wi-Fi …) | yes | HEARTBEAT type 6 + autopilot 8 = GCS; directional message set (RC_CHANNELS_OVERRIDE, COMMAND_*, PARAM_REQUEST_* up; BATTERY_STATUS, GLOBAL_POSITION_INT … down) | no | **certain** (GCS heartbeat, spec-stated directions) / **high** (vehicle-meaning messages, sysid 255 convention) | no |
| **SiK** radio layer | yes | none: both radios identical, roles negotiated | oscillator only | **inference only** (AES on: nothing beyond volume) | no |
| **mLRS** | yes (when synced) | status `frame_type`: 0 / 3 ground-only, 1 aircraft-only (in clear even with privacy) | order: ground frame first after the hop | **certain** (decoded) / **high** (order) | no |
| **OpenLRSng** | if telemetry enabled | downlink always 9 B; uplink 7–21 B (default 11) | duration, order | **certain** (length) | no |
| **FrSky D8** | yes | own hop slot every 4th 9 ms slot; byte 6 count ≤ 10; same length 0x11 both ways | slot timing | **high** | no |
| **FrSky D16 / LBT** | yes | length 0x0E vs 0x1D (0x20 LBT v1), same channel, 5.2–8.6 ms after | **yes** (duration ≈ half) | **certain** | no |
| **FrSky R9** | unless disabled at bind | 26 / 14 B vs 13 B, TX ID at bytes 9–10 + seeded CRC | timing (EU: same air time) | **certain** (decoded) | no |
| **FlySky AFHDS 2A** | yes | type byte 0x58 / 0x56 control, 0xAC telemetry; 0xAA shared (byte 9 = 0xFD settings) | no | **certain** (0x58/0x56/0xAC) / **high** (0xAA) | no |
| **Graupner HoTT** | yes | 50 B vs 22 B; sync 2C6E in Sync mode | **yes** (3.7 vs 1.9 ms) | **certain** | no |
| **Hitec Optima** | yes | length 0x1A vs 0x0C; 5th burst after 4 control bursts | burst order | **certain** | no |
| **Spektrum DSM2 / DSMX** | telemetry receivers only | 16 B telemetry, byte 0 sensor address vs maker-ID bytes | position in frame | **high** | no |
| **RadioLink** | on request bit | 0x21 vs 0x0F, telemetry echoes TX header | duration | **certain** | no |
| **Hubsan** | yes | type 0xE0 / 0xE1 + checksum | no | **certain** (decoded) | no |
| **Bayang / XN297 toys** | Silverware firmware only | type 0x85 + checksum; 5 ms cadence | cadence | **certain** (decoded) | no |
| FrSky V8, Futaba S-FHSS, Redpine | **no** (one-way) | every packet is control | – | **certain** (V8, Redpine) / **high** (S-FHSS) | no |
| **DJI OcuSync** | yes (video) | wide OFDM video down vs narrow 15 kHz OFDM hops up | **yes** | **high** (NDSS + bench) | yes (bench) |
| DroneID / Remote ID | aircraft only | broadcast by regulation / design | burst shape | **certain** (Remote ID) / **high** (DroneID) | yes |

## Position (lat / lon) carried by telemetry
CRSF GPS 0x02 (int32 deg×1e7, big-endian; ELRS / Crossfire, ~4 ELRS OTA4 chunks per frame); MAVLink
GLOBAL_POSITION_INT / GPS_RAW_INT (int32 degE7); FrSky hub GPS (D8) and S.Port 0x0800 (D16 / R9); AFHDS 2A sensors
0x80–0x82; HoTT GPS sensor 0x0A; Hitec 0x12–0x14; DSM GPS 0x16 / 0x17 / 0x26 and Remote ID 0x27; Remote ID /
DroneID broadcast (aircraft, home and pilot positions). Details and sources in the parts below.

## Library issues this research found
1. ~~`rc_link/detector.py` `_elrs_link` (and C++ `elrs_link`): direction by "more packets = handset" is wrong at TLM
   1:2 and labels the bench capture backwards~~ — **done 2026-12-08**: slot rule (Part A) in Python + C++, per-packet
   `role` / `role_certainty`, SYNC path; bench capture now telemetry / control / telemetry, certain.
2. ~~`rc_link/cc2500.py`: a FrSky D8 receiver's telemetry frame would be accepted as a D8 control packet (same length
   byte 0x11); D16 telemetry length (0x0E) is now known (was [U])~~ — **done 2026-12-08 (CT5)**: D16 0x0E decoded as
   telemetry (certain); D8 packets carry role unknown (the decoder never claimed control fields for D8).
3. ~~`rc_link/crossfire.py`: no AU grid; AU-mode packets would land on 915 channels 50–99 and be called downlink~~ —
   **done (CT3)**: 915 n ≥ 50 → link unknown + `au_overlap`; role from the measured packet length.
4. ~~`rc_link/xn297.py`: Bayang telemetry frames (0x85) not recognised~~ — **done (CT5)**.
4a. Found while implementing (CT5): `rc_link/hott.py` tried the 22-byte receiver reply only under sync 2C6E (Sync
   mode); MPM's normal reply uses D391 — **done**: both tried.
5. Remaining unknowns are listed at the end of each part ("could not confirm").

## Part A — ExpressLRS (slot schedule)

Sources (local GPL copy, read only; described in prose, no code copied):
- [E1] `src_gpl_reference/elrs/src_src_tx_main.cpp`: `timerCallback()` (l. 660), `TXdoneISR()` (l. 843), `SendRCdataToRF()` (l. 512), `GenerateSyncPacketData()` (l. 384)
- [E2] `src_gpl_reference/elrs/src_src_rx_main.cpp`: `HWtimerCallbackTock()` (l. 764), `HandleSendDataDl()` (l. 463), `LinkStatsToOta()`
- [E3] `src_gpl_reference/elrs/src_lib_OTA_OTA.cpp`: CRC seed (l. 34–38), `ValidatePacketCrcStd/Full`, `GeneratePacketCrcStd/Full` (l. 518–547)
- [E4] `src_gpl_reference/elrs/src_lib_OTA_OTA.h`: packet types (l. 19–24), OTA4 layouts (l. 60–100)
- [E5] `src_gpl_reference/elrs/src_include_common.h`: TLM ratio enum (l. 26–35); `src_src_common.cpp` `TLMratioEnumToValue()` (l. 257)
- [B1] bench capture 2026-12-08, `testdata/live/LIVE_ELRS_DUAL150_915MHz` (3 link-verified packets)

#### On air, the header does not say the direction [code]
- Uplink types: RCDATA 0b00, DATA 0b01, SYNC 0b10; downlink types: LINKSTATS 0b00, DATA 0b01 [E4 l. 19–24].
  A type-0 packet is RC data from the handset or link statistics from the receiver; the bits alone cannot tell.
- Both directions use the same CRC: seed = ((UID4 << 8) | UID5) ^ (OTA_VERSION << 8) [E3 l. 34–38], XOR the slot
  nonce for every non-SYNC packet [E3 l. 518–547].

#### The slot schedule decides it [code]
- Handset: every timer tick advances `OtaNonce` to N [E1 `timerCallback`]. After sending slot N−1, `TXdoneISR`
  computes `nextIsTLM = TlmDenom != 1 && (N % TlmDenom) == 0` and switches the radio to receive; the next tick
  then **returns without transmitting** [E1 `TXdoneISR`, `timerCallback` (`ttrpPreReceiveGap`)].
- Receiver: every tock advances its `OtaNonce` to N and calls `HandleSendDataDl()`, which transmits **only if
  N % TlmDenom == 0** (and connected, TLM not off, one response per slot) [E2 `HWtimerCallbackTock`,
  `HandleSendDataDl`]. Its CRC uses the same N [E3].
- So, with TlmDenom = d (2, 4 … 128; 1 = no telemetry) [E5]: **slot N belongs to the receiver iff N % d == 0,
  otherwise to the handset**. This is a protocol invariant, not a heuristic.
- Downlink content alternates: link statistics, then DATA chunks while the receiver has telemetry queued, up to a
  burst maximum, then link statistics again [E2 `HandleSendDataDl`].
- d is broadcast in every SYNC packet (`newTlmRatio`, offset by TLM_RATIO_NO_TLM) together with the nonce
  [E1 `GenerateSyncPacketData`]; our decoder already reads both from a CRC-verified SYNC packet.

#### Getting N from packets that hide it
- The receiver knows the low byte of the CRC seed per packet (GF(2) inverse; `elrs.crc_init`): lo = UID5 ^ N.
  For two packets with known slot distance k: lo_a ^ lo_b = N_a ^ (N_a + k), which constrains the low bits of
  N_a independently of UID5 (e.g. k = 1: XOR = 1 ⇔ N_a even).
- Enumerating UID5 (256) × d (7 values) and keeping the combinations where the receiver slots (N % d == 0) form
  exactly one oscillator group (each radio has one crystal) gives the role of every packet, or several
  candidates (then: unknown).
- With a CRC-verified SYNC packet in the block, N and d are known directly: certain for every packet of the link.

#### Bench result [B1]
Packets (start ms, MHz, carrier ppm, seed low byte): 9.06 / 917.3 / +6.79 / 0xF2; 16.74 / 917.3 / +7.39 / 0xF3;
22.45 / 908.3 / +6.79 / 0xF4. The only consistent solution over all UID5 and d: **d = 2, packets 1 and 3 from the
receiver (telemetry), packet 2 from the handset (control)**. Independent agreement with the contents:
- packet 1 as link statistics: uplink RSSI −66 / −66 dBm, LQ 100 %, true diversity, SNR raw 36 (as RC data it
  would also parse, so the contents alone do not decide);
- packet 2 as link statistics would be RSSI −2 / −120 dBm with SNR −128 (implausible); as RC data:
  1500 / 1500 / 2012 / 1500 µs, disarmed;
- packet 3 DATA chunk `c8 05 09 27 12`: start of a CRSF frame, type 0x09 (barometric altitude), which only the
  aircraft sends (see the CRSF section).
The library's earlier rule (more packets = handset) labelled this capture the wrong way round.

#### Limits
- Needs ≥ 2 link-verified packets with known slot distance and two oscillator groups, or a SYNC packet.
  One oscillator group (only one side heard): the slot rule still separates roles only if d is known (SYNC).
- 2.4 GHz LoRa (CR_LI) payloads are decoded since 2026-12-08 (07 §5): the same link check and slot rule as 900 MHz
  (bench: dual-band 150 Hz 2.4 GHz side, RC data = control, link statistics = telemetry, TLM 1:2). FLRC payloads are
  not decoded here, so no nonce: only oscillator and timing cues there
  (confidence, not certainty).
- Airport (serial) firmware forces 1:2 [E1 l. 1470]; TLM "disarmed" mode stops telemetry when armed [E1].

## Part B — Crossfire, CRSF, ExpressLRS modes, DJI, DroneID / Remote ID

Research 2026-12-08, read only. Covers TBS Crossfire, CRSF, ExpressLRS and DJI OcuSync / DroneID / Remote ID.

**Tags**
- **[code]**: read in source code (file + function / line).
- **[spec]**: a published specification or vendor document.
- **[paper]**: a peer-reviewed paper or a reverse-engineering write-up by its author.
- **[notes]**: found only in our own research notes or bench records.
- **[U]**: unconfirmed or inferred. Arithmetic on cited values is marked "(computed)".

**ExpressLRS sources**
- The local GPL copy is `research/drone_transmitters/src_gpl_reference/elrs/` (prefix `elrs/` below). Read only; no code is copied here.
- Files not held locally were fetched from ExpressLRS `master` on 2026-12-08: StubbornSender, StubbornReceiver, `telemetry_protocol.h`, `crsf_protocol.h`, `CRSFRouter.cpp`, `RXOTAConnector.cpp`, `TXOTAConnector.cpp`, `LR1121.cpp`.

---

### 0. Summary

| Link | Strongest direction cue | Visible without decoding? | Verdict |
|---|---|---|---|
| Crossfire 150 Hz (868/915 normal mode) | Frequency: uplink on channel n (0–49), downlink on n+50 (+13.0 MHz) | yes (grid channel) | **high**: one RE source, consistent with the sniffer code |
| Crossfire 150 Hz | Length 23 B (uplink) vs 13 B (downlink): air time about 2.9 ms vs 2.0 ms (computed) | burst duration, yes | **high** |
| Crossfire RACE / 868 CE / AU / 50 Hz LoRa | Same channel or unknown plan | no | **inference only**: only timing order and oscillator remain |
| ExpressLRS (every PHY) | The aircraft transmits only in the slot where `OtaNonce % TlmDenom == 0`, and the TX is silent in that slot | the periodic gap and the second oscillator, yes; the absolute slot number needs a decoded SYNC | **certain** from code once the slot phase is known; **high** from gap/ppm alone |
| ExpressLRS | Packet type `0b10` SYNC is sent only on the uplink | needs decode (sub-GHz LoRa, LR1121 GFSK) | **certain** for SYNC packets |
| ExpressLRS | Types 0 and 1 share codes between directions (RCDATA = LINKSTATS = 0b00, DATA = 0b01) | – | type alone does **not** give direction |
| ExpressLRS | IQ polarity, sync word, CRC init, modulation | – | **identical** in both directions: no PHY cue |
| CRSF payload | Extended frames carry destination/origin; broadcast frames < 0x28 are sensor telemetry | needs decode + reassembly | **certain** for extended frames; **high** for broadcast types |
| DJI OcuSync | Video downlink is wide OFDM (10/20/40 MHz); RC uplink is narrow 15 kHz OFDM hops (O2 1.08 MHz × 0.52 ms; O4+ 4.39 MHz × 0.8 ms) | yes | **high** (NDSS + our bench measurements; no vendor spec) |
| DJI DroneID / ASTM / FAA Remote ID | Broadcast by the aircraft (it also carries the pilot position) | DroneID burst shape, yes | **certain** for FAA/F3411 (regulation); **high** for DroneID (NDSS) |

---

### 1. TBS Crossfire (closed firmware)

#### 1.1 Primary sources behind 08_crossfire_dsm.md
- **G3 blog [C1]:** g3gg0, "[FPV] Analysis of TBS Crossfire". Dated Aug 28 2021; the page header also shows Dec 1 2025. Re-fetched 2026-12-08.
- **G3 sniffer [C2]:** `g3gg0/ESP32_CRSFSniffer`, MIT licence (file header lines 2–17). `ESP32_CRSFSniffer.ino` was re-downloaded; the `main` and `master` branches are byte-identical.
- **G3 CRC brute-forcer [C3]:** `g3gg0/CRSF_RevEng`, `shell_crcbrute/brute.c`. Not re-fetched; cited as in 08.
- **Hackaday [C4]:** a summary of [C1].
- No other Crossfire air-link reverse engineering was found (search 2026-12-08). Every Crossfire fact below has a single origin, g3gg0.

#### 1.2 Each fact, confirmed or refuted

| # | Claim (08_crossfire_dsm.md) | Status | Evidence |
|---|---|---|---|
| X1 | Direction terms | **Confirmed** | [C1]: "'uplink' – data sent up to the quad by the TX / remote control"; "'downlink' – data received from the quad". |
| X2 | Uplink on channels 0–49, downlink on n+50 | **Confirmed** | [C1]: "the Crossfire protocol uses channels 0-49 for TXing data to the receiver", then "switches frequency exactly 50 channels up and the receiver answers on channels 50-99". Example: "the TX sends its data on channel 0, switches to channel 50 and waits for the RX to acknowledge the data and send telemetry". [C2] `setChan()` line 168–175: `chanAbs = chan + (downlink ? 50 : 0)`. |
| X3 | RACE: uplink and downlink on the same channel, hopping over 0–99 | **Confirmed** | [C1]: "RACE modes however, stay on the same channel for uplink and downlink data"; they "use channels 0-99 for hopping". |
| X4 | Channel grid (868 860.165–885.905 / 915 902.165–927.905 at 260 kHz; 868 CE 863.093–868.581 at 112 kHz; 915 AU 915.165–927.905) | **Confirmed** | [C1] table. Caption: "Frequencies differed between two tested hardware setups by ~15 kHz". |
| X5 | How CE / AU split their 50 channels between directions | **Not published** [U] | [C1] lists only "50" channels for CE and AU, with no up/down split. Our `rc_link/crossfire.py` `grid_channel()` (line 32) therefore returns link "unknown" for 868 CE [code]. AU has no entry there and falls on the 915 grid at n ≥ 50, so it would be labelled "downlink" [U: possible repo issue, see §6]. |
| X6 | 23-byte uplink, 13-byte downlink | **Confirmed** | [C1]: "The payload (23 byte uplink, 13 byte downlink) was of unknown format". [C2] line 175: `currentLength = downlink ? 0x0D : 0x17`. |
| X7 | CRC-16 uplink, CRC-8 downlink | **Confirmed** | [C1]: "the TX used 16 bit CRC in the uplink packets and the RX answered with 8 bit CRC in the downlink packet". CRC8: "poly 0x07, refin=false refout=false xorout=0x00". CRC16: "poly 0x1021, refin=true refout=true xorout=0x0000". |
| X8 | CRC init depends on the hop | **Confirmed** | [C1]: "the init value is unknown and depends on the hop number"; "every of these 300 hops per second (150 up/downlink packets per second) must have its own init value". The init derivation is unsolved: [C2] never checks the CRC ("as we dont check CRC, invalid packets cause trouble", lines 553 and 623). |
| X9 | Bind / firmware update in LoRa, CRC-8 init 0 | **Confirmed** | [C1]: "this happens in LoRa mode and uses the CRC8 with init value of zero". |
| X10 | Timing: 6.666 ms exchange; downlink at most 2.6 ms after the uplink ends | **Confirmed** | [C1]: "having a RX/TX pair every 6.666 ms …"; "The downlink packet is received at latest 2.6 ms after the uplink packet has finished sending". [C2] line 130: `packet_ms = 6666.67 × 1.00101`; line 289: the downlink window opens 2650 µs after the uplink. |
| X11 | 150-hop sequence, probably bind-dependent | **Confirmed** | [C1]: "repeated 150 times and then the whole hopping sequence repeats"; "most likely only valid for my configuration and my bind key". [C2] line 266: `hoppingPos %= 150`. |
| X12 | FSK 85.1 kBd, shift 42.48 kHz | **Confirmed** | [C1]: "FSK mode of the LoRa modem … frequency shift of 42.48 kHz and a bitrate of 85.1 kBaud". |
| X13 | Uplink byte 0: low nibble 3 = normal FSK uplink, 1 = "50 Hz uplink?"; 0x20 = sticks 8–11 | **Confirmed as g3gg0's reading** | [C2] header comment lines 37–47; `parseUplink()` line 578 ff. The 50 Hz meaning carries his own "?" [U]. |
| X14 | Downlink byte 0: type 3 normal, 0x0B telemetry payload, 1 = "50 Hz?"; flag 0x80 = metadata cycle start; a flag for "did not receive uplink for 8 times"; bytes 1–2 cycling metadata (RSSI…) | **Confirmed as g3gg0's reading** | [C2] lines 51–64; `parseDownlink()` line 533 ff.: type 0x0B, length = `(buffer[2] & 0xF0) >> 4`. These meanings are his interpretation [U]. |
| X15 | The 08 note's sniffer labels | **Clarified** | [C2] labels the 23-byte frame "Rx" and the 13-byte frame "Tx". [C1] explains: "Rx means the receiver received this, Tx means the receiver sent this". So "Rx" = uplink and "Tx" = downlink, in the receiver's terms. |
| X16 | Uplink carries tunnelled CRSF (EA = transmitter, EC = receiver seen) | **Partly confirmed** | [C2] lines 455–480 decode CRSF 0x29 / 0x2B frames from the reassembled buffers, with "[dst] EA = Transmitter, EC = Receiver". [C1]: "even the config menu of the RX itself is transferred via slow rate telemetry channels". Downlink sensor frames (GPS 0x02 …) were not shown decoded [U]. |
| X17 | 50 Hz LoRa mode | **Exists; no parameters** | [C1]: "There is a 50 Hz mode and a even slower LoRa modulation mode for really bad reception situations"; "I only analyzed the 150 Hz mode". SF/BW/CR, the channel plan and the direction split are all unknown [U]. |
| X18 | Tracer (2.4 GHz) | **Nothing published about its air link** | The TBS Tracer manual (PDF dated 2022-08-09) [C5] says only "Modulation: TBS custom" and "Constant 250Hz uplink & downlink rate". Forum claims of FLRC are unverified [U]. [C1] only says Tracer and Crossfire "share source base". |
| X19 | Encryption | **Vendor option** | [C5] (Tracer manual; the text says "CROSSFIRE"): "capable of Military-strength encryption of telemetry and PPM data (when enabled, binding will be exclusive to one receiver!)". Whether this encrypts the air payload, and whether a Crossfire unit has it on, is unknown [U]. A decoded payload may therefore be ciphertext. |

#### 1.3 What the observer sees on Crossfire
- **Visible without decoding:**
  - Normal 868/915 mode: channel index < 50 means uplink, ≥ 50 means downlink [C1][C2]. Certainty **high**.
  - Burst duration (computed from X6, X12, assuming a 5-byte preamble + 3-byte sync as in [C2]'s RX config): uplink (5+3+23)×8/85.1k ≈ 2.9 ms; downlink (5+3+13)×8/85.1k ≈ 2.0 ms. Certainty **high**.
  - Order in time: the uplink comes first; the downlink follows within ≤ 2.6 ms, 13.0 MHz higher [C1].
  - Oscillator: the two ends are different radios, so their CFOs differ [U, physics].
- **After demodulation:** the 23/13-byte length is the definitive cue. The CRC cannot verify a packet (per-hop init unknown) but can be solved per slot (see 08 §A4).
- **RACE / CE / AU / 50 Hz:** no channel or length cue is published. Use the order in time and the oscillator (CFO). Verdict: **inference only**.
- **Position data:** none in the uplink. The downlink may carry CRSF GPS (0x02) tunnelled from the FC [U: not shown in [C1]/[C2]; it may be encrypted, X19].

---

### 2. CRSF (the payload of ELRS and Crossfire telemetry)

#### 2.1 Sources
- **[C6]** TBS official spec, `tbs-fpv/tbs-crsf-spec` `crsf.md` (main, fetched 2026-12-08, 1395 lines).
- **[C7]** ExpressLRS `src/include/crsf_protocol.h` (master): type and address enums, structs.
- **[C8]** ExpressLRS `CRSFRouter.cpp`, `RXOTAConnector.cpp`, `TXOTAConnector.cpp`: what is actually routed over the air in each direction.

#### 2.2 Framing
- **Frame layout** [C6] "Frame Construction" (lines 145–180):
  - broadcast frame: `[sync][len][type][payload][crc]`;
  - extended frame: `[sync][len][type][dest][origin][payload][crc]`.
- **Sync byte:** 0xC8, 0x00 or a device address.
- **len** = frame size − 2, valid 2…62; maximum frame size 64 bytes.
- **Endianness:** "Big endian (MSB)".
- **Extended types:** "Frames with type 0x28 and higher (except explicitly mentioned) have extended header" (line 685). "Frames with type lower than 0x27 are broadcast frames" (line 260).
- **CRC:** CRC-8, polynomial 0xD5, covering type … payload [C6] line 190 [spec]; ELRS `CRSFRouter::SetHeaderAndCrc()` [code].

#### 2.3 Addresses
[C6] lines 222–256 [spec]; [C7] `crsf_addr_e` [code]:
- 0x00 broadcast;
- 0xC8 flight controller;
- 0xEA remote control (handset);
- 0xEC R/C receiver / Crossfire Rx;
- 0xEE R/C transmitter module / Crossfire Tx;
- also 0xC0 current sensor, 0xC2 GPS, 0xCE VTX, 0x80 OSD, 0xEF ELRS LUA [C7].

#### 2.4 Direction by frame type

The spec has no direction column. The directions below come from the spec's own wording, or from ELRS routing.

**ELRS over-the-air routing**
- `TXOTAConnector()` registers the devices reachable through the TX's air link as **0xEC and 0xC8**. `RXOTAConnector()` registers **0xEA and 0xEE** [C8] [code].
- `CRSFRouter::deliverMessage()` sends an extended frame only to the connector that knows its destination. Broadcast frames and unknown destinations go to all other connectors [C8] [code].
- So an extended frame on the ELRS uplink has dest ∈ {0xEC, 0xC8} (or 0x00), and on the downlink dest ∈ {0xEA, 0xEE} (or 0x00).
- **dest/origin is the certain direction cue for types ≥ 0x28.**

| Type | Name | Direction | Basis |
|---|---|---|---|
| 0x02 | GPS | aircraft -> ground | Sensor data from the FC. [C6] 0x23 text: "Lets the ground side (handset, ground station, antenna tracker) display distance and direction to home using the 0x02 GPS position" [spec]. |
| 0x03 | GPS time | aircraft -> ground | sensor [U from semantics] |
| 0x06 | GPS extended | aircraft -> ground | sensor [U from semantics] |
| 0x07 | Vario | aircraft -> ground | sensor [U from semantics] |
| 0x08 | Battery | aircraft -> ground | sensor [U from semantics] |
| 0x09 | Baro altitude | aircraft -> ground | sensor [U from semantics] |
| 0x0A | Airspeed | aircraft -> ground | sensor [U from semantics] |
| 0x0C | RPM | aircraft -> ground | [C6]: "from the craft to the transmitter" [spec] |
| 0x0D | Temperature | either | source ids 0xEE = TX device, 0xEC = RX device [C6] line 416 [spec] |
| 0x0E | Cells | aircraft -> ground | [U from semantics] |
| 0x1E | Attitude | aircraft -> ground | [U from semantics] |
| 0x21 | Flight mode | aircraft -> ground | [U from semantics] |
| 0x23 | GPS home | aircraft -> ground | [C6] (quote above) [spec] |
| 0x0B | Heartbeat | either | carries its origin address [C6] |
| 0x14 | Link statistics | built on the ground (TX module -> handset) | "Uplink is the connection from the ground to the UAV" [C6] line 487. In ELRS it is **not sent over the air as CRSF**: the RX sends an OTA LINKSTATS packet (`LinkStatsToOta()`, rx_main), and the TX rebuilds 0x14 (`LinkStatsFromOta()` tx_main line 139; `CRSFRouter::makeLinkStatisticsPacket()`) [code]. |
| 0x1C | Link statistics RX | ground | "the transmitter's (ground side) downlink reception statistics" [C6] [spec] |
| 0x1D | Link statistics TX | – | "the receiver's (air side) uplink reception statistics" [C6] [spec] |
| 0x16 | RC channels packed | handset -> TX module; RX -> FC | Not on air as CRSF in either system: ELRS sends 10-bit OTA RC packets (`OtaPackChannelData`, OTA.cpp) [code]; Crossfire sends 10-bit sticks over the air [C1][C2]. |
| 0x28 | Device ping | host -> device | [C6] line 689 [spec] |
| 0x29 | Device info | device -> host | [C6] [spec] |
| 0x2C | Parameter read | host -> device | [C6] chunk diagram [spec] |
| 0x2B | Parameter entry | device -> host | [C6] chunk diagram [spec] |
| 0x2D | Parameter write | **both** | Host sends; "the destination node **must** answer" with 0x2D (or 0x2B for COMMAND) [C6] [spec]. Use dest/origin. |
| 0x32 | Direct commands | **both** | A command plus a 0x32.0xFF ACK [C6] [spec]. Use dest/origin. |
| 0x7A / 0x7B / 0x7C | MSP request / response / write | request and write -> FC; response <- FC | [C7] comments; "MSP-response must be sent to the origin of the MSP-request … destination and origin … swapped" [C6] line 1288 [spec] |

#### 2.5 BARO_ALTITUDE 0x09: layout and decoding
- **Spec** [C6] lines 320–383 [spec]:
  - `uint16 altitude_packed` + `int8 vertical_speed_packed`: 3 bytes, big-endian.
  - If bit 15 = 0: altitude_dm = packed − 10000 (decimetres, −1000 m offset).
  - If bit 15 = 1: altitude in metres = (packed & 0x7FFF).
  - Vertical speed uses a log scale: Kl = 100, Kr = 0.026, about ±25 m/s.
- **0x2712 = 10002:** MSB 0, so 10002 − 10000 = **+2 dm = +0.2 m** (computed). **Confirmed.**
- **The ELRS struct differs:**
  - [C7] `crsf_sensor_baro_vario_t` = `uint16 altitude` ("decimeters + 10000dm, or … meters if high bit is set, BigEndian") + **`int16 verticalspd` (cm/s, BigEndian)**: 4 bytes [code].
  - Tell the two forms apart by frame length: payload 3 bytes (spec, log-packed vspeed) vs 4 bytes (int16 cm/s).
  - Altitude packing is identical in both.

#### 2.6 GPS 0x02: layout and units
- **Fields** [C6] lines 262–271 [spec]:
  - `int32 latitude` (degree / 10,000,000);
  - `int32 longitude` (degree / 1e7);
  - `uint16 groundspeed` (km/h / 10);
  - `uint16 heading` (degree / 100);
  - `uint16 altitude` (metres + 1000 offset, so raw 1000 = 0 m);
  - `uint8 satellites`.
- **Size:** 15 bytes (computed).
- **Byte order:** big-endian per the spec's frame-wide rule (line 177). [C7] `crsf_sensor_gps_t` has the same fields and units [code].
- **Confirmed:** lat/lon are int32 deg × 1e7, big-endian.
- **0x23 GPS home** uses the same lat/lon/alt encoding [C6] line 679.

---

### 3. ExpressLRS

#### 3.a The telemetry slot rule (exact functions)

**Transmitter (handset module), `elrs/src_src_tx_main.cpp` [code]**
- `TXdoneISR()` (line 843) runs after every uplink packet. Line 855:
  `nextIsTLM = ExpressLRS_currTlmDenom != 1 && ((OtaNonce + 1) % ExpressLRS_currTlmDenom) == 0`.
  - If set, the radio goes to RX (`doRx`, lines 856–885) and `TelemetryRcvPhase = ttrpPreReceiveGap` (lines 889–891).
- `timerCallback()` (line 660) runs every slot:
  - it advances `OtaNonce++` (line 689; not while binding);
  - then, if `TelemetryRcvPhase == ttrpPreReceiveGap`, it sets `ttrpExpectingTelem` and **returns without transmitting** (lines 693–703);
  - otherwise it calls `SendRCdataToRF()` (line 512).
- So the TX is silent exactly in the slot whose (already incremented) nonce satisfies `OtaNonce % TlmDenom == 0`.
- The TX validates the downlink with `ProcessDownlinkPacket()` (line 227) → `OtaValidatePacketCrc()` (line 238), using its current `OtaNonce`. That is the nonce of the silent slot.

**Receiver (aircraft), `elrs/src_src_rx_main.cpp` [code]**
- `HWtimerCallbackTock()` (line 764): `OtaNonce++` (line 792), `HandleFHSS()` (line 375), then `HandleSendDataDl()` (line 795).
- `HandleSendDataDl()` (line 463): `modresult = OtaNonce % ExpressLRS_currTlmDenom`. It returns without sending if disconnected, if `TlmDenom == 1`, if already sent, if `modresult != 0`, or if there is no team-race model match (line 467).
  - Otherwise it builds LINKSTATS or DATA, calls `OtaGeneratePacketCrc()` (lines 533–537) and `Radio.TXnb()` (lines 556–563).
- **CRC nonce:** `GeneratePacketCrcStd/Full()` and `ValidatePacketCrcStd/Full()` (`elrs/src_lib_OTA_OTA.cpp` lines 516–549) all seed with `OtaCrcInitializer ^ OtaNonce`; only SYNC uses 0 in place of the nonce.
  - Both ends hold the same `OtaNonce` in the telemetry slot, so **the RX's telemetry CRC uses that slot's nonce**.
  - Bench (`LIVE_ELRS_DUAL150_915MHz`, CRC seeds 0x27f2 / f3 / f4 at slots n, n+1, n+2): applying this rule gives **RX, TX, RX** with TLM ratio 1:2 (see the ExpressLRS section). The library's earlier labels TX, RX, TX were wrong.
- **Ratios:** `TLMratioEnumToValue()` (`elrs/src_src_common.cpp` lines 257–266) maps TLM_RATIO_NO_TLM → 1 (no telemetry) and the others → 128 … 2, all powers of two. The enum is in `src_include_common.h` lines 26–35.
- **TLM_RATIO_DISARMED:** "TLM_RATIO_STD when disarmed, TLM_RATIO_NO_TLM when armed" (common.h line 35). With this setting an armed craft sends **no telemetry at all**, so no downlink exists [code].
- **Telemetry forced off on the RX:** `HandleSendDataDl()` lines 540–543 send nothing (`config.GetForceTlmOff()`), but the TX still leaves its slot empty [code]. Under EU-CE LBT either side may skip a packet (`LbtChannelIsClear`) [code].
- **The slot is the first one after a hop (computed):**
  - The TX hops when `(OtaNonce+1) % FHSShopInterval == 0` (`TXdoneISR` line 852 / `nonceAdvance` line 651); the RX hops at `OtaNonce % FHSShopInterval == 0` (`HandleFHSS`).
  - So a new channel starts at nonce ≡ 0 (mod hop).
  - Hop interval ∈ {2, 4} (common.cpp rows) and TlmDenom is a power of two. When TlmDenom ≥ hop, the telemetry slot is always the **first slot on a new channel**.
  - Exception: 1:2 telemetry at hop 4 also puts telemetry in slot 3 of the dwell.
  - Telemetry goes out on the same channel as the uplink slots around it.
- **Default ratios** (common.cpp rows):
  - 2.4 GHz LoRa: 500 Hz 1:128, 250 Hz 1:64, 150 Hz 1:32, 50 Hz 1:16;
  - FLRC 1:128;
  - LR1121 GFSK 1:128;
  - dual 150 Hz: 1:32 at hop 4, 6666 µs (lines 80–81).
  - Example: 150 Hz at 1:32 gives one downlink packet every 213 ms (computed).

**What an observer can measure**
- **Without decoding:**
  - One TX slot in every TlmDenom is empty or filled by a second oscillator; the gap pattern repeats with period TlmDenom × interval [code-derived].
  - The telemetry packet has its own CFO and sample-clock offset (bench: the two oscillators differ by 0.6 ppm) [notes].
  - It may have a different power level [U].
- **With decoding:**
  - A SYNC packet gives `nonce`, `newTlmRatio` and UID4/5, so absolute slot numbers follow and `nonce % TlmDenom == 0` marks telemetry exactly [code].
  - Without a SYNC, the link CRC check gives only relative nonces (UID5 ^ nonce in the low byte), so the gap pattern or the oscillator decides.
- **Our current code:** `rc_link/detector.py` lines ~1712–1725 assign direction by oscillator majority ("the one with more packets is the transmitter's") [code]. It does not use the nonce rule.

#### 3.b Other PHYs: 2.4 GHz LoRa, FLRC, LR1121 GFSK, Gemini, dual band
- **The same rule holds on every PHY [code].**
  - The slot logic in `timerCallback` / `TXdoneISR` / `HandleSendDataDl` does not depend on the radio type.
  - The PHY changes only `Radio.Config` arguments in `SetRFLinkRate()` (tx_main line 434, rx_main line 307), and both ends use the same arguments.
- **Gemini, TX side:**
  - TX `SendRCdataToRF()` lines 610–644: with a dual-radio TX, `transmittingRadio = SX12XX_Radio_All` unless the antenna mode is ANT_1, ANT_2 or SWITCH.
  - `Radio.TXnb(&otaPkt, false, &otaPkt, …)` sends the **same packet** on both radios/frequencies.
  - `TXdoneISR` lines 863–876 sets the Gemini frequency (`FHSSgetGeminiFreq()`) on radio 2 [code].
- **Gemini, RX side:**
  - `checkGeminiMode()` (rx_main lines 222–227): with a dual-radio RX, `geminiMode = AntennaMode || FHSSuseDualBand`, so dual band forces Gemini.
  - In Gemini, `GenerateOtaDataDl` (lines 440–461) splits the downlink data into a 2× span buffer. Radio 1 carries the first half and radio 2 the second; both carry the same LINKSTATS fields when present. Each half gets its own CRC (lines 533–537).
  - Both radios transmit (`LbtChannelIsClear(SX12XX_Radio_All)`, lines 546–551).
  - The TX merges the halves only when both packageIndex values match (`ProcessOtaDataDl()`, tx_main lines 186–213) [code].
- **Telemetry in dual-band mode is therefore on both bands** for a dual-radio RX: the 900 MHz and 2.4 GHz packets carry **different** payload halves. The uplink sends **identical** packets on both bands.
  - This is a direction cue, but it needs decoding on both bands; 2.4 GHz LoRa uses CR_LI, measured and decoded since 2026-12-08 (07 §5).
- **Non-Gemini dual-radio RX:** telemetry goes out on one radio only, `Radio.GetStrongestReceivingRadio()` (line 549) [code].
- **Single-radio RX on a dual-band rate:** `geminiMode` stays 0, so telemetry is on radio 1 only. That is the 900 MHz side, consistent with our bench capture [notes]. Whether a single-radio RX really accepts a dual-band rate was not checked [U].
- **Dual-band rows:** RATE_LORA_DUAL_150HZ / 100HZ_8CH (common.cpp lines 80–81, 134–135):
  - radio 1: LoRa BW500 SF6 CR4/8;
  - radio 2: BW800 SF7 CR_LI (4/6 or 4/8);
  - preambles 12/12 and 18/14 [code].

#### 3.c Stubborn sender: how a CRSF frame is split and rejoined
Sources: `stubborn_sender.cpp`, `stubborn_receiver.cpp`, `telemetry_protocol.h` (master) [code].

**Chunk sizes**
- Downlink: OTA4 5 bytes per DATA packet, OTA8 10 bytes (`ELRS4/8_DATA_DL_BYTES_PER_CALL`).
- A LINKSTATS packet carries 4 stats bytes plus the remaining 1 (OTA4) or 6 (OTA8) data bytes (OTA.h `ul_link_stats.payload`).
- Uplink: 5 / 10 bytes.
- In Gemini the chunk is 2 × that, split over the two radios.

**packageIndex field**
- OTA4: 7 bits plus a stubbornAck bit, in byte 1. OTA8: 5 bits in byte 0 bits 3–7, with stubbornAck in bit 2 (OTA.h structs).
- Maximum index: downlink OTA4 127 (`255 >> 1`), OTA8 31 (`255 >> 3`); uplink `ELRS_MSP_MAX_PACKAGES` = 65/5 + 1 = 14 (computed). Set via `setMaxPackageIndex` (tx_main lines 500–501, rx_main lines 361–362).

**Sender semantics (`GetCurrentPayload` / `ConfirmCurrentPayload`)**
- A new frame starts at index **1**. Each acknowledged chunk advances the index (2, 3, …).
- The **last chunk of a multi-chunk frame has index 0** (it may carry data).
- A frame that fits one chunk goes as index 1, then a **blank index-0 packet** (state WAIT_UNTIL_NEXT_CONFIRM) "so the receiver can differentiate a new send from a resend".
- Index = **maxPackageIndex** means RESYNC (no data).
- Index 0 with no data is also sent while idle.
- A chunk is **repeated** until the other side toggles its stubbornAck/confirm bit. A repeated index with identical bytes is a retransmission, not new data.
- **Receiver (`ReceiveData`):** accepts index == expected; accepts 0 as the final chunk only if at least one chunk was received; index 1 mid-frame restarts; index max resyncs.

**What the reassembled buffer holds**
- Whole CRSF frames including the sync byte and CRC: `RXOTAConnector::forwardMessage` queues `CRSF_FRAME_SIZE(len)` = len + 2 bytes [code].
- The CRSF length byte gives the end of the frame.
- Downlink prioritises 0x28–0x2D frames (`isPrioritised`). Broadcast types overwrite an older queued frame of the same type, so the latest GPS replaces the previous one [code].
- **Direction reminder:** DATA is 0b01 in both directions. The reassembled CRSF frame's dest/origin (or a broadcast sensor type) tells the direction (§2.4).

#### 3.d IQ inversion and other PHY parameters per direction
- **IQ: no difference [code].**
  - Both sides compute `invertIQ = InBindingMode || (UID[5] & 0x01)` (tx_main line 439, rx_main line 313) and pass it to `Radio.Config` for both directions.
  - SX127x (900 MHz) never inverts (07 notes; `SX127x.cpp` Config takes the flag but writes no invert register).
  - LR1121: "IQinverted is always STANDARD for 900" (`LR1121.cpp` `Config()` lines 201–206).
- **Same in both directions:**
  - FLRC sync word / CRC seed (`OtaGetUidSeed(), OtaCrcInitializer`);
  - LR1121 GFSK sync word (UID5, UID4) (`SetFSKSyncWord`);
  - SF/BW/CR, preamble and payload length.
- **What does differ:**
  1. The time slot (3.a).
  2. Packet type usage: SYNC only on the uplink. OTA.h lines 19–24 group "Uplink only header types" (RCDATA, SYNC) and "Downlink only header types" (LINKSTATS) [code].
  3. Payload content once decoded: RC 10-bit channels vs LINKSTATS RSSI/LQ/SNR.
  4. The oscillator (CFO / clock) and possibly the output power [U].
  5. Gemini halves vs identical copies (3.b).
- **Position data:** only on the downlink, inside reassembled CRSF frames: GPS 0x02 / GPS home 0x23 (lat/lon int32 deg × 1e7 big-endian, alt m + 1000); baro 0x09. The uplink carries no position (RC channels, MSP/CRSF parameter traffic toward 0xEC/0xC8) [code/spec].

---

### 4. DJI OcuSync / O3 / O4, DroneID and Remote ID

#### 4.1 Uplink waveform differs from the video downlink
- **NDSS 2023 [C9]** (Schiller et al., doi 10.14722/ndss.2023.24217; local text `src_ndss.txt` lines 505–520) [paper]:
  - "The drone transmits a high-bandwidth, live video feed to the RC … The RC controls the drone via C2 signals."
  - "According to the FCC ID database, the devices use 20 MHz wide channels as the downlink (from drone to remote) and Orthogonal Frequency Division Multiplexing (OFDM) signals. The control uplink uses frequency hopping with narrower signals."
  - "According to DJI, both uplink and downlink are AES-256 encrypted."
- **Our measurements [notes/code]:**
  - O2 / Mini 2 SE RC uplink: 15 kHz OFDM, 72 used subcarriers (1.08–1.14 MHz), 7 symbols in a 0.5 ms slot; symbols 0 and 6 are ZC-73 with a link-specific root; hops every 4/6 ms. Source: `python/spectrum_intel/receivers/dji/detector.py` header lines 25–33 and `detect_uplink()` line 1074.
  - Four-unit capture 2026-12-05: uplink 519 µs, 1.14 MHz, starting about 220 µs after its own drone's 0.5 ms slot boundary (memory note `mini2se-4unit-capture-20261205`).
  - O4+ (Mini 5 Pro) RC uplink: 15 kHz CP-OFDM, 4.39 MHz × ~0.80 ms hops, 3.03–3.06 ms into each 5 ms video frame; the video downlink is about 20 MHz (memory `dji-o4plus-fingerprint`; `20_non_dji_links.md` line 189).
  - O3 uplink: 3.5–4.8 MHz (20_non_dji_links.md line 189) [notes].
  - DJI FPV O1: uplink 5 MHz hops, 0.64 ms / 4 ms (02_digital_video.md line 25) [notes, third party].
- **Visible without decoding:** bandwidth (≈1–5 MHz hops vs 10–40 MHz video), burst length (0.5–0.8 ms vs multi-ms video bursts) and frequency hopping.
- **Verdict:** **high**. One peer-reviewed statement plus repeated bench measurements; no DJI specification exists.
- **Not found:** an independent public paper on O3/O4 uplink numerology [U].
- **Position data:** none decodable (encrypted per [C9]).

#### 4.2 DroneID: broadcast by the aircraft
- **[C9]** lines 545–575 [paper]:
  - DroneID "is broadcast by all DJI drones".
  - "we identified radio broadcasts that were detached from the high-bandwidth video feeds and the uplink control channel, with very small packet sizes and periodic occurrence".
  - Lines 745–750: decoded packets include the drone position and a spoofed "operator location (app_lat, app_lon)"; "Only a single DroneID packet is required to locate both the drone and the pilot". Interval 640 ms.
- **Bender [C10]** (local `src_bender.txt` lines 205–213) [paper]: "even if a user forces the DJI OcuSync communications downlink to be 2.4 GHz or 5 GHz … DJI drone ID signals … continue to broadcast out-of-band from the communications link."
- **Important:** a packet sent by the aircraft carries **pilot (RC/app) and home positions** (91-byte record: `rc_latitude/longitude`, `home_*`; 13_model_gaps_droneid.md lines 246–252) [notes from RUB code].
  - So "contains the operator position" does **not** mean "sent from the ground".
- **O4 / newer:** CRC-24 passes but the payload is opaque (04 notes) [notes].
- **Verdict:** emitted by the aircraft, **high**. No published evidence that an RC emits DroneID [U, absence of evidence].

#### 4.3 ASTM F3411 / FAA Remote ID: broadcast by the aircraft
- **14 CFR § 89.305 [C11]** [spec, regulation]: "A standard remote identification unmanned aircraft must be capable of broadcasting the following remote identification message elements".
  - (a) UA serial number or session ID;
  - (b) control station latitude/longitude;
  - (c) control station geometric altitude;
  - (d) UA latitude/longitude;
  - (e) UA geometric altitude;
  - (f) velocity;
  - (g) UTC time mark;
  - (h) emergency status.
- **Transports** [C12] [code project docs]:
  - BT4 legacy advertising, BT5 long range, Wi-Fi Beacon and Wi-Fi NAN.
  - Under the FAA MoC, "Only Bluetooth (BT4 + BT5 simultaneously) or Wi-Fi Beacon"; "Location is always with 1 second intervals".
  - Operator position is mandatory for FAA / EU / ASD-STAN and optional under ASTM v1.1 and in Japan.
- **ASTM F3411-22a itself:** paywalled (astm.org returned 403). The F3411 broadcast statement is supported here only through the FAA rule and opendroneid [U for the exact ASTM wording].
- **Verdict:** **certain** that the broadcast comes from the aircraft (or a broadcast module on it) under FAA Part 89. Like DroneID, it **carries the ground-station position**.

---

### 5. Position data by link

| Link | Uplink (handset -> aircraft) | Downlink (aircraft -> handset) |
|---|---|---|
| Crossfire | none (sticks, CRSF config frames) | possibly CRSF GPS; not shown in RE; may be encrypted [U] |
| ExpressLRS | none | CRSF 0x02 GPS / 0x23 home / 0x09 baro, if the FC sends them and TLM ≠ off |
| DJI OcuSync | encrypted | encrypted |
| DJI DroneID | – | drone + pilot + home positions (OcuSync 2; O4 opaque) |
| Remote ID (F3411 / Part 89) | – | UA + control-station positions |

### 6. Not confirmed / gaps
1. **Crossfire beyond 150 Hz normal mode:**
   - 50 Hz LoRa parameters;
   - the CE/AU channel split by direction;
   - the RACE direction cue;
   - Tracer's air link (only "TBS custom", 250 Hz);
   - the CRC-init derivation;
   - whether air payloads are encrypted when the vendor option is on.
2. **Crossfire downlink GPS:** never shown decoded by any public source.
3. **CRSF directions:** sensor broadcast types (0x03, 0x06–0x0A, 0x0E, 0x1E, 0x21) are inferred aircraft -> ground from their meaning and ELRS routing. The spec states a direction only for 0x0C, 0x23, 0x14/0x1C/0x1D and the host/device exchanges.
4. **Baro 0x09 vertical-speed field:** the spec has 3 bytes (int8 log); ELRS's struct has 4 bytes (int16 cm/s). Which form a given FC (Betaflight / iNav / ArduPilot) sends was not checked; decode by payload length.
5. **ELRS single-radio RX on a dual-band rate:** behaviour not verified in code (only consistent with one bench capture). The LR2021 driver was not read.
6. **Output power difference between directions:** not established; RSSI-based direction is inference only.
7. **DJI:** no public O3/O4 uplink specification; the RC-never-emits-DroneID claim rests on the absence of evidence.
8. **ASTM F3411 text** not read (paywalled).
9. **Repo observations (not changed here):**
   - `rc_link/crossfire.py` `GRIDS` has no AU entry. AU mode (915.165–927.905 MHz) falls on the 915 grid at n = 50…99 (computed: (915.165 − 902.165)/0.26 = 50), so every AU packet would be labelled "downlink" [U, needs a check].
   - `rc_link/detector.py` decides ELRS direction by oscillator majority only. The nonce rule (3.a) plus a decoded SYNC would make it exact, and the TX gap pattern would back it up without a SYNC.

### Sources
- [C1] g3gg0, "[FPV] Analysis of TBS Crossfire", https://www.g3gg0.de/default/fpv-analysis-of-tbs-crossfire/ (quoted sections: channel plan table, "uplink/downlink" definitions, CRC, timing, 50 Hz mode).
- [C2] g3gg0, ESP32_CRSFSniffer (MIT), https://github.com/g3gg0/ESP32_CRSFSniffer/blob/master/ESP32_CRSFSniffer.ino: header comment lines 37–64, `setChan()` 168–175, scheduler 255–300, `parseDownlink()` 533, `parseUplink()` 578.
- [C3] g3gg0, CRSF_RevEng `shell_crcbrute/brute.c`, https://github.com/g3gg0/CRSF_RevEng (via 08 notes; not re-read).
- [C4] Hackaday, 2022-02-20, https://hackaday.com/2022/02/20/reverse-engineering-a-900-mhz-rc-transmitter-and-receiver/
- [C5] TBS Tracer manual (PDF, 2022-08-09), https://www.team-blacksheep.com/media/files/tbs-tracer-manual.pdf: "Modulation: TBS custom", "Constant 250Hz uplink & downlink rate", the encryption paragraph.
- [C6] TBS CRSF spec, https://github.com/tbs-fpv/tbs-crsf-spec/blob/main/crsf.md: Frame Construction (lines 145–180), Device Addresses (222–256), 0x02 (262), 0x09 (320–383), 0x0C, 0x14 (485), 0x1C/0x1D (583–625), 0x23 (669), 0x28–0x2D (683–960), 0x32, MSP (1288).
- [C7] ExpressLRS `src/include/crsf_protocol.h` (master), https://github.com/ExpressLRS/ExpressLRS/blob/master/src/include/crsf_protocol.h: enums `crsf_frame_type_e` / `crsf_addr_e`, structs `crsf_sensor_gps_t`, `crsf_sensor_baro_vario_t`.
- [C8] ExpressLRS `src/lib/CrsfProtocol/CRSFRouter.cpp` (`processMessage`, `deliverMessage`), `src/lib/rx-crsf/RXOTAConnector.cpp` (constructor, `GetNextPayload`, `forwardMessage`), `src/lib/tx-crsf/TXOTAConnector.cpp` (constructor, `forwardMessage`), master.
- [C9] Schiller et al., "Drone Security and the Mysterious Case of DJI's DroneID", NDSS 2023, https://dx.doi.org/10.14722/ndss.2023.24217 (local `research/drone_transmitters/src_ndss.txt` lines 505–520, 545–575, 745–750).
- [C10] C. Bender, "DJI drone IDs are not encrypted" (pre-print), local `research/drone_transmitters/src_bender.txt` lines 200–213.
- [C11] 14 CFR § 89.305, https://www.law.cornell.edu/cfr/text/14/89.305
- [C12] opendroneid-core-c README, https://github.com/opendroneid/opendroneid-core-c
- [C13] ExpressLRS local GPL copy `research/drone_transmitters/src_gpl_reference/elrs/`:
  - `src_src_tx_main.cpp`: `LinkStatsFromOta` 139, `ProcessOtaDataDl` 171–216, `ProcessDownlinkPacket` 227, `SetRFLinkRate` 434–497, `SendRCdataToRF` 512–645, `nonceAdvance` 647, `timerCallback` 660–713, `TXdoneISR` 843–898.
  - `src_src_rx_main.cpp`: `checkGeminiMode` 222, `SetRFLinkRate` 307, `HandleFHSS` 375, `GenerateOtaDataDl` 440, `HandleSendDataDl` 463–570, `HWtimerCallbackTick` 659, `HWtimerCallbackTock` 764.
  - `src_lib_OTA_OTA.h`: packet types 19–24, structs 29–160.
  - `src_lib_OTA_OTA.cpp`: CRC 516–549.
  - `src_src_common.cpp`: rate rows 10–81, `TLMratioEnumToValue` 257.
  - `src_include_common.h`: 26–35.
- [C14] ExpressLRS master: `src/lib/StubbornSender/stubborn_sender.cpp`, `src/lib/StubbornReceiver/stubborn_receiver.cpp`, `src/include/telemetry_protocol.h`, `src/lib/LR1121Driver/LR1121.cpp` (`Config` 185–250, `SetFSKSyncWord` 292).
- [C15] Our notes and code:
  - `research/drone_transmitters/08_crossfire_dsm.md`, `07_elrs_details.md`, `03_rc_links.md`, `04_telemetry_remoteid.md`, `13_model_gaps_droneid.md`, `20_non_dji_links.md`, `02_digital_video.md`;
  - `testdata/README.md` row `LIVE_ELRS_DUAL150_915MHz`;
  - `python/spectrum_intel/receivers/rc_link/{elrs.py,crossfire.py,detector.py}`, `python/spectrum_intel/receivers/dji/detector.py`.

## Part C — SiK, MAVLink, mLRS, OpenLRSng

Research only (reading source and specifications). Written 2026-12-08.

Tags:
- **[code]**: read in source code (file and line or function given).
- **[spec]**: read in a published specification or protocol document.
- **[notes]**: found only in our existing notes.
- **[U]**: unconfirmed or inferred. Inference is never stated as fact.

Line numbers for GitHub files are from the copies fetched on 2026-12-08 (branch heads `main` / `master`). They may move
in later commits. The function names are the stable reference.

### Sources

| Key | Source |
|---|---|
| K1 | SiK `tdm.c` (BSD-2), local copy `research/drone_transmitters/src_sik/tdm.c` (upstream https://github.com/ArduPilot/SiK `Firmware/radio/tdm.c`) |
| K2 | SiK `freq_hopping.c`, local `src_sik/freq_hopping.c` |
| K3 | SiK `packet.c`, local `src_sik/packet.c` |
| K4 | SiK `radio_443x.c`, local `src_sik/radio_443x.c` |
| K5 | SiK `radio_446x.c`, local `src_sik/radio_446x.c` |
| K6 | Our notes `research/drone_transmitters/05_sik_mavlink_details.md` |
| K7 | MAVLink `minimal.xml`: https://github.com/mavlink/mavlink/blob/master/message_definitions/v1.0/minimal.xml |
| K8 | MAVLink `common.xml`: https://github.com/mavlink/mavlink/blob/master/message_definitions/v1.0/common.xml |
| K9 | MAVLink `standard.xml`: https://github.com/mavlink/mavlink/blob/master/message_definitions/v1.0/standard.xml |
| K10 | mavlink.io Heartbeat/Connection protocol: https://mavlink.io/en/services/heartbeat.html (source `mavlink-devguide/en/services/heartbeat.md`) |
| K11 | mavlink.io Routing, "ID allocation": https://mavlink.io/en/guide/routing.html (`en/guide/routing.md`) |
| K12 | mavlink.io Command protocol: https://mavlink.io/en/services/command.html |
| K13 | mavlink.io Parameter protocol: https://mavlink.io/en/services/parameter.html |
| K14 | mavlink.io Mission protocol: https://mavlink.io/en/services/mission.html |
| K15 | mavlink.io Message signing: https://mavlink.io/en/guide/message_signing.html |
| K16 | mavlink.io Manual control protocol: https://mavlink.io/en/services/manual_control.html |
| K17 | mLRS `Common/frame_types.h` (GPL-3): https://github.com/olliw42/mLRS/blob/main/mLRS/Common/frame_types.h |
| K18 | mLRS `Common/frames.h`: https://github.com/olliw42/mLRS/blob/main/mLRS/Common/frames.h |
| K19 | mLRS `Common/crypto.h`, `Common/crypto.cpp`: https://github.com/olliw42/mLRS/blob/main/mLRS/Common/crypto.cpp |
| K20 | mLRS `Common/bind.h`: https://github.com/olliw42/mLRS/blob/main/mLRS/Common/bind.h |
| K21 | mLRS `CommonTx/mlrs-tx.cpp`: https://github.com/olliw42/mLRS/blob/main/mLRS/CommonTx/mlrs-tx.cpp |
| K22 | mLRS `CommonRx/mlrs-rx.cpp`: https://github.com/olliw42/mLRS/blob/main/mLRS/CommonRx/mlrs-rx.cpp |
| K23 | mLRS `Common/common_conf.h`: https://github.com/olliw42/mLRS/blob/main/mLRS/Common/common_conf.h |
| K24 | mLRS `Common/theory_of_operation.h`: https://github.com/olliw42/mLRS/blob/main/mLRS/Common/theory_of_operation.h |
| K25 | Our notes `research/drone_transmitters/12_rc_links_more.md` §1 (mLRS) and §4 (OpenLRSng) |
| K26 | OpenLRSng `TX.h` (GPL-3): https://github.com/openLRSng/openLRSng/blob/master/openLRSng/TX.h |
| K27 | OpenLRSng `RX.h`: https://github.com/openLRSng/openLRSng/blob/master/openLRSng/RX.h |
| K28 | OpenLRSng `common.h`, local `src_gpl_reference/olrs/common.h` (identical to upstream) |
| K29 | OpenLRSng `binding.h`, local `src_gpl_reference/olrs/binding.h` |

The GitHub files (K7–K24, K26, K27) were downloaded to the scratchpad only, never into the repo. The GPL sources were
used for reading only.

---

### Summary table

| Link | Aircraft transmits? | Best direction cue | Needs decoding? | Certainty |
|---|---|---|---|---|
| SiK + MAVLink (no AES) | yes (telemetry) | the MAVLink content: source sysid/compid, HEARTBEAT `type`/`autopilot`, message IDs | yes (dewhiten, then parse MAVLink) | **high**. SiK has no direction field; MAVLink HEARTBEAT `autopilot = 8 (INVALID)` + `type = 6 (GCS)` is spec-defined for the GCS |
| SiK with AES | yes | none in the clear; traffic volume per radio only | — | **inference only** |
| MAVLink (any bearer) | yes | HEARTBEAT `type`/`autopilot`; message semantics; `target_system` | yes | spec-defined for HEARTBEAT and for the messages whose description names a direction; otherwise high (semantic) |
| mLRS | yes (Rx → Tx frame each period) | status `frame_type` = 0 (TX, ground) / 1 (RX, aircraft); 3 = CMD_ENCRYPTED only from the ground | yes (LoRa/FSK/FLRC demod + CRC) | **certain** (protocol field, checked by the receiver). Timing (first frame of each period = ground) is high without decoding |
| OpenLRSng | only if telemetry is enabled | packet length: downlink always 9 B; uplink is one of {7, 11, 12, 16, 17, 21} B | no (length byte is unwhitened; burst duration also differs) | **certain** for the stock firmware |

---

### 1. SiK telemetry radio (3DR / RFD-class, Si1000 / Si443x / Si446x)

#### 1.1 Does the aircraft transmit?
Yes. SiK is a symmetric, transparent serial bridge. Both radios run the same `tdm_serial_loop()` and send their serial
input in their own transmit window [code K1 `tdm_serial_loop`, l.624 ff.]. On a drone the aircraft-side radio carries
the autopilot's telemetry stream.

#### 1.2 Is there any on-air field that tells the two radios apart?
**No direction or role field exists in the standard SiK firmware.** Field by field:

| Item | Ground radio | Air radio | Source |
|---|---|---|---|
| Sync word, preamble | same (Si443x reset sync 0x2D 0xD4; Si446x `GROUP_SYNC 0xB4 0x2B` as written) | same | [code K4 `radio_configure` l.832–860; K5 l.731]; [notes K6 §1] |
| Header / network ID | same `netid[0..1]` = NETID (Si443x TX header 3/2; Golay header `{netid0, netid1, len}`) | same | [code K4 `radio_set_network_id` l.986–996, `radio_transmit_golay` l.455–491; K5 `radio_set_network_id` l.881] |
| Hop sequence | `channel_map` shuffled with seed NETID (or crc16 of the AES key) | same | [code K2 `shuffleRand` l.96, `fhop_init` l.108] |
| TDM trailer `window:13, command:1, bonus:1, resend:1` (+ `crc` u16 with AES) | same semantics | same semantics | [code K1 `struct tdm_trailer` l.142–151] |
| Window width, silence period | computed from shared air rate / ECC / MAX_WINDOW | same | [code K1 `tdm_init` l.1167–1240] |
| "nodeId" | **absent**. No node ID exists in this source tree. (The RFDesign "multipoint" SiK fork has node IDs; not checked here [U].) | — | [code: no match for `nodeId`/`node_id` in K1–K5] |

**Trailer bits are per packet, not per side:**
- `bonus` = 1 when the packet is sent inside the *other* radio's window (yielded ticks): `trailer.bonus = (tdm_state == TDM_RECEIVE)`
  [code K1 l.937].
- `window` = 16 µs ticks left in the sender's current window after this packet [code K1 l.952–966]. `window = 0`
  marks a statistics/control packet; both radios send one each 0.5 s link update (`send_statistics = 1` in `link_update`)
  [code K1 l.940–951, `link_update`].
- A zero-length packet (trailer only) with `window != 0` yields the rest of the window to the other radio
  [code K1 l.988–998, `sync_tx_windows` l.357–358].
- `command` = 1 marks a remote AT command (`RT…`) or its injected reply [code K1 l.913–926]. Remote AT commands are
  typed by a user on one radio's serial port. Convention suggests the ground side (Mission Planner's SiK setup screen),
  but nothing in the protocol enforces this [U].
- `resend` marks a retransmission [code K1 l.938; K3 `packet_is_duplicate`].

**Timing / windows:** both radios cycle TRANSMIT → SILENCE1 → RECEIVE → SILENCE2 [code K1 `enum tdm_state` l.53,
`tdm_state_update` l.383–457]. Each radio advances its hop index at the start of its own TRANSMIT and at the start of its SILENCE1
(`fhop_window_change`) [code K1 l.423–432; K2 `fhop_window_change` l.136]. With lock, the receive channel follows the
transmit channel [code K2 l.140–143, `fhop_set_locked` l.153].
- **Inference [U]:** the two radios therefore transmit on alternate hop indices (one on the even entries of
  `channel_map`, the other on the odd). Which radio gets which parity depends on who locked first. It is not tied to
  the ground or air role, because the code has no role.
- The window owner is decided dynamically by `sync_tx_windows()` from the received `trailer.window` [code K1 l.317–372].
  Neither side is "master". Neither side is a fixed sync source.

**Physical-layer separation (no direction label):** the two radios can be *separated* passively by carrier offset
(each radio has its own crystal) and by the alternating-window parity. This is the usual property of two independent
oscillators. It is not a SiK field, so it is [U] until measured on a capture. It tells "radio A" from "radio B", not
which one is on the ground.

**ECC (Golay):** the same encoding is used in both directions (`radio_transmit_golay`) [code K4 l.455; K5 l.430]. No
direction information.

#### 1.3 AES
- With AES, the serial payload is encrypted by `encryptReturn()` [code K3 l.173–188]. The TDM trailer is appended *after*
  the payload and is not encrypted: `memcpy(&pbuf[len], &trailer, …)` comes after `packet_get_next` [code K1 l.986]. With
  AES the trailer also carries the crc16 of the transmitted (encrypted) bytes [code K1 l.927–930, l.764–769].
- What stays visible with AES: the preamble, sync, NETID header, length and trailer (window, bonus, resend, command).
  With Si443x/446x whitening, these are visible after dewhitening.
- Remote AT commands are copied into `pbuf` without `encryptReturn` [code K1 l.913–918], so `RT…` strings stay in the
  clear. Their injected replies go through `packet_get_next` → `encryptReturn` and are encrypted [code K3 l.207–229].
- The hop sequence seed becomes `crc16(32, key)` instead of NETID [code K2 `shuffleRand` l.96–104].
- **Verdict:** AES hides all MAVLink content, so the content-based cues in §2 are lost. Only traffic analysis remains,
  for example which radio fills its windows (high-rate telemetry) and which mostly sends 1 Hz heartbeats and yields. That is
  **inference only** [U].

#### 1.4 What SiK itself injects
- SiK builds RADIO_STATUS (109) with sysid `'3'` (0x33 = 51) and compid `'D'` (0x44 = 68). It writes it to the *local
  serial port*, not to the air [notes K6 §5, "SiK-generated MAVLink"; code K1 l.664–666 `MAVLink_report()` in the
  serial loop].
- The trigger is a HEARTBEAT, or a PROTOCOL_VERSION request, seen in the serial input [code K3 `check_response`
  l.80–102].
- So 51/68 RADIO_STATUS frames are not expected on air [U: we have not checked whether an autopilot re-forwards them].

#### 1.5 SiK verdict
- **No on-air SiK field distinguishes ground from air.** Direction comes only from the MAVLink content inside (§2).
- **Certainty: high** when MAVLink is in the clear. A HEARTBEAT is the cue: `autopilot = MAV_AUTOPILOT_INVALID (8)` and
  `type = MAV_TYPE_GCS (6)` mean the GCS; a valid autopilot and a vehicle MAV_TYPE mean the aircraft.
- Once one MAVLink frame is attributed, every packet from the same radio can be tied to it by carrier offset or slot
  parity [U, needs a capture].
- With AES: **inference only**.

#### 1.6 Position data
- SiK carries none itself. Position is only in MAVLink frames (§2.5), when AES is off.
- With `MAVLINK=1` framing (the default), whole MAVLink frames are packed per radio packet, so the data field usually
  begins with 0xFE/0xFD [code K3 `mavlink_frame` l.116–160; notes K6 §5].
- The defaults (MAVLINK=1, ECC=0, AES off) come from our notes and are not checked against `parameters.c` here [notes K6; U].

---

### 2. MAVLink: direction from content

#### 2.1 Frame-level cues (both MAVLink 1 and 2)
- **Source address in every frame:** `sysid`, `compid` in the header [notes K6 §5 frame layout].
  - Convention: "Autopilots … sequentially increasing system IDs from `1`"; "GCS and MAVLink developer APIs are
    allocated sequentially decreasing system IDs, starting from `255`. Note that GCS will usually, but not always, have
    an ID in the upper range" [spec K11, "ID allocation"].
  - mLRS also assumes the GCS is sysid 255: `RX_GCS_SYSTEM_ID 255 // default of MissionPlanner, QGC` [code K23 l.113].
  - **This is a convention, not a rule.** K11 also warns: "Code must not assume from the component ID that it knows the
    type of the component" [spec K11].
- **HEARTBEAT (id 0):** `type` (MAV_TYPE) and `autopilot` (MAV_AUTOPILOT) [spec K7 message 0]:
  - `MAV_TYPE_GCS = 6`, "Operator control unit / ground control station" [spec K7 enum MAV_TYPE, l.97].
  - `MAV_AUTOPILOT_INVALID = 8`, "No valid autopilot, e.g. a GCS or other MAVLink component" [spec K7 l.31].
  - "A flight controller component must use a MAV_TYPE corresponding to a particular vehicle … and set
    HEARTBEAT.autopilot to a valid flight stack. All other components … should set HEARTBEAT.autopilot to
    MAV_AUTOPILOT_INVALID". "The recommended way to recognise an autopilot component is to check that
    HEARTBEAT.autopilot is not MAV_AUTOPILOT_INVALID" [spec K10, "Component Identity"].
  - Heartbeats are typically sent at 1 Hz on RF links, and by both sides ("Components must regularly broadcast their
    HEARTBEAT") [spec K10]. So both directions normally carry a heartbeat within about 1 s.
- **`target_system` / `target_component` fields** name the destination [spec K11 routing rules]. A frame with
  `sysid = S` and `target_system = T` gives both ends of that hop.

#### 2.2 Messages the spec describes as going to the vehicle (ground → aircraft)
[spec K8/K9 message `<description>`, quoted]:

| ID | Message | Spec wording that gives the direction |
|---|---|---|
| 70 | RC_CHANNELS_OVERRIDE | "The RAW values of the RC channels sent to the MAV to override info received from the RC radio." |
| 76 | COMMAND_LONG | "Send a command with up to seven parameters to the MAV." K12 sequence: `GCS->>Drone: COMMAND_LONG` |
| 75 | COMMAND_INT | "Send a command … to the MAV" (K12: "The request is sent by the ground station encoded within a COMMAND_INT") |
| 80 | COMMAND_CANCEL | "Cancel a long running command. The target system should respond with a COMMAND_ACK" |
| 69 | MANUAL_CONTROL | "Manual (joystick) control message". K16: "allows GCS software to provide a simple level of control" |
| 21 | PARAM_REQUEST_LIST | "Request all parameters of this component." K13: "GCS (client) sends PARAM_REQUEST_LIST" |
| 20 | PARAM_REQUEST_READ | K13: "GCS (client) sends PARAM_REQUEST_READ" |
| 23 | PARAM_SET | "If the sending GCS did not receive a PARAM_VALUE within its timeout time, it should re-send the PARAM_SET message." |
| 43 | MISSION_REQUEST_LIST | K14 download: `GCS->>Drone: MISSION_REQUEST_LIST` |
| 45 | MISSION_CLEAR_ALL | K14: `GCS->>Drone: MISSION_CLEAR_ALL` |
| 41 | MISSION_SET_CURRENT | "Set the mission item with sequence number seq as the current item and emit MISSION_CURRENT" |
| 11 | SET_MODE | "Set the system mode … for the overall aircraft" |
| 82 / 84 / 86 | SET_ATTITUDE_TARGET / SET_POSITION_TARGET_LOCAL_NED / SET_POSITION_TARGET_GLOBAL_INT | "Used by an external controller to command the vehicle (manual controller or other system)". The sender may be an onboard companion computer, so these do not always come over the RF link [U] |
| 66 | REQUEST_DATA_STREAM | "Request a data stream" (the GCS requests the vehicle streams) [direction U: the description does not name the sender] |
| 233 | GPS_RTCM_DATA | "RTCM message for injecting into the onboard GPS (used for DGPS)" |
| 134 | TERRAIN_DATA | "Terrain data sent from GCS." |
| 48 / 243 | SET_GPS_GLOBAL_ORIGIN / SET_HOME_POSITION | "Sets …" (a request to the vehicle) [direction from the name and description; the sender is not named, U] |

#### 2.3 Messages that report vehicle state (aircraft → ground)
These describe the sender's own state. The spec rarely says "sent by the vehicle" in so many words, so the classification
is **semantic: high, not protocol-enforced** [U as to wording]. Exceptions where the description names the direction are
marked.

| ID | Message | Basis |
|---|---|---|
| 0 | HEARTBEAT with `autopilot != 8` and a vehicle MAV_TYPE | **spec** (K10 Component Identity) |
| 1 | SYS_STATUS | "Sensor and subsystem status information" [spec K8] (semantic) |
| 24 | GPS_RAW_INT | "The global position, as returned by the Global Positioning System (GPS)… RAW sensor value" [spec K8] (semantic) |
| 30 | ATTITUDE | semantic [spec K8] |
| 33 | GLOBAL_POSITION_INT | "The filtered global position (e.g. fused GPS and accelerometers)" [spec K9] (semantic) |
| 74 | VFR_HUD | semantic [spec K8] |
| 147 | BATTERY_STATUS | **"Updates GCS with flight controller battery status."** [spec K8] |
| 22 | PARAM_VALUE | "Emit the value of a onboard parameter"; K13: `Drone->>GCS: … PARAM_VALUE` |
| 77 | COMMAND_ACK | K12: `Drone->>GCS: COMMAND_ACK` (see §2.4: also GCS → vehicle in rare cases) |
| 42 | MISSION_CURRENT | "should be streamed all the time (nominally at 1Hz)" [spec K8] |
| 46 | MISSION_ITEM_REACHED | semantic |
| 62 | NAV_CONTROLLER_OUTPUT, 65 RC_CHANNELS, 35 RC_CHANNELS_RAW ("values of the RC channels received"), 36 SERVO_OUTPUT_RAW, 27 RAW_IMU, 29 SCALED_PRESSURE, 245 EXTENDED_SYS_STATE, 87 POSITION_TARGET_GLOBAL_INT ("as specified by the autopilot"), 49 GPS_GLOBAL_ORIGIN ("Publishes…"), 242 HOME_POSITION ("set automatically by the system during the takeoff"), 148 AUTOPILOT_VERSION, 162 FENCE_STATUS, 178 AHRS2 (ardupilotmega), 133 TERRAIN_REQUEST (the vehicle asks the GCS for terrain, the complement of TERRAIN_DATA "sent from GCS") | semantic [spec K8/K9]. TERRAIN_REQUEST direction is inferred from TERRAIN_DATA [U] |

#### 2.4 Messages used in both directions
| Message | Why both | Source |
|---|---|---|
| HEARTBEAT (0) | every component sends one; tell them apart by `type` / `autopilot` | [spec K10] |
| MISSION_COUNT (44), MISSION_ITEM_INT (73), MISSION_REQUEST_INT (51), MISSION_ACK (47) | Upload: GCS sends COUNT and ITEM_INT; the drone sends REQUEST_INT and ACK. Download: the reverse. MISSION_COUNT: "emitted as response to MISSION_REQUEST_LIST by the MAV and to initiate a write transaction" | [spec K14 "Upload a Plan" / "Download a Plan"; K8 id 44] |
| COMMAND_LONG / COMMAND_ACK | the spec frames commands as "to the MAV", but any component may command another. The vehicle sending commands to the GCS is uncommon [U] | [spec K12] |
| TIMESYNC (111) | "used for both timesync requests and responses" | [spec K8] |
| PING (4) | "either requesting or responding to a ping" | [spec K8] |
| SYSTEM_TIME (2) | "can be emitted by flight controllers, onboard computers, or other components" | [spec K8] |
| FILE_TRANSFER_PROTOCOL (110), PARAM_EXT_* | request/response pairs | [spec K8] |
| STATUSTEXT (253) | mostly the vehicle; any component may send it [U] | [spec K8] |
| ADSB_VEHICLE (246), FOLLOW_TARGET (144) | the sender depends on the setup (ground ADS-B in vs onboard receiver; follow-me target from the GCS). Not stated in the spec [U] | [spec K8 descriptions name no sender] |
| RADIO_STATUS (109) | "Status generated by radio and injected into MAVLink stream". Either radio, written to its local port (SiK, §1.4) | [spec K8; code K1] |

#### 2.5 Position fields (units from the XML `units=` attribute)
Common position messages [spec K8/K9 field definitions]:
- `lat`/`lon` are **int32 degE7** in:
  - GLOBAL_POSITION_INT (33);
  - GPS_RAW_INT (24);
  - GPS2_RAW (124);
  - GLOBAL_POSITION_INT_COV (63);
  - HOME_POSITION (242, `latitude`/`longitude`);
  - GPS_GLOBAL_ORIGIN (49);
  - HIGH_LATENCY2 (235);
  - POSITION_TARGET_GLOBAL_INT (87, `lat_int`/`lon_int`);
  - ADSB_VEHICLE (246);
  - FOLLOW_TARGET (144);
  - OPEN_DRONE_ID_LOCATION (12901).
- **Operator position:** OPEN_DRONE_ID_SYSTEM (12904) `operator_latitude`/`operator_longitude` in degE7.
- **Ground → air carrying positions:**
  - SET_POSITION_TARGET_GLOBAL_INT (86): `lat_int`/`lon_int` in degE7;
  - COMMAND_INT (75) and MISSION_ITEM_INT (73): `x`/`y` = "global: latitude in degrees * 10^7";
  - TERRAIN_DATA (134): degE7 (grid corner);
  - SET_HOME_POSITION (243), SET_GPS_GLOBAL_ORIGIN (48): degE7.
- **Float degrees:** FENCE_POINT (160, ardupilotmega) uses `float deg`.
- Altitude and velocity units are in our notes: alt in mm, relative_alt in mm, vx/vy/vz in cm/s, hdg in cdeg [notes K6 §5].

So a position in a ground → air frame is usually a *target* (waypoint or setpoint), not the GCS location. The exceptions
are FOLLOW_TARGET and OPEN_DRONE_ID_SYSTEM, which may carry the operator / GCS location [U, depends on the GCS].

#### 2.6 Signing
- MAVLink 2 signing appends 13 bytes: link ID (8 bits), timestamp (48 bits) and signature (48 bits). It sets
  `incompat_flags & 0x01` [spec K15 "Frame Format"].
- The signature is the "first 48 bits of a SHA-256 hash of the complete packet … appended to the secret key" [spec K15
  "Signature"].
- The document describes authentication only ("verify that messages originate from a trusted source"). It defines no
  encryption step. The header and payload are sent as in an unsigned frame [spec K15].
- **Signing does not hide content.** The sysid, message ID and payload all stay readable. The signed flag and the
  link ID are extra observables (one link ID per channel) [spec K15 "Link IDs"].

#### 2.7 MAVLink verdict
- **Certain (spec-defined):**
  - A HEARTBEAT with `type = 6` and `autopilot = 8` comes from a GCS or other non-autopilot component.
  - A HEARTBEAT with a valid autopilot and a vehicle MAV_TYPE comes from a flight controller [spec K10, K7].
  - Note: `autopilot = 8` alone also covers gimbals, cameras and similar components [spec K7], so `type = 6` is needed
    to say "GCS".
- **High:** the message classes in §2.2 and §2.3, and the sysid convention (255 descending for GCS, 1 ascending for
  autopilots) [spec K11 "usually, but not always"].
- **Both directions:** the mission and parameter transfer messages in §2.4. Their direction comes from the protocol
  sequence (who sent the request), not from the message ID.

---

### 3. mLRS (olliw42)

Roles: **"Tx" = the ground module** (in or connected to the handset), **"Rx" = the receiver on the aircraft**. The
theory notes use "Tx->Rx direction" for the uplink and describe "the vehicle at far distance … the receiver" [code K24,
"Frequency index in Tx OTA packets"].

#### 3.1 Does the aircraft transmit?
Yes. Every frame period has one Tx → Rx frame and, once connected, one Rx → Tx frame:
- **Tx (ground) loop:** each frame tick sets `doPreTransmit`, then `LINK_STATE_TRANSMIT` does `fhss.HopToNext()` and
  prepares the frame. `LINK_STATE_TRANSMIT_SEND` sets the frequency and sends ≥ 750 µs after the tick. After TX-done it
  goes to `LINK_STATE_RECEIVE` [code K21 l.844–851, l.895–930].
- **Rx (aircraft) loop:** `LINK_STATE_RECEIVE` hops (only when in SYNC or CONNECTED) and listens. A valid received frame
  sets `link_state = LINK_STATE_TRANSMIT`. The Rx transmits *without hopping again*, so on the same frequency
  [code K22 l.695–712, l.897].
- In LISTEN state the Rx does not transmit. It only cycles receive frequencies [code K22 l.900–918]. In SYNC/CONNECTED
  it transmits even after a missed frame [code K22 l.931–937].

#### 3.2 On-air differences

| Item | Tx → Rx (ground → air), `tTxFrame` | Rx → Tx (air → ground), `tRxFrame` | Source |
|---|---|---|---|
| Length | 91 B | 91 B ("we currently only support equal len") | [code K23 l.141; K17 `tTxFrame`/`tRxFrame`] |
| Sync word (bytes 0–1) | `Config.FrameSyncWord` | the same value | [code K18 l.134, l.422] |
| **status.frame_type (3 bits)** | **`FRAME_TYPE_TX = 0x00`**, `FRAME_TYPE_CMD = 0x02`, **`FRAME_TYPE_CMD_ENCRYPTED = 0x03`** | **`FRAME_TYPE_RX = 0x01`**, `FRAME_TYPE_CMD = 0x02` | [code K17 l.26–31; K18 l.137, l.425; check functions l.212–214 (Tx accepts 0/2/3), l.479 (Rx accepts 1/2)] |
| Status bit 7 | `is_32channels` | `spare1` | [code K17 `tTxFrameStatus` l.62–77, `tRxFrameStatus` l.80–94] |
| Status bits 16–22 | `fhss_index_band:1` + `fhss_index:6` | `LQ_rc:7` ("available only for Rx->Tx frame") | [code K17 same] |
| Bytes 7–24 | RC channel data (V1 or V2, 18 B) including an inner `crc1` | part of payload[82] | [code K17 `tFrameRcDataV1/V2`, `tTxFrame`] |
| Payload | 64 B | 82 B | [code K17 l.58–59] |
| CRC structure | without authentication: CRC over header + rc1 is also stored in `crc1`, then **continues over the rest including the `crc1` bytes** (offset `HEADER_LEN + rc1_len`) | one CRC over bytes 0–88 | [code K18 l.176–186 vs l.398–400]. This resolves the [U] in K25 §1.3 |
| Encryption (privacy) | encrypts the payload (level 1) or RC + payload (level ≥ 2) of type 0 and 3 frames | encrypts the payload of type 1 frames; `CMD_RX_SETUPDATA` (type 2) is never encrypted | [code K18 l.53 ("CMDs are currently encrypted/authenticated only for Tx -> Rx"), l.159–170, l.439–449] |
| Status in clear? | **yes.** `Encrypt(&status, 5, data, len)` encrypts only `data`; the 5-byte status is MAC associated data | yes | [code K19 `_encrypt_it`: `_crypt_it(data…)`, `MAC = poly1305(header ‖ nonce ‖ ciphertext)`]. This resolves the [U] in K25 §1.3 |
| Nonce role byte | `nonce[11] = 0x55` (Tx) | `0xAA` (Rx) | [code K19 `_encrypt_it`]. **Not on air**: only `_nonce_len` (3–4) bytes are sent |
| Commands | `FRAME_CMD_GET_RX_SETUPDATA` (32), `SET_RX_PARAMS` (34), `STORE_RX_PARAMS` (35), `GET_RX_SETUPDATA_WRELOAD` (36), `GET_RX_SETUPDATA_STARTUP` (37): "tx -> rx" | `FRAME_CMD_RX_SETUPDATA` (33): "rx -> tx" | [code K17 l.249–260] |
| Bind frames (19 Hz mode, bind frequency) | `bind_signature = "mLRS\x01\x02\x03\x04"` | `"mLRS\x04\x03\x02\x01"` | [code K20 l.42–43; K17 `tTxBindFrame`/`tRxBindFrame` "different for Tx and Rx"] |
| Order in the frame period | **first**, right after the hop | **second**, after a valid Tx frame, same frequency | [code K21, K22 as in §3.1] |
| PHY | same modem settings both ways (LoRa IQ normal; same SF/BW/CR per mode) | same | [notes K25 §1.1, §1.5] |

#### 3.3 Visible without decoding vs needs decoding
- **Without decoding:** on each hop the first burst is the ground Tx. A second burst of the same length (91 B air time)
  on the same frequency is the aircraft Rx.
  - Evidence: [code K21/K22 state machines].
  - Certainty: **high**, not certain. A missed Tx frame still yields an Rx frame when in sync.
  - The two bursts also come from different oscillators, so they have different carrier offsets [U, measure].
  - A lone mLRS emitter that never gets a reply is the ground Tx (the Rx stays silent in LISTEN) [code K22].
- **With decoding** (LoRa/FSK/FLRC demod + CRC-16/MCRF4XX): `frame_type` 0 or 3 means ground → air; 1 means
  air → ground; 2 means a command in either direction, told apart by the command byte (33 is the Rx reply). Bind
  signatures differ too.
  - Certainty: **certain**. The field is protocol-defined, and each receiver rejects frames with the other side's type
    [code K18 l.212–214, l.479].

#### 3.4 Position data
- mLRS frames carry no native position.
- Position appears only inside the serial payload. The default link mode on the Rx is `2: mavlinkX` [code K23 l.86].
  The mavlinkX format (a MAVLink re-framing/compression) was not examined here, so its parsing is [U].
- In privacy mode the payload is encrypted [code K18].
- The Rx emits its own RADIO_STATUS with sysid 51 by default (`SETUP_RX_MAVLINK_SYSTEM_ID 0 // 0: 51`) and treats the
  GCS as sysid 255 [code K23 l.88, l.113]. Whether these frames are sent over the air or only to the autopilot port is
  [U, not traced].

---

### 4. OpenLRS / OpenLRSng

Roles: the TX module (ground, `TX.h`) and the RX (aircraft, `RX.h`).

#### 4.1 Does the aircraft transmit?
- **Only when telemetry is enabled** (`bind_data.flags & TELEMETRY_MASK`, mask 0x18: PASSTHRU 0x08, FRSKY 0x10,
  SMARTPORT 0x18) [code K29 l.48–52; K27 `handlePacketRX` l.429–431].
- Without telemetry the RX never transmits in normal operation. The exception is bind/config replies [code K27
  `bindReceive` l.875 ff.].

#### 4.2 On-air differences
| Item | TX → RX (ground → air) | RX → TX (air → ground) | Source |
|---|---|---|---|
| Packet length | `pktsizes[flags & 7]` ∈ **{7, 11, 12, 16, 17, 21}** B (default 11) | **always 9 B** (`TELEMETRY_PACKETSIZE`; `tx_packet_async(tx_buf, 9)`) | [code K28 l.43, `getPacketSize`; K29 l.92; K27 l.525; K26 l.1145] |
| Byte 0 (meta) | `[uplink seq][downlink seq][6-bit type]`: 0x00 servo, 0x01 failsafe, 0x38–0x3F serial 1–8 B | `[uplink seq][downlink seq][6-bit type]`: 0x00 link info, 0x38–0x3F serial 1–8 B | [code K27 l.77–88 (comments), l.479–497; K26 l.1056–1086]. The value ranges overlap, so byte 0 alone is **not** a direction cue |
| Downlink link-info body | — | `[1]` RSSI, `[2],[3]` analog inputs, `[4..5]` AFCC, `[6]` LQ bit count | [code K27 l.497–515; K26 l.1004–1007] |
| Si443x header (4 B) | `rf_magic`, byte 3 = `(rf_magic & 0xFF) ^ hop index` | the same (both call `setHopChannel`) | [code K28 `setHopChannel` l.278–283] |
| Frequency | the TX sends on `hopchannel[RF_channel]`, then increments the index for the next send; it stays tuned there to receive | the RX replies right after reception, then hops (`willhop = 1`) | [code K26 l.1144–1152; K27 l.429–440] |
| Order | first in each hop interval | second, same channel | same |
| Hop interval | `getInterval` adds a telemetry slot: `BYTES_AT_BAUD_TO_USEC(9, bps) + 1000 µs` when telemetry is on | — | [code K28 l.65–80] |
| Bind | `'b'` + bind_data | reply `'B'` (also 'P', 'U' for config replies) | [code K26 l.269–290; K27 l.889–933] |

#### 4.3 Visible without decoding vs needs decoding
- **Without decoding:**
  - The 9-byte downlink is shorter than every uplink size except 7 B. Burst duration at the known bit rate is therefore
    a strong cue [calc from K28/K29, U until measured].
  - Order within the hop interval also helps: the uplink comes first, the telemetry reply second on the same channel
    [code K26/K27].
- **With demodulation:** the Si443x length byte follows the 4-byte header. OpenLRSng sets no whitening [notes K25 §4,
  from register r_70; datasheet not fetched]. Length 9 means downlink; any other valid size means uplink.
  - Certainty: **certain** for stock OpenLRSng. The sets {7, 11, 12, 16, 17, 21} and {9} do not intersect [code K28 l.43].
  - Caveat: the 7-byte uplink size and other forks were not checked [U].

#### 4.4 Position data
- None native. The downlink carries either link info or 1–8 bytes of transparent serial per packet [code K27 l.488–497].
- That serial stream can hold FrSky hub / S.Port or MAVLink from the flight controller. The TX feeds it to
  `frskyUserData` or to the serial port [code K26 l.993–1003].
- Any position is therefore inside a reassembled third-party stream [U].

---

### 5. Open items / unconfirmed
1. SiK: confirm on a capture that the two radios hop on alternate `channel_map` entries, and that their carrier offsets
   differ enough to separate them [U].
2. SiK: whether RADIO_STATUS (51/68) ever appears on air, for example re-forwarded by an autopilot [U].
3. SiK defaults (MAVLINK=1, ECC=0, AES off) and `tdm_change_phase()` callers. Both are outside the local file set
   (`parameters.c`, `at.c`) [U].
4. mLRS mavlinkX payload format, and whether the Rx's own RADIO_STATUS goes over the air [U].
5. mLRS C bitfield order in the status bytes: GCC on ARM packs LSB-first [notes K25 §1.2, U].
6. MAVLink: for vehicle-state messages the direction is semantic, because the XML descriptions mostly do not name the
   sender. The firm rules are the HEARTBEAT rule (K10) and the descriptions quoted in §2.2 / §2.3.
7. OpenLRSng: no whitening is inferred from register values; the Si443x datasheet was not fetched [notes K25].

## Part D — FrSky, FlySky, HoTT, Hitec, DSM, Futaba, RadioLink, Hubsan, Bayang, Redpine

Research only. GPL sources were read, not copied; constants are quoted, logic is described in prose.

Tags: **[code]** read in firmware source (MPM = TX side; Betaflight = aircraft-receiver side; EdgeTX = handset
decoder). **[spec]** published spec / vendor header. **[doc]** project documentation (MPM `Protocols_Details.md`,
code comments). **[notes]** only in our research notes. **[calc]** computed by me from [code] register values.
**[U]** unconfirmed / inferred. "Visible without decoding" = burst duration, channel, timing; "needs decoding" =
sync word, length byte, type byte, CRC.

### Sources

MPM = `/Users/srikanth/Documents/modules/spectrum_intelligence/research/drone_transmitters/src_gpl_reference/mpm/`

| id | source |
|---|---|
| M1 | MPM `FrSkyD_cc2500.ino` (`FRSKYD_data_frame` 60-95, `FRSKYD_callback` 128-213) |
| M2 | MPM `FrSkyDVX_common.ino` (state enum 115-123, CC2500 configs 239-346, `FrSkyX_seq_sport` 404-484, `FrSkyX_initialize_data` 538-543) |
| M3 | MPM `FrSkyX_cc2500.ino` (`FrSkyX_build_packet` 85-116, `FRSKYX_callback` 118-245, `FRSKYX_init` 247-290) |
| M4 | MPM `FrSkyR9_sx1276.ino` (`FrSkyR9_build_packet` 67-103, EU 123-158, `FRSKYR9_init` 160-223, `FRSKYR9_callback` 225-317) |
| M5 | MPM `FrSkyV_cc2500.ino` (whole file; no receive path) |
| M6 | MPM `FrSkyL_cc2500.ino` (LR12; whole file; no receive path) |
| M7 | MPM `AFHDS2A_a7105.ino` (sizes 19-20, `AFHDS2A_build_packet` 183-294, `AFHDS2A_callback` 304-483) |
| M8 | MPM `A7105_SPI.ino` (`A7105_WriteData` 21-40, `AFHDS2A_A7105_regs` 279-285, ID 0x5475c52A at 409) |
| M9 | MPM `FlySky_a7105.ino` (packet[0] 140, WriteData 156; no receive path) |
| M10 | MPM `HOTT_cc2500.ino` (lengths 22-24, init values 74-80, `HOTT_prep_data_packet` 172-289, `HOTT_callback` 291-524) |
| M11 | MPM `Hitec_cc2500.ino` (`HITEC_build_packet` 119-200, `HITEC_callback` 223-391, telemetry table 405-447) |
| M12 | MPM `DSM_cyrf6936.ino` (`DSM_build_data_packet` 171-195, `DSM_callback` 315-584) |
| M13 | MPM `DSM.ino` (`DSM_set_sop_data_crc` 117-144) |
| M14 | MPM `Futaba_cc2500.ino` (whole file; no receive path) |
| M15 | MPM `RadioLink_cc2500.ino` (lengths 27-28, `RLINK_send_packet` 236-300, validate 365-383, RC4G 388-424, callback 440-560) |
| M16 | MPM `Hubsan_a7105.ino` (bind 98-130, data 147-271, `hubsan_check_integrity` 276-285, callback 288-445) |
| M17 | MPM `Bayang_nrf24l01.ino` (constants 22-30, packet 55-200, `BAYANG_check_rx` 203-239, callback 261-322) |
| M18 | MPM `Redpine_cc2500.ino` (whole file; no receive path) |
| M19 | MPM `Protocols_Details.md` (FRSKYV 850, FRSKYD 863, FRSKYL 885, FRSKYX 907, AFHDS2A 225, HUBSAN 329, DSM 545, HITEC 1010, HoTT 1039, RadioLink 1069, SFHSS 1137, BAYANG 1692, Redpine 2381, R9 2610) |
| W1 | MPM `Telemetry.ino` https://github.com/pascallanger/DIY-Multiprotocol-TX-Module/blob/master/Multiprotocol/Telemetry.ino (`frsky_process_telemetry` 362-520; D8 check 366, 386; D16 RF layout comment 409-427; CRC 430) |
| W2 | Betaflight RX `src/main/rx/cc2500_frsky_d.c` https://github.com/betaflight/betaflight/blob/master/src/main/rx/cc2500_frsky_d.c (`buildTelemetryFrame` 136-149, trigger 241, send 294-302) |
| W3 | Betaflight RX `src/main/rx/cc2500_frsky_x.c` (frame 178-240, `receiveDelayUs` 357, `telemetryReceived` 381, send 468-477, `telemetryDelayUs` 565-577) |
| W4 | Betaflight RX `src/main/rx/cc2500_redpine.c` (`STATE_TELEMETRY` declared at 73, never used) |
| W5 | EdgeTX `radio/src/telemetry/frsky_defs.h` (hub GPS IDs 42-52, S.Port `GPS_LONG_LATI_FIRST_ID 0x0800` 107) |
| W6 | EdgeTX `radio/src/telemetry/flysky_ibus.cpp` (`AFHDS2A_ID_GPS_LAT/LON/ALT 0x80/0x81/0x82` 104-106, `GPS_FULL 0xFD` 115) |
| W7 | EdgeTX `radio/src/telemetry/hott.cpp` (sensor IDs 35, `HOTT_TELEM_GPS 0x0A` 132, GPS lat/long 161-167) |
| W8 | EdgeTX `radio/src/telemetry/spektrum.cpp` (sensor address = first RF byte, 563; `I2C_GPS_LOC 0x16`, `I2C_GPS_STAT 0x17`, `I2C_GPS_BIN 0x26`, `I2C_REMOTE_ID 0x27` 73-82) |
| W9 | Spektrum `Telemetry/spektrumTelemetrySensors.h` https://github.com/SpektrumRC/SpektrumDocumentation (`TELE_DEVICE_GPS_LOC 0x16` 51, `GPS_STATS 0x17` 52, `GPS_BINARY 0x26` 67, `REMOTE_ID 0x27` 68) |
| W10 | RFENG "Futaba S-FHSS Protocol Overview" https://rfengfpv.wordpress.com/2017/01/10/futaba-s-fhss-protocol-overview/ (author's reply in comments, 2019-01-01) |
| N1 | `research/drone_transmitters/10_cc2500_a7105_xn297_flarm_xbee.md` |
| N2 | `research/drone_transmitters/17_hott_hitec_r9.md` |
| N3 | `research/drone_transmitters/12_rc_links_more.md` |
| N4 | `research/drone_transmitters/03_rc_links.md` |

Copies of the web files read are in `/private/tmp/claude-501/s/228721547976/scratchpad/ctl_tlm/web/`.

Notes on the method. MPM is a TX. It shows what the TX sends and what it *accepts* as telemetry: the length check,
the bytes it validates, the channel and the listen window. It does not show how often a genuine receiver answers.
Where Betaflight's receiver code exists (FrSky D8/D16, Redpine), it gives the aircraft side. A burst duration
marked [calc] uses CC2500 preamble/sync/CRC settings from the register tables plus the length byte.

---

### Summary table

| protocol | aircraft TX? | best discriminator | without decoding | verdict |
|---|---|---|---|---|
| FrSky D8 | yes (D4R/D8R; MPM telemetry build) | hop slot: every 4th 9 ms slot is the RX's; content bytes 3-7 | slot / timing only; **same length 0x11, same duration** | **high** (no type field; length identical) |
| FrSky D16 v1/v2 FCC | yes, after every frame (BF) | length byte **0x0E** vs 0x1D | shorter burst, same channel, ~5.2-8.6 ms after the TX burst | **certain** |
| FrSky D16 LBT (EU) | yes | length 0x0E vs 0x20 (v1) / 0x1D (v2) | shorter burst, 4.0-8.2 ms after TX | **certain** |
| FrSky R9 (ACCST) | yes unless bound "telem OFF" | payload length 13 vs 26 (FCC/flex) or 14 (EU); CRC seed; TX ID at bytes 9-10 | FCC/flex: shorter burst; **EU: same air time** | **certain** (FCC/flex) / **certain after decode** (EU) |
| FrSky V8 | no (one-way) | n/a | n/a | **certain one-way in MPM** [code+doc] |
| FrSky L (LR12) | not in MPM | n/a | n/a | [U] (MPM has no RX path) |
| FlySky AFHDS 1 | not in MPM | n/a | n/a | one-way per MPM [code]; genuine [U] |
| FlySky AFHDS 2A | yes | byte 0: 0x58/0x56 (TX) vs 0xAC / 0xAA with byte 9 != 0xFD (RX) | **no**: both 38-byte FIFO [code], same channel | **high** (0xAA shared) |
| Graupner HoTT | yes | 50 B vs 22 B fixed length; sync 2C6E in Sync mode | **yes**: ~3.7 ms vs ~1.9 ms burst, same channel, 3.88-7.9 ms after TX | **certain** |
| Hitec Optima/Minima | Optima: yes; Minima: [U] | length 0x1A vs 0x0C | shorter burst after the 4-repeat group, same channel | **certain** |
| Spektrum DSM2/DSMX | only telemetry-capable RX/TM1000; bind reply | timing: 3rd burst of the 11 ms frame, on CH2's channel; byte 0 = sensor address | channel + timing (high) | **high** (same length, SOP, CRC seed as CH2) |
| Futaba S-FHSS | no (one-way) | n/a | n/a | **certain one-way in MPM**; genuine: [web] |
| RadioLink Surface/Air | yes (when TX requests, byte1 & 0x02) | length 0x0F vs 0x21; echoed header | shorter burst, same channel, 10.5-17.9 ms after TX | **certain** (per sub-protocol) |
| Hubsan H107/H501 | yes (MPM HUB build) | byte 0 = 0xE0/0xE1 + 8-bit checksum | **no**: both 16 B, same channel | **certain** (type byte) |
| Bayang (XN297) | only Silverware firmware | byte 0 = 0x85 + checksum | period 5 ms instead of 2 ms; possibly no CRC [U] | **certain** after decode |
| Redpine | no | n/a | n/a | **certain one-way** (MPM TX + Betaflight RX) |

---

### 1. FrSky D8 (CC2500, 2-way)

1. **Aircraft transmits:** yes. MPM `FRSKYD_callback` turns the radio to receive once per cycle and parses
   frames with `frsky_process_telemetry` when built with `TELEMETRY` [code M1 159-199]. Betaflight's D8 receiver
   builds and sends a telemetry frame when it receives a control packet whose counter byte satisfies
   `packet[3] % 4 == 2` [code W2 241]. No option bit enables it; the receiver always answers on that slot (BF:
   `USE_RX_FRSKY_SPI_TELEMETRY` build) [code W2]. MPM doc: "Telemetry enabled for A0, A1, RSSI, TX_RSSI, TX_LQI and
   Hub" [doc M19 863].
2. **Differences:**
   - Length byte: **identical, 0x11** in both directions. Control `packet[0]=0x11` [code M1 64]; telemetry
     `frame[0]=0x11` [code W2 136]; MPM accepts `len == buffer[0]+3` with `len <= 0x11+3` [code M1 176, W1 366].
     Same CC2500 config (31.04 kb/s per our N1, same `FRSKYD_cc2500_conf`) both ways [code M2 263-282].
   - Bytes: both carry TX ID in bytes 1-2 [code M1 65-66, W2 137-138]. Control: byte 3 = counter 0..187
     [code M1 67, 158], byte 4 = telemetry sequence echo, byte 5 = `rx_tx_addr[1]` (=1 in MPM non-clone, M1 113),
     bytes 6-17 = 8 channels (12-bit) [code M1 74-94]. Telemetry: byte 3 = A1, byte 4 = A2, byte 5 = RSSI (dBm byte),
     byte 6 = hub user-byte count (MPM accepts 1..10), byte 7 = sequence id, bytes 8.. = FrSky hub bytes
     [code W2 139-149, W1 386-402].
   - Channel: the telemetry uses its own hop slot. MPM's cycle is TX, TX, TX, RX with the hop counter advancing
     once per slot (`counter = (counter+1) % 188`, channel `hopping_frequency[counter % 47]`), so the RX's frame
     sits on the hop index where a 4th control packet would be [code M1 151-212]. BF hops `nextChannel(1)` before
     replying [code W2 235-243]. -> telemetry is on a *different* channel from every control packet of that cycle.
   - Timing: MPM cycle = 9000 + 9000 + 7500 + 1300 + 9200 us = 36 ms; RX on from 8.8 ms to 18.0 ms after the
     3rd control packet [code M1 151-212]. **Conflict [U]:** Betaflight sends the telemetry frame 1380 us after it
     receives the counter%4==2 packet [code W2 294]; with MPM's schedule that frame would fall before MPM's receiver
     is enabled. One of the two does not match genuine FrSky timing; I could not resolve it from these sources.
3. **Without decoding:** duration does not separate them (same length, rate, preamble, sync) [calc]. Only the slot
   pattern (3 control bursts at ~9 ms, then one burst on a 4th hop channel from the other end, which has a different
   RSSI/CFO) separates them [U, inferred from the slot structure]. With decoding: content heuristics (byte 6 <= 10;
   hub bytes 0x5E framing; control byte 5 constant per TX).
4. **Verdict: high, not certain.** No type field and no length difference; a CRC-valid D8 telemetry frame has the
   same sync, length, TX-ID position and hardware CRC as a control frame. **Library impact [U, from reading
   cc2500.py]:** `rc_link/cc2500.py` accepts D8 by sync D391 + length 0x11 + HW CRC, so a D8 receiver's telemetry
   frame will pass as a D8 control packet (TX ID still correct; "counter" and "channel" fields wrong).
5. **Position:** yes. D8 carries the FrSky hub stream, which has GPS IDs `GPS_ALT_BP_ID 0x01`, `GPS_SPEED_BP_ID
   0x11`, `GPS_LONG_BP_ID 0x12`, `GPS_LAT_BP_ID 0x13` [code W5 42-52]; it needs a hub GPS sensor on the receiver.

### 2. FrSky D16 / X (ACCST v1, v2.x), FCC

1. **Aircraft transmits:** yes. MPM listens after every control packet [code M3 186-242]; Betaflight's X receiver
   sends a frame after every good control packet (`telemetryReceived = true`, then STATE_TELEMETRY) [code W3 381,
   445-477]. Telemetry and the S.Port handshake are always present in the control packet (byte 21 = RX/TX seq,
   byte 22 = count) [code M3 104, M2 404-484]. Note R9 has an explicit "telem OFF" bind bit; D16 in MPM has none.
2. **Differences:**
   - Length byte: control **0x1D** (30 bytes incl. length) [code M3 273]; telemetry **0x0E** (15 bytes)
     [code W3 178; doc-comment W1 414 "PKLEN 0E"; MPM accepts exactly 17 FIFO bytes = 15 + 2 status, M3 202].
   - Header: both carry TX ID in bytes 1-2 [code M3 92-93, W3 179-180]; control byte 3 = `rx_tx_addr[1]` (0x02),
     telemetry byte 3 = same constant (v1 echoes packet[3]; v2 sends bindTxId[2]) [code W3 182-186]. Control
     bytes 4-5 = hop index + chanskip, 6 = RX number, 7 = failsafe flags, 9-20 = channels [code M3 96-101,
     M2 47-110]; telemetry byte 4 = RSSI|0x80 or A1, 5 = sequence handshake, 6 = S.Port byte count, 7-12 = S.Port
     bytes, 13-14 = CRC [code W1 409-427, W3 188-240].
   - CRC: same software CRC (`FrSkyX_crc`, table 0x1189...) over bytes 3.. in both [code M2 27-43, W1 430,
     W3 238]; v2 adds the CC2500 hardware CRC (PKTCTRL0 0x05) [code M2 517-519].
   - Channel: **same** as the control packet just sent (MPM sets the channel in DATA1, the next channel is applied
     only in the next DATA1) [code M3 146-195].
   - Timing (FCC): TX written at t0; RX on at t0+5.2 ms; frame read at t0+8.6 ms; next TX at t0+9.0 ms
     [code M3 184-195, 242]. BF replies `receiveDelayUs 5300` + `telemetryDelayUs 400` (v1/v2 FCC) after its
     packet timer [code W3 357, 565, 573]. Bit rate same both ways (70 kb/s v1, ~77 kb/s v2 per MDMCFG3 0x61/0x84)
     [code M2 302, 523].
3. **Without decoding:** yes: a burst about half as long on the same frequency 5-9 ms after each control burst.
   [calc] v1 FCC, 4 B preamble + 4 B sync (MDMCFG1 0x23, MDMCFG2 0x13): control 38 B -> 4.3 ms, telemetry 23 B ->
   2.6 ms at 70 kb/s (v2: +2 B CRC each, ~77 kb/s).
4. **Verdict: certain.** Length 0x0E only occurs from the receiver; CRC-valid with TX ID [code W3, W1]. Our
   N1 line 209 "(length 0x0E? [U])" and `cc2500.py`'s "telemetry length unverified" can be upgraded to [code].
5. **Position:** yes, via S.Port bytes; S.Port GPS IDs `GPS_LONG_LATI_FIRST_ID 0x0800`..`0x080F` (and GPS alt /
   speed IDs) [code W5 107]. Needs a GPS sensor or a flight controller sending S.Port GPS.

### 3. FrSky D16 LBT (EU)

Same as section 2 except [code M3, M2]:
- Control length **0x20** for v1 LBT (`packet_length = 0x20` when `FrSkyFormat & 2`), **0x1D** for v2 LBT
  [code M3 270-273]; telemetry **0x0E** [code W3 178]. Rate from `FRSKYXEU_cc2500_conf` (MDMCFG3 0xF8, ~100 kb/s
  per N1) both ways [code M2 307-326].
- Timing: 400 us listen-before-talk (RSSI > 14 -> low power), TX, RX on at +4.0 ms, read at +8.2 ms, cycle 9 ms
  [code M3 151-195, 242]. BF: `telemetryDelayUs` 1400 (v1 LBT) / 1500 (v2 LBT) after 5300 [code W3 569, 577].
- Without decoding: shorter burst [calc v1: 41 B -> 3.3 ms vs 23 B -> 1.8 ms at ~100 kb/s], same channel,
  4-8 ms after the TX burst. **Verdict: certain** (length byte). **Position:** S.Port GPS as section 2.

### 4. FrSky R9 (ACCST, SX1276 LoRa)

1. **Aircraft transmits:** yes, unless bound with "telem OFF": bind byte `packet[6] |= 0x40` (FCC/flex) or
   `packet[5] |= 0x40` (EU) [code M4 86-93, 140-150]. MPM listens only in a `TELEMETRY` build [code M4 257-314].
2. **Differences:**
   - Modem: same LoRa SF6, BW 500 kHz, CR 4/5, implicit header, preamble 9 both ways (RX side only changes the
     payload length) [code M4 200-205, 264-275].
   - Payload length: control **26 B** (FCC / 868 / 915 flex) or **14 B** (EU) [code M4 186-189]; telemetry
     **13 B** (`SX1276_22_PAYLOAD_LENGTH 13`, `REGRXNBBYTES == 13`) [code M4 267, 281].
   - Layout / CRC: control bytes 0-2 = TX ID, 3 = hop index, 4 = chanskip, 5 = RX number, then channels, 20-23
     S.Port seq, CRC-16 (`FrSkyX_crc`, init 0) in 24-25 [code M4 67-103]; EU: CRC-8 (poly 0x07, init 0xFF) in
     byte 13 [code M4 105-157]. Telemetry: TX ID[1..2] at bytes **9-10**, CRC-16 in 11-12 with **seed =
     TX ID[1] + TX ID[2]*256** [code M4 284]; bytes 0-8 = the D16 telemetry body (byte 0 RSSI|0x80 or battery,
     then seq, count, S.Port) mapped to D16 bytes 4-12 [code M4 286-294].
   - Channel: **same** frequency (no retune between TX and RX) [code M4 251-277].
   - Timing: 460 us settle, TX, RX on at TX+11.14 ms, window 7.4 ms, then 1 ms; period 20 ms [code M4 250-316].
3. **Without decoding:** FCC/flex: yes, by air time [calc, SX1276 implicit header, no payload CRC
   (`ConfigModem2(6,false,false)` [code M4 202], 128 us symbols): 26 B -> 48 payload symbols + 13.25 preamble =
   ~7.8 ms; 13 B -> 28 + 13.25 = ~5.3 ms]. **EU: no** — 14 B and 13 B both give 28 payload symbols [calc], so the
   bursts are the same length; only the slot (11.1-18.5 ms after the control burst on the same frequency) separates
   them. With decoding: try both lengths; which CRC/seed passes decides.
4. **Verdict: certain** (different length *and* different CRC seed and ID position; a 13 B frame with the seeded
   CRC cannot be a control frame). Without decoding: high for FCC/flex, timing-only for EU.
5. **Position:** yes, S.Port GPS (body is the D16 S.Port stream) [code M4 292-294, W5 107].

### 5. FrSky V8 (one-way)

1. **No.** MPM doc: "FrSkyV = FrSky 1 way" (V8R4, V8R7, V8FR) [doc M19 850-853]; `FrSkyV_cc2500.ino` has no
   receive path (no SRX / FIFO read; the only telemetry reference is the serial sync call at 121) [code M5].
2-5. n/a. **Verdict: certain one-way** within MPM; any V8-band burst is control (or another TX).

**FrSky L (LR12, MPM `FRSKYL`):** MPM transmits only (256-byte bit-expanded frame, 18 ms period) [code M6 22-23,
140-212]; no receive path. Whether L9R receivers transmit is **[U]**.

### 6. FlySky AFHDS (1)

1. MPM transmits only: data `packet[0]=0x55`, bind `0xAA`, 21 bytes, no receive path [code M9 140, 156].
   Genuine AFHDS 1 receivers transmitting: **[U]** (not in any source read). No telemetry/position.

### 7. FlySky AFHDS 2A

1. **Aircraft transmits:** yes, receiver telemetry 0xAA / 0xAC; also during bind (0xBC with byte 9 = 0x01 carries
   the RX ID) [code M7 333-348, 442-466]. MPM doc: telemetry enabled; RX firmware 1.6+ for full telemetry
   [doc M19 225-233]. How often the receiver answers is not in MPM (it checks after every packet) — our N4 line 34
   "telemetry every 5th" is **[notes]/[U]**.
2. **Differences:**
   - Length: MPM writes 38 bytes, reads 37 [code M7 19-20], but the A7105 FIFO length is set by register 0x03 =
     **0x25** (FIFO end pointer -> 38 bytes) in `AFHDS2A_A7105_regs` [code M8 280-281], which applies to receive as
     well -> both directions are 38 bytes on air **[U: FEP semantics from A7105 datasheet memory, not re-read]**.
   - Sync/ID: same A7105 ID code 0x5475C52A both ways [code M8 409].
   - Type byte 0: TX sends **0x58** sticks, **0x56** failsafe, **0xAA** settings (byte 9 = **0xFD**, byte 10 = 0xFF,
     sent every 1313 packets ~5 s or on change), 0xBB/0xBC bind [code M7 183-294, 426-441]. RX sends **0xAA**
     normal telemetry (4-byte sensor entries from byte 9: id, instance, 16-bit value; 0xFF end), **0xAC** extended,
     **0xAA with byte 9 = 0xFC** = "RX asks for settings" [code M7 72-146, 445-449]. MPM ignores received
     `AA FD FF ...` packets as "the RX configuration" [code-comment M7 448-449] — so an 0xAA/0xFD frame can come
     from either side **[U which]**.
   - Both carry TX ID in bytes 1-4 and RX ID in 5-8; MPM validates telemetry by TX ID [code M7 189-190, 450].
   - Channel: **same** (A7105_WriteData tunes, TX; RX is strobed without retuning) [code M7 396, 470-480; M8 21-40].
   - Timing: 3.85 ms period; RX enabled ~1.55-1.7 ms (WRITE_TIME) after TX, until the next packet [code M7
     296-302, 468-482].
3. **Without decoding:** no length difference [code/U above]; same channel. Only the slot (a burst inside the
   3.85 ms gap, before the next hop) and the different transmitter (RSSI, CFO) [U].
4. **Verdict: high.** 0x58/0x56 = control and 0xAC = telemetry are certain [code]; 0xAA is shared by TX settings
   and RX telemetry — byte 9 separates them (0xFD = settings, sensor ID / 0xFC = RX) except the ambiguous
   `AA FD` echo. Our `afhds2a.py` already labels 0xAA "settings / telemetry".
5. **Position:** yes when a GPS sensor is on the iBUS: `AFHDS2A_ID_GPS_LAT 0x80`, `LON 0x81`, `ALT 0x82` (4-byte,
   degrees x 1e7), `GPS_FULL 0xFD`, `GPS_STATUS 0x0B`, `GPS_DIST 0x14` [code W6 87-115].

### 8. Graupner HoTT

1. **Aircraft transmits:** yes. Bind replies (TX ID + RX ID) and telemetry pages [code M10 375-501]. Telemetry
   polling is driven by the TX: byte 28 = 0x80 "no sensor", or 0x89..0x8E = sensor being polled; byte 29 = 0x02
   normal / 0x01 text menu / Sync-mode sequence `((seq+1)<<3)|1|2` [code M10 240-273].
2. **Differences:**
   - Fixed length: TX **50 B** (PKTLEN 0x32), RX **22 B** (PKTLEN set to 22 before RX) [code M10 22-23, 278, 371].
     FEC on (MDMCFG1 0xA3), whitening + CRC (PKTCTRL0 0x44), MSK [code-comment M10 51-80].
   - Sync: TX **D3 91**; RX **D3 91**, or **2C 6E** when byte 29 has any of bits 7..3 set (Sync sub-protocol)
     [code M10 325-326, 363-367].
   - Bytes: TX 0-1 hop-table value, 2 hop index, 3 upper/lower/failsafe flag, 4-27 12 channels, 28-29 sensor/menu,
     30-38 0xFF, 39 0x07, 40-44 TX ID, 45-49 RX ID [code M10 140-289]. RX 0-4 TX ID, 5-9 RX ID, 10 warnings,
     11 page, 12-21 page data [code-comment M10 402-421].
   - Channel: **same** (no retune between TX and RX) [code M10 315-374].
   - Timing: 1.095 ms LBT listen, TX, RX on 3.88 ms after STX, read 4.025 ms later, 1 ms; 10 ms period
     [code M10 315-374, 520-521].
3. **Without decoding:** yes. Burst ~3.7 ms (TX) vs ~1.9 ms (RX) at 249.94 kBd [notes N2 83, 151-154, consistent
   with [calc] 2*(50+2+2)*8 vs 2*(22+2+2)*8 coded bits]; same channel; 3.9-7.9 ms after the TX burst.
4. **Verdict: certain** (fixed lengths 50 vs 22; in Sync mode also a different sync word).
5. **Position:** yes, GPS sensor id **0x0A** (TX polls 0x8A; page 1 byte 12 = 0xA0), lat/long, alt, speed,
   heading, distance [code W7 35, 132, 161-167; M10 270, 448].

### 9. Hitec (Optima / Minima / Micro)

1. **Aircraft transmits:** Optima: yes (bind negotiation + telemetry; "OPT_FW" full telemetry, "OPT_HUB" basic)
   [doc M19 1010-1035; code M11 294-376]. Minima: bind byte 4 = `bind_phase+0x10`; MPM still listens, but whether
   Minima/Micro transmit is **[U]**.
2. **Differences:**
   - Length byte: TX data **0x1A** (27 B), TX bind **0x16** [code M11 131, 165]; RX telemetry **0x0C**
     (FIFO 15 = 13 + 2 status; `len==15`), RX bind reply **0x0A** (FIFO 13) [code M11 299-321].
   - Sync: both use the TX ID as sync (SYNC1 = id[3], SYNC0 = id[2]) [code M11 239-241]; both carry TX ID in
     bytes 1-3 [code M11 125-127, 299].
   - Telemetry body: byte 4 = 0, byte 5 = frame number (0x00, 0x11..0x1C), byte 12 = 0 [code M11 321-370].
   - Channel: **same**: 4 identical TX bursts on one channel, then RX on that channel [code M11 264-293].
   - Timing: prep 462 us, 4 x TX at 2736 us spacing, RX on 4 x 2736 = 10.94 ms after the first TX for 4.636 ms;
     22.5 ms period [code M11 260-293, 388].
3. **Without decoding:** yes: the 5th burst on the channel, after the 4-repeat group, and shorter [calc, 24 B
   preamble (MDMCFG1 0x73) + 4 B sync + 2 B CRC at 249.94 kBd: 57 B -> 1.8 ms vs 43 B -> 1.4 ms].
4. **Verdict: certain** (length 0x0C/0x0A only from the RX).
5. **Position:** yes, frames 0x12 (latitude), 0x13 (longitude), 0x14 (GPS speed, altitude) from a Hitec telemetry
   station with GPS [code-comment M11 425-442].

### 10. Spektrum DSM2 / DSMX (CYRF6936)

1. **Aircraft transmits:** only receivers with telemetry (integrated telemetry RX or TM1000 module) [U for the
   product list; MPM says "Telemetry enabled for TSSI and plugins" and names the SR6200A, M19 547, M12 505]. A
   receiver also answers a bind (10-byte reply on the bind data code `98 88 1B E4 30 79 03 84`) [code M12 357-416];
   whether non-telemetry receivers answer is **[U]**. Without `DSM_TELEMETRY` MPM never listens [code M12 558-581].
2. **Differences:**
   - Length: control 16 B (`CYRF_WriteDataPacket`); telemetry read length from RX_COUNT, 16 B in practice (MPM
     forwards RSSI + 16 bytes; EdgeTX `SPEKTRUM_TELEMETRY_LENGTH 18` = 2 header + 16) [code M12 450-455, 520-524;
     W1 262-264; W8 57]. Bind reply 10 B [code M12 378].
   - SOP / data code / CRC seed: the RX window opens right after the CH2 packet with no reconfiguration, so the
     telemetry uses **CH2's RF channel, SOP code, data code and CRC seed (seed, not ~seed)** [code M12 490-508,
     M13 117-144]. Control CH1 uses `~seed`, CH2 `seed` [code M13 119-124].
   - Bytes: control bytes 0-1 = mfg ID[2..3] (DSMX) or their complement (DSM2/DSMR) [code M12 184-195];
     telemetry byte 0 = sensor address (`I2C_*` / `TELE_DEVICE_*`), byte 1 = secondary ID [code W8 563-565
     (RF byte 0 at EdgeTX packet[2] after header+RSSI: offset mapping [U]); spec W9].
   - Timing: CH1 -> 4010 us -> CH2 -> RX on ~1.95 ms (AVR) / 1.6 ms (STM32) after CH2 write, until 400-600 us
     before the next CH1; 11 ms frame (22 ms modes listen twice) [code M12 332-339, 490-556].
3. **Without decoding:** channel + timing: in DSMX, CH1 and CH2 are on different channels and a 3rd burst on CH2's
   channel 2-7 ms after CH2 is telemetry [code-derived, U as a detection rule]; same length -> same duration.
4. **Verdict: high.** No length/SOP/CRC-seed difference from the CH2 packet; byte 0 (sensor address vs mfg-ID
   byte) can collide by chance [U]. The slot is protocol-defined but MPM's window is wide.
5. **Position:** yes: `GPS_LOC 0x16`, `GPS_STATS 0x17`, `GPS_BINARY 0x26`, and **`REMOTE_ID 0x27` (SkyID)**
   [spec W9 51-68; code W8 73-82].

### 11. Futaba S-FHSS

1. **No.** MPM has no receive path (`Futaba_cc2500.ino`: no SRX, no FIFO read) [code M14]; "This protocol does
   not use bind on the TX side. The RX attaches to the first S-FHSS TX around it" [doc M19 1137-1150]. RFENG: "S-FHSS
   is a single duplex mode ... the receiver does not communicate back" [web W10, author comment]. T-FHSS (not
   S-FHSS) has telemetry [notes N3 291, vendor page cited there].
2-5. n/a. **Verdict: certain one-way in MPM; genuine S-FHSS one-way [web, secondary].**

### 12. RadioLink (Surface, Air, DumboRC; RC4G)

1. **Aircraft transmits:** yes when the TX sets the **telemetry-request flag** byte 1 bit 0x02 (MPM sets it when
   `packet_count > 3`, i.e. after a few frames without telemetry; ~1 telemetry per 100 ms per the comment)
   [code M15 243-247, 476-481, 553-555]. RC4G: no receive path [code M15 441-453]. Doc lists telemetry for
   Surface and Air [doc M19 1069-1094].
2. **Differences:**
   - Length byte: TX **0x21** (33) [code M15 27, 242]; RX **0x0F** (15) [code M15 28, 493]. Caveat: RC4G TX
     packets also use length 0x0F [code M15 396], and DumboRC-P command / telemetry frames are variable [code
     M15 318-383] — the length rule holds within Surface/Air.
   - Bytes: both carry the 4-byte TX ID at bytes 2-5 [code M15 266, 372, 531]; telemetry byte 6 **echoes the TX
     header byte 1** (MPM checks `packet_in[6]==packet[1]`) [code M15 531]; byte 7 RSSI, 8 RX batt, 9 batt
     [code M15 533-535]. Checksum = byte sum (DumboRC-P adds the TX ID) [code M15 159-167, 365-383].
   - Channel: **same** (no retune before RX) [code M15 154-157, 482-488].
   - Timing: TX, RX on at +10.5 ms, read at +17.9 ms, period 19.9 ms [code M15 434-436, 480-488].
3. **Without decoding:** yes, a shorter burst on the same channel ~10.5-17.9 ms after a control burst, only after
   frames with the request bit [code].
4. **Verdict: certain** for Surface/Air (length 0x0F + echoed header + TX ID); per sub-protocol for DumboRC/RC4G.
5. **Position:** no GPS fields in MPM (RSSI and voltages only) [code M15 513-536]; DumboRC-P raw frames go to Lua
   [U content].

### 13. Hubsan (H107 / H301 / H501)

1. **Aircraft transmits:** yes: bind handshake replies [code M16 300-371] and, in data mode, telemetry frames when
   MPM is built with `HUBSAN_HUB_TELEMETRY` [code M16 400-428]. Doc: "Telemetry enabled for A1=battery voltage
   and TX RSSI" [doc M19 331].
2. **Differences:**
   - Length: both **16 B** [code M16 318, 394, 421].
   - Type byte 0: TX **0x20** data, **0x40** vTX frequency, **0xE8/0xE9** (H501 extras), bind 1..9 [code M16
     104, 147, 155, 263, 268]; telemetry **0xE0 or 0xE1** (`(packet[0]&0xFE)==0xE0`), checksum byte 15 = -(sum of
     0..14) [code M16 276-285]; battery in byte 13 [code M16 423].
   - Sync: same A7105 ID (`ID_NORMAL`/`ID_PLUS`, then the bound session ID) [code M16 300-371, 455-466].
   - Channel: **same** as the TX burst (H107's DATA_5 goes to channel+0x23, RX stays there) [code M16 388-412].
   - Timing: TX, RX from +3 ms polled each 1 ms to +10 ms; 10 ms cycle [code M16 400-437].
3. **Without decoding:** no (same length, channel). Only "a second burst in the 3-10 ms gap" [U].
4. **Verdict: certain** after decoding (header 0xE0/0xE1 + checksum is never sent by the TX).
5. **Position:** not in MPM (battery only). H501S GPS position over this link: **[U]**.

### 14. Bayang (XN297 toys)

1. **Aircraft transmits:** only with Silverware-type firmware: option bit `BAYANG_OPTION_FLAG_TELEMETRY` (0x01)
   [code M17 46, 55-66, 286-302]; doc: "enable telemetry with Silverxxx firmware" [doc M19 1703-1708]. Stock toys:
   no [doc M19 "Option=0 ... normal Bayang protocol"].
2. **Differences:**
   - Length: both **15 B** payload, same 5-byte address (RX address = TX address) [code M17 26, 274-276].
   - Type byte 0: TX **0xA5/0xA6** data; bind **0xA4 / 0x53 / 0xA1-0xA3** (0xA1/0xA3 announce telemetry)
     [code M17 55-71, 106-111]; telemetry **0x85**, byte 14 = 8-bit sum of 0..13; bytes 3-6 battery, 7 packet rate,
     8-9 PID [code M17 203-235].
   - CRC: MPM comment "can't test the CRC since it seems to be disabled on telemetry packets" [doc-comment M17 208]
     -> telemetry may lack the XN297 CRC (2 bytes shorter) **[U]**.
   - Channel: **same** as the last TX packet [code M17 100-101, 307-319].
   - Timing: period **5 ms with telemetry vs 2 ms without**; RX from ~1 ms after TX to 4.4 ms [code M17 23-24,
     261-262, 307-319].
3. **Without decoding:** the 5 ms cadence reveals a telemetry-enabled link; a burst in the gap is the aircraft [U].
4. **Verdict: certain** after decoding (0x85 + checksum only from the aircraft). Our `xn297.py` lists A1-A6/0x53
   only; 0x85 frames are not recognised [read from xn297.py 29-30].
5. **Position:** no (battery, link rate, PID) [code M17 214-230].

### 15. Redpine

1. **No.** MPM transmits only (11-byte packets, 2 ms / 20 ms) [code M18 20-133]. Betaflight's Redpine receiver
   declares `STATE_TELEMETRY` but never enters it [code W4 73]. **Verdict: certain one-way** (both ends read).

---

### Could not confirm

- **FrSky D8 telemetry timing**: MPM listens 8.8-18 ms after the counter%4==2 packet; Betaflight transmits 1.38 ms
  after receiving it. Conflict unresolved [M1 151-212 vs W2 294].
- **AFHDS 2A telemetry on-air length** (38 vs 37 B) rests on the A7105 FIFO-end-pointer meaning of register 0x03;
  I did not re-read the A7105 datasheet. Receiver answer rate ("every 5th", N4) not in code.
- **AFHDS 2A `AA FD ...`**: whether the receiver echoes the settings frame (MPM ignores such received frames).
- **DSM**: which receivers transmit (telemetry RX / TM1000 only?) and whether non-telemetry receivers answer bind;
  exact byte offset mapping of EdgeTX's `packet[2]` to RF byte 0 (inferred).
- **Hitec Minima/Micro** telemetry; **FrSky LR12 (L9R)** and **AFHDS 1** receivers transmitting; **Hubsan H501S
  GPS**; **Bayang telemetry CRC absence**.
- **S-FHSS one-way** for genuine Futaba gear rests on MPM's absence of a receive path plus a secondary web comment.
