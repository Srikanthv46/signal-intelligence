# 24 — Telemetry detection and classification (PARKED 2026-12-08)

Status: **the YOLO / per-box classifier topic is parked by the user.** The ExpressLRS single-packet role rule and the
`_osc_groups` fix below are **done** (Py + C++ 2026-12-08, PLAN CT9); the rest is not implemented.

## The user's goal
- A YOLO model on spectrogram images localises control_signals, video_signals, drone_id, remote_id. Today it
  boxes control and telemetry packets alike as "telemetry".
- Wanted: a DSP classifier that takes the downconverted IQ of one box (packet) and says **control or telemetry,
  for sure**; then a second stage tells the telemetry protocol (MAVLink, ExpressLRS, other).
- Purpose: detect an **autonomous drone with no video downlink** from its telemetry alone.

## Conclusions so far
1. **Role cannot be decided protocol-blind.** Both directions of almost every RC / telemetry link use the same
   modulation, channel, bandwidth and length; only the protocol's rules (slot schedule, packet types, sender
   fields) differ. So the order is **protocol first, then role** (decoder + research file 23 rules), with
   certainty. Protocol-blind cues (oscillator, timing, power) are inference only → `unknown`.
2. **ExpressLRS cannot reveal an autonomous drone:** the receiver transmits only while connected to a handset
   (rx_main: no telemetry when `connectionState == disconnected`). Autonomous drones are found through links that
   transmit on their own: SiK / RFD900 MAVLink (433 / 868 / 915 MHz), Microhard-type modems, LTE modems,
   Wi-Fi / ESP links, Remote ID / DroneID. MAVLink direction is certain from one frame (sysid / compid,
   HEARTBEAT type: vehicle vs MAV_TYPE_GCS = 6).
3. Proposed entry point: `classify_box(iq, fs, fc[, box])` → protocol, role, role_certainty, reason.

## ExpressLRS 2.4 GHz single-packet role (bench 2026-12-08, not implemented)
Data: `bench/elrs_li/data/single_2g4_20261208.jsonl` (414 FEC-clean candidates, 112 Pluto snapshots of
2026-12-08, fmcomms5 excluded; collector `bench/elrs_li/single.py`) and `survey_2g4_20261208.jsonl`.
- Slot nonce parity from one packet: CRC seed low byte = UID5 ^ N; UID5 bit 0 = IQ inversion
  (tx_main / rx_main `invertIQ = UID[5] & 1`; LR1121 driver: 900 MHz always STANDARD).
  **Measured sign:** on the LR1121 2.4 GHz side our `iq_inverted == True` ⇔ UID5 bit 0 = 0 (34 / 34 dual-band
  links where the nonce walk fixes the bit; 915 MHz side of the same link shows `iq_inverted == False`).
  So `elrs_identity`'s `uid5_bit0 = int(inv)` is **backwards for LR1121 2.4 GHz**; SX1280 sign unmeasured
  (the 500 Hz link's bit is not fixed by its walk).
- Rule (240 dual-band 150 Hz packets, no contradiction):

  | slot N | content | n | role |
  |---|---|---|---|
  | odd | RC data | 82 | control (receiver never sends in odd slots: N % TlmDenom == 0) |
  | even | link stats (LQ ≤ 100, SNR −80..60 quarter-dB) | 80 | telemetry |
  | even | RC data | 21 | control (handset; ratio sparser than 1:2 — ELRS changes ratio on the fly) |
  | even | DATA chunk | 57 | probably telemetry; handset uplink DATA (MSP) is possible → open question |

  DATA bodies seen: 27 all-zero, others `01 50 ..`, `01 8b ..`, `00 05 ..` (not yet tied to CRSF frames).
  **Resolved (same data): the 57 DATA chunks are the receiver's telemetry.** (a) Slots: 57 / 57 even, 0 odd,
  although the handset uses odd slots most (82 odd vs 21 even RC); handset DATA would land mostly in odd slots.
  (b) Carrier ppm per session: DATA = link-stats ppm, not RC ppm, every session (e.g. TELEMTRY_AND_CONTROL 1932:
  DATA 4.47, LS 4.46, RC 4.82; TELE_OR_CON 1816: DATA 0.44, LS 0.39, RC 0.90; tight ranges). Per packet this is
  still inference (a handset MSP burst is possible), so even + DATA → telemetry "high" at most.
- Certainty proposal: odd → control "high" (CRC not checkable alone, polarity sign bench-measured); even +
  link stats → telemetry "high"; even + RC → control "high"; even + DATA → open.

## Bug found (not fixed yet)
`detector._osc_groups` treats a ppm spread ≤ `LINK_PPM_SPLIT` (0.3) as **one oscillator**. The ELRS receiver
corrects its frequency to the handset, so the two radios differ by only ~0.25 ppm (handset +4.75, receiver +4.50
in `193202_356/659`, `193205_407`, `193209_934`, `191959_887`): 9 telemetry packets were labelled control,
"certain". Fix idea: never conclude "one oscillator" from a small spread (groups unknown instead); add the
polarity / UID5-bit-0 constraint and the content rule to the role decision. Same fix in C++.

## Done in this session (Python + C++)
- `link_check` counts distinct slots (copies of one packet on several carriers at once count once; 50 Hz
  "links" were copies). Tests: `test_elrs_link.py::test_copies_of_one_packet_do_not_verify_a_link`, vectors.
- Observation: 500 Hz captures show up to 9 same-slot copies, some with opposite IQ polarity (mirror-type
  front-end products); origin not established.

## Still pending from earlier
- Full Python regression + C++ parity (ask the user first).
- `testdata/README.md` row `LIVE_ELRS_2G4_2440MHz` still says "CR_LI, not decodable": it now decodes (OTA8
  `2g4_100hz_8ch`, 3 identical packets, same nonce — unexplained).
