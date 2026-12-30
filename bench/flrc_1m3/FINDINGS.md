# 2.4 GHz SX1280 FLRC 1.3 Mb/s FHSS link (2026-12-15)

Capture: `~/Downloads/tmp/tmp/20261215_121308_753-Ch0` (signal-vault, Pluto, 2440 MHz, 61.44 MSps,
2,000,000 samples = 32.6 ms, gain 40, ci16). It is now `testdata/live/LIVE_FLRC_1M3_2440MHz`.
The signal-vault folder label ("HOLI") is wrong, according to the user. Ignore it.

`decode_flrc.py <sigmf-data>` decodes every packet in this capture (about 2 s).

## What the pipeline said (before)
- 11 signals. Only the BLE adverts were decoded.
- **The hopper was not recognised:**
  - two of its four dwells became separate "unknown" boxes: #6 at 2432.8 MHz and #9 at 2461.3 MHz, both "BPSK-like";
  - the dwell at 2466.5 MHz was swallowed by the wide #10 box;
  - the dwell at 2428.4 MHz had no box at all.
- **"OFDM link-like, 15 kHz SCS, SNR 44 dB" at 2425.9 MHz:**
  - a weak 15 kHz CP-OFDM is really there (see below);
  - the 44 dB SNR and the "drone" role come from the strong BLE device on the same frequency.
- **Second BLE signal at 2412.02 MHz:** it has `channel_mismatch` (whitened for channel 38). It is the
  2nd-order product of the 2426 MHz BLE device (−14 MHz × 2). It is not a second device.
- **#8 "unknown, BLE-like" at 2454.0 MHz:** the IQ image of the same BLE device.
- **#1 at 2416 MHz and #10 at 2465.6 MHz (wide, about 5 dB):** the floor rises about 10 dB, smoothly
  and symmetrically, towards both band edges. This is AD9361 sigma-delta noise shaping, not a transmitter.
  Neither has a Wi-Fi 3.2 µs CP correlation.
- **#5 at 2429.98 MHz:** a CW line at exactly 2430.000 MHz. With the 2460.000 MHz line, it sits at
  LO ± integer MHz: an own-clock spur.
- **#7 at 2440.000 MHz:** DC / LO leakage.
- **#0 at 2410.38 MHz:** a 15 kHz, 0.8 ms speck at the band edge. Unexplained, and too short to measure.

## The hopper, measured from the IQ
- **Modulation:** 2-level GFSK. Discriminator clusters at ±330 kHz (h ≈ 0.5, GMSK). Symbol-rate line at
  **1.3000 Mbaud**. That is exactly SX1280 `FLRC_BR_1_300_BW_1_2`; no SX1280 GFSK or nRF/BK rate is 1.3 Mb/s.
- **No FEC (CR 1) and no whitening.** The payloads hold runs of `d4` filler and zeros, and retransmitted
  copies are bit-identical.
- **CRC-32 = SX1280 FLRC polynomial 0xF4ACFB13** (MSB first):
  - found with the RevEng trick: the XOR of two same-channel copies of one payload is divisible by
    0xF4ACFB13 (chance 2⁻³²);
  - 20/20 packets pass, each with one of two seeds per direction;
  - seeds over the payload after the sync word: downlink A 0x64436FFF / B 0x2350B427, uplink
    C 0xB2635D43 / D 0x16DC6DE8;
  - what selects the seed is unknown. It is neither the channel nor the payload, and copies of one
    payload can use either seed. Perhaps an implicit ARQ or sequence bit.
- **Frame:** preamble `…AAAA` + `4`, then a 32-bit sync, then a fixed-length payload, then CRC-32.
  - Downlink: sync **0x3EE2A488**, 129 bytes. Uplink: sync **0x3EE22488** (one bit different), 34 bytes.
  - Both payloads start `d1 ec`: probably a link or network ID.
  - Downlink: `a2`, then a byte holding a flag (`ef/ed/ec` → `2c/2e`: the flag changed at 21.4 ms) and the
    hop field, then a type marker (`a5 12` / `25 12` / `67 24` / `ed 0a`), then high-entropy data.
  - Uplink: a byte that changes every hop (`27 05 1b 99`), then a near-constant body
    (`11 44 52 00|18 45 44 11 11 ee 44 44 ee 44 d4 d4 96 ef db 54 01 54 d4 d4 fc 24 d4`), then 5 changing
    bytes. It looks like a control / status / ACK frame.
- **Timing (TDD FHSS):**
  - hop frame **4.90 ms**;
  - each dwell: uplink 34 B (0.33 ms), gap ~0.16 ms, then 4 × downlink 129 B (0.93 ms each) every
    **1.057 ms**;
  - the uplink has its own CFO and is 6–8 dB weaker than the downlink, so it comes from a second unit;
  - downlink about 843 kb/s gross.
- **ARQ:** the downlink payload sent at 11.58 ms (2461.5) is resent at 19.27 and 22.44 ms (2428.4); the one
  at 20.32 is resent at 24.17. So the link acknowledges and retransmits.
- **Channels seen** (4 of about 6.6 frames fell inside the 2410.8–2469.2 MHz usable band):
  2461.50 → 2466.52 → 2428.44 → 2432.43 MHz (Pluto frame, ppm not corrected). The hop set extends
  outside the capture.
- **Product:** not identified. A web search found no commercial product built on SX1280 FLRC 1.3 Mb/s with
  129-byte frames. The throughput (~0.8 Mb/s, ARQ, asymmetric down/up) fits a long-range data / telemetry /
  low-rate video link or a wireless audio product. Label it "SX1280 FLRC 1.3 Mb/s FHSS link".

## Weak 15 kHz CP-OFDM at 2425.9 MHz
- **Setup:** BLE and hopper skirts strictly blanked (about 20 ms of quiet time).
- **Result:** the CP correlation at lag 66.5 µs is 0.030. It is 0.005 at other lags and 0.005 in a quiet
  reference band.
- **Mirror check:** the mirror frequency 2454.1 MHz shows 0.008, so this is not an image.
- **Reading:** about −2 dB SNR in ~1.4 MHz, continuous. Too weak to decode; its role and make are unknown.

## In the library (2026-12-15)
- `rc_link` now decodes this link in Python (`flrc.py`) and C++ (`flrc.cpp`).
- **Output on `LIVE_FLRC_1M3_2440MHz`:** 4 signals "Semtech FLRC link (1.3 Mb/s, SX1280-class)", one per hop
  channel, each `success` at confidence 0.95, with 20/20 packets CRC-valid.
- **Nodes:**
  - 0x43EE2248: 34 B, 1 frame per dwell, role hint "control-like";
  - 0x43EE2A48: 129 B, 4 frames per dwell, role hint "telemetry/video-like".
  - Both roles are inferred from the frame schedule only.
- **Checks:** C++ parity is 13/13 signals identical; pytest 418 passed; `si_tests` 210/210.

## Product and direction (open)
- The user suspects a Skydroid T12 remote with its R12 receiver.
- **Public FCC grants:**
  - R12 (FCC ID 2ATGZQZYZR12): 2402–2480 MHz, digital-modulation (DSS) class, 0.94 mW conducted.
  - T12 (FCC ID 2ATGZQZYZT12): 2420–2480 MHz, listed as a "2.4G video transmitter".
- The test reports (chip, modulation) were not retrievable (HTTP 403).
- **Verdict:** the hypothesis is consistent but not confirmed.
- **To settle the product and the direction:**
  - capture with the sticks idle, then moving;
  - capture once near the remote and once near the drone;
  - capture the T12 alone (receiver unpowered): only its own frames remain.
  - The frames that change with stick motion are the control frames.

## Second capture: idle link (2026-12-16, `HOLI_20261215_121310_246`, testdata `LIVE_FLRC_1M3_IDLE_2440MHz`)
- **Bench decode:** `decode_flrc.py` decodes all 10 packets with the 4 known seeds, so the seeds are stable
  across captures 1.5 s apart.
- **Dwells:** 2446.48 MHz (seed B downlink) and 2450.48 MHz (seed A downlink). The uplink uses seed C in both.
- **Downlink:** idle. The 4 frames in a dwell are identical, mostly 0xD4 fill:
  `d1eca28fd6e9b454d4d4d4d40d549ca0a47c…` in dwell 1, `…a28c…` in dwell 2.
  - Bytes 0–2 are constant (d1 ec a2); byte 3 changes between dwells and pairs with the seed (8f → B, 8c → A).
  - In the first capture the long frames carried high-entropy data and were retransmitted across channels (ARQ).
- **Uplink:**
  - first capture: `d1ec 27/05/1b/99 1144520045441111ee4444ee44d4d496efdb…`;
  - here: `d1ec cf/4b 114452f645441111ee4444ee44d4d4d4…`;
  - byte 2 changes every frame (a counter or hop index), and the body barely changes. That fits an idle
    control stream.
- **Library:**
  - verifies only the 2 uplink frames: identical repeats give the joint seed search no second distinct packet;
  - the 2449.12 MHz "unknown" is the FLRC lower sideband (±1.30 MHz, ~24 dB down, only during the dwells);
  - `digital_vtx` had also named the hops "Autel EVO II SkyLink-like (hop timing)". That is fixed: a timing-only
    name now yields to a successful decode.
