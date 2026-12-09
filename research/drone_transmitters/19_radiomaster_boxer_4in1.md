# 19 — RadioMaster Boxer 4in1: every signal it can put on air (research)

Tag: **research** (2026-10-28). Desk research only: nothing here is verified on a real Boxer yet; no testdata holds a
Multiprotocol signal. The library work it implies is listed in §7 and tracked in `PLAN.md` (items K1–K6).

**Sources and licence:**
- **Hardware:** vendor and review pages, cited in §1.
- **Protocol PHY:** DIY-Multiprotocol-TX-Module (pascallanger, **GPL-3**), master branch, read 2026-10-28.
  - It is read as an oracle only. This file records facts and numbers; no code is copied, and the C++ stays GPL-free.
  - Appendices A–D cite `file:line` in that tree (https://github.com/pascallanger/DIY-Multiprotocol-TX-Module/tree/master/Multiprotocol).
  - CC2500 numbers are computed from the register values with the TI datasheet formulas.
- **Markers:** `[?]` = not stated in the source (datasheet knowledge, inference or a code quirk; needs the bench);
  `[ds]` = a datasheet fact.

## 0. Summary
- The Boxer 4in1 transmits from **one internal 2.4 GHz module** with four RF chips: TI CC2500, AMICCOM A7105,
  Cypress CYRF6936 and Nordic nRF24L01. Firmware is DIY Multiprotocol on an STM32, and output is up to 20 dBm.
- **About 105 protocol numbers** exist in the firmware.
  - Six never transmit: Scanner, FrSky_Rx, Bayang_Rx, XN297Dump, PROTOLIST and CONFIG.
  - Two transmit only a bind reply: DSM_Rx and AFHDS2A_Rx.
  - FrSky R9 needs an SX1276, which the Boxer's internal module does not have.
  - All the rest are 2400–2483.5 MHz FHSS or single-channel links. Redpine fast mode reaches 2502 MHz, out of band.
- **Only one protocol is on air at a time**, the one set in the active model. Every model switch resets the chips and
  leaves at least 100 ms with no RF; the new link then comes up with a new ID and hop set.
- **Second emitter on the same link:** many receivers or models transmit back (telemetry, bind replies). That is a
  second signal on the same channel, a few ms after each TX packet (§4).
- **External JR bay:** the Boxer can carry any JR module (ELRS 900 / 2.4, Crossfire, Ghost, Tracer, another MPM). Those
  are covered in files 03 / 07 / 08 / 12.
- **No Wi-Fi or Bluetooth on the 4in1 variant.** The ELRS variant's module adds them (§1.2).
- **Library today:**
  - **Decodes:** FrSky D8 / D16 v1 / v2 / LBT, AFHDS 1 / 2A, Hubsan, RadioLink, HoTT, Hitec, S-FHSS, Bayang and the
    1 Mb/s XN297 / nRF toys (MJXQ, CX10, JJRC345, H8_3D, E016H, Potensic, V2x2, SymaX).
  - **Timing only:** DSM.
  - **Not covered:** most A7105 surface / heli protocols, every other CYRF6936 protocol, every 250 kb/s XN297 protocol,
    FrSky V / L, Corona, Redpine, Ares and Skyartec.
  - **Misattribution:** Kyosho FHSS would be reported as "FlySky AFHDS 2A (binding)" (§6.1, item K1).

## 1. The radio

### 1.1 Boxer hardware (all variants)
| Item | Value | Source |
|---|---|---|
| Variants | **4-in-1 Multiprotocol** (CC2500 + A7105 + CYRF6936 + nRF24L01), **CC2500-only**, **ELRS 2.4 GHz** | Oscar Liang review; GetFPV / vendor listings |
| Firmware | EdgeTX (2.8.x at launch); the internal module speaks the Multi serial protocol | Oscar Liang |
| Main MCU | STM32F407VGT6 | Oscar Liang |
| RF output | 4-in-1 and CC2500: **up to 20 dBm** (100 mW); ELRS: up to 30 dBm (1 W, fan-cooled) | Oscar Liang; GetFPV |
| Band | 2.400–2.480 GHz | Oscar Liang |
| Antenna | removable T antenna, RP-SMA, 3.43 dBi | Oscar Liang |
| External bay | JR-size ("JR / FrSky / Crossfire compatible"); XT30 pass-through in the battery cover | Oscar Liang; vendor listings |
| Other radios | none found for the 4in1 / CC2500 variants (no Bluetooth or Wi-Fi mentioned anywhere) [?] | – |

**EIRP:** 20 dBm + 3.43 dBi ≈ 23.4 dBm. India's 2.4 GHz de-licensed band (GSR 45(E), 2005) allows up to 4 W EIRP [?].

### 1.2 The ELRS variant, for completeness
- **RF:** SX1280 + PA, 2.4 GHz LoRa / FLRC. ELRS is covered in files 03 / 07.
- **Wi-Fi and BLE:** the internal ELRS module is ESP32-based [?]. That gives:
  - a Wi-Fi AP "ExpressLRS TX" in update mode (already labelled, PLAN W3);
  - ESP-NOW for the Backpack, if the backpack firmware is on (PLAN G7);
  - BLE in "BLE Joystick" mode. Vendor listings mention Bluetooth only for the ELRS variant.

### 1.3 The internal 4-in-1 module
- **MCU:** STM32 (F103-class, 128 KB) running DIY Multiprotocol. Not every protocol fits in 128 KB (`_Config.h:169`),
  so the shipped build's protocol list should be read from EdgeTX on the bench [?].
- **Regional builds:**
  - FCC builds carry every protocol.
  - EU LBT builds carry only LBT-capable ones (FrSky X / X2 LBT, HoTT LBT, DSMX, …) [vendor: RM 4IN1 listings].
- **TX ID:** a random **global ID** kept in EEPROM (resettable from the STM32 UUID through CONFIG).
  - `MProtocol_id` = global ID + **RX_num** (0–63), so every model memory with a different RX_num gives a different
    TX ID, hop set and address on the same Boxer.
  - Exceptions use fixed IDs: §6.2.
- **Power** is the chip output before the module PA. The PA gain is not published; the high level reaches about +20 dBm
  out [?].

| Chip | Bind | Range check | Low | High |
|---|---|---|---|---|
| CC2500 | −30 dBm | −30 | −6 | +1 (LBT busy: −4) |
| A7105 | −23 dBm | −23 | −11 | +1 |
| CYRF6936 | −35 dBm | −30 | −18 | +4 |
| nRF24L01 | reduced "bind power" | – | – | NRF_POWER |

  So **bind packets are about 24–40 dB weaker** than normal traffic: a monitor sees a binding Boxer only at short
  range.
- **Frequency fine-tune:**
  - CC2500: the `option` byte, −127..+127 × ~1.59 kHz, so up to about ±200 kHz off grid.
  - A7105: a compile-time setting only, up to ±0.3 MHz, off by default.
  - A carrier offset is per unit and per model, not a module signature (as file 11 already says).
- **Failsafe packets:** AFHDS2A (type 0x56), WFLY2 and R9 only.

## 2. Chip PHYs (what a detector keys on)
| Chip | Grid | Modulations / rates used | Frame | Notes |
|---|---|---|---|---|
| **CC2500** | f0 + n × spacing (per-protocol f0 2400–2433 MHz, spacing 0.19995–0.3999 MHz; 1.4996 MHz for S-FHSS) | 2-FSK / GFSK / MSK, 9.99 kb/s – 249.94 kb/s; the 250 kb/s nRF / XN297L emulation is GFSK ±127 kHz | preamble + sync (D391 default; 5A60 Ares; ABCD / BADC / ABA5 RadioLink; TX ID for Hitec and Skyartec) + optional length + payload + CRC-16 | FEC (K=4, rate ½) and PN9 whitening on HoTT; whitening on Hitec and RadioLink |
| **A7105** | 2400 + 0.5 × ch MHz (+~1 kHz) | FSK ~±186 kHz [?]; 500 / 250 / 125 / 100 kb/s | 4 B preamble + **4 B ID code** + fixed payload + optional CRC-16 / Hamming (7,4) FEC; never whitened | the ID word names the family (§6.2) |
| **CYRF6936** | 2400 + ch MHz (1 MHz) | DSSS 8DR 64-chip (125 kb/s), 8DR 32-chip (250 kb/s), SDR 64-chip (15.6 kb/s); GFSK 1 Mb/s for HS6200 / RF2500 emulation | preamble 0x3333 + SOP code (32 / 64 chips) + length + data (DSSS) + CRC-16 (seed from the CYRF ID) | the SOP / data code pair is a function of the channel and the CYRF ID |
| **nRF24L01** | 2400 + ch MHz (1 MHz) | GFSK 250k / 1M / 2M | ShockBurst: 0x55 / 0xAA + address 3–5 B (+ 9-bit PCF if DPL) + payload + CRC-8 / 16 | XN297 emulation: `0C 71 0F 55` + scrambled address / payload / CRC (x^7+x^3+1, seed 0x71); LT8900 (Shenqi) and SSV7241 (FQ777) emulated as raw frames |

## 3. Every protocol by chip: what is on air
The full parameters per protocol (rates, sync / ID / address, payload, CRC, grid, hop rule, period, bind, telemetry,
identifying fields) are in **Appendices A–D**. This table gives the short form and the library status.

**Status key:**
- **D** = decoded by the library;
- **T** = detected or catalogued by timing / features, no decode;
- **–** = not covered;
- **(n/a)** = no RF from the Boxer.

### 3.1 CC2500 (Appendix A)
| MPM # | Protocol / sub | Key PHY | Hop / period | Library |
|---|---|---|---|---|
| 3 | FrSky D (D8, Cloned) | GFSK 31 kb/s, 299.93 kHz grid from 2404 | 47 ch, **one fixed table for every MPM** [?], 9 ms, RX reply in every 4th slot | D (`cc2500`) |
| 25 | FrSky V | GFSK 27 kb/s, 32-bit D391, 15 B | 50 ch, 9.006 ms, 1-way | – |
| 15 | FrSky X (D16 v1) FCC / EU-LBT | GFSK 70 kb/s ±57 kHz / 2-FSK 100 kb/s ±70 kHz | 47 ch from ID, 9 ms, S.Port reply each frame | D |
| 64 | FrSky X2 (D16 v2.1) | GFSK 77 kb/s (LBT 100 kb/s), HW CRC | 47 ch from ID, 9 ms | D |
| 67 | FrSky L (LR12) | 2-FSK 125 kchip/s, **no sync**, 11 chips per bit (0x712 / 0x0ED) | 47 ch, ~16.4 ms burst every 18 ms | – |
| 21 | Futaba S-FHSS | 2-FSK 128 kb/s, 13 B | 30 ch at 1.5 MHz, 2 packets 1.625 ms apart, 6.8 ms | D (`hitec`) |
| 37 | Corona V1 / V2 / FD_V3 | 2-FSK 100 kb/s, 400 kHz grid | 3 ch (+1 ID ch), 22.5 ms cycle | – |
| 39 | Hitec Optima / Minima | MSK 250 kb/s, sync = TX ID, whitening | 21 ch, 22.5 ms (4 packets + RX) | D |
| 57 | HoTT | MSK 250 kb/s + FEC, 50 B | 75 ch, 1 of 16 hop orders, 10 ms, LBT, RX reply each frame | D (`hott`) |
| 50 | Redpine fast / slow | MSK 250 kb/s 2 ms / 2-FSK 10 kb/s 20 ms | 49 ch from ID (fast up to 2502 MHz) | – |
| 108 | Ares | 2-FSK 50 kb/s, sync 5A60 | 60 ch **fixed table**, 6.67 ms, frames ×3 | – |
| 68 | Skyartec | MSK 228.5 kb/s, sync = ID | **single channel** = ID[0], 6 ms | – |
| 74 | RadioLink Surface / Air / Dumbo / RC4G | GFSK 38 kb/s, sync ABCD / BADC / ABA5 | 16 ch, 19.9 ms (RC4G 2 ch, 14.46 ms), RX reply | D (`radiolink`) |
| 69 | ESky150v2 | nRF emulation 250 kb/s | 70 ch, 10 ms | – |
| 80 | E016HV2 | nRF ESB emulation 250 kb/s, address E7E7E7E7 | single ch 2442–2471 | – |
| 87 | IKEA Ansluta | MSK 250 kb/s + FEC, 2436.2 MHz | – (disabled by default) | – |
| 54 / 55 / 127 | Scanner, FrSky_Rx, TEST | receive only / not built | – | (n/a) |

### 3.2 A7105 (Appendix B)
| MPM # | Protocol / sub | Rate, ID code | Hop / period | Library |
|---|---|---|---|---|
| 1 | FlySky (AFHDS 1), V9X9 / V6X6 / V912 | 500 kb/s, **0x5475C52A**, 21 B | 16 ch, 1.51 ms | D (`afhds2a`, AFHDS 1) |
| 1 | FlySky CX20 | 250 kb/s, FEC + CRC, 0x5475C52A | 16 ch, 3.98 ms | – (ID-code "-like" only) |
| 28 | AFHDS 2A | 500 kb/s, 0x5475C52A, 38 B FEC | 16 ch from ID, 3.85 ms, 37 B RX telemetry | D |
| 56 | AFHDS2A_Rx | MPM as receiver: bind reply only | – | (bind only) |
| 2 | Hubsan H107 / H301 / H501 | 100 kb/s, bind 0x55201041 / 0xAA201041, then session ID | **single channel** 2410–2465, 10 ms, model replies | D (`hubsan`) |
| 41 | Bugs | 250 kb/s, bind 0xAC59A453, fixed tables | 16 ch × 2 packets, 6.1 ms, model reply 1 MHz below | – |
| 53 | Height 5ch / 8ch | 250 kb/s, **0x25A53C45** | 2 ch, 1.5 ms bursts | – |
| 60 | Pelikan Pro / Lite / SCX24 | 250 / 125 kb/s, **0x06230623** | 29 ch; 7.98 / 18 / 15.07 ms | – |
| 73 | Kyosho FHSS / Syncro | 500 kb/s, **0x5475C52A**, 38 B FEC (as AFHDS 2A) | 32 ch, only 2401–2437 MHz in MPM, 3.852 ms | **misread as AFHDS 2A** (K1) |
| 73 | Kyosho Hype | 250 kb/s, bind 0xAF00FF00 | 15 ch, 0.931 ms | – |
| 79 | WFLY2 | 500 kb/s, bind 0x50FFFFFE, data 0x50xxxxxx | 64 ch at 1 MHz (2408–2471), 3.6 ms, RX reply | – |
| 84 | Joysway | 500 kb/s, ID = 0xF8 + ID; a 0x5475C52A packet every 254 packets on 2405 MHz | 2 ch, 6 ms | – (the beacon packet gives a wrong "AFHDS-like" ID hit) |

### 3.3 CYRF6936 (Appendix A §2)
| MPM # | Protocol / sub | Mode | Hop / period | Library |
|---|---|---|---|---|
| 6 | DSM2 / DSMX (1F / 2F, 11 / 22 ms), DSMR, DSM2SFC | 8DR 64-chip (DSMR 32-chip) | DSM2 2 ch by RSSI; DSMX / DSMR 23 ch; 2 packets 4 ms apart | T (catalog timing; PLAN R5 / G11 deferred) |
| 70 | DSM_Rx | receive; 10 B bind reply | – | (bind only) |
| 7 | Devo 6–12 ch | 8DR 32-chip | 3 ch by RSSI, 2.4 ms packets, hop every 9.6 ms, telemetry | – |
| 22 | J6Pro | 8DR 64-chip | 3 ch, 24.55 ms cycle, bind at 2482 MHz | – |
| 30 | WK2x01 (6 subs) | 8DR 64-chip | 3 ch, 11.2 ms | – |
| 40 | WFLY | 8DR 32-chip | 4 ch, 5.37 ms cycle | – |
| 43 | Traxxas TQ2 / TQ1 | 8DR 32-chip | single channel, 10 ms / 19.9 ms | – |
| 78 | M-Link | SDR 64-chip, no SOP | 78-hop table over odd channels, ~4.5 ms | – |
| 89 / 98 / 94 | Losi, Kyosho3, Scorpio | SDR / 8DR | 1 / 1 / 3 ch | – |
| 45 | E01X (E012 / E015 / E016H) | **HS6200 emulation**, GFSK 1 Mb/s, 2 guard bytes, scrambled | E012 4 ch (4.525 ms), E015 single ch | – (PLAN G6b) |
| 81 / 83 | E010R5, E129 / C186 | **RF2500 emulation**: GFSK 1 Mb/s, 4 chips per bit → 250 kb/s; E129 scrambled | 4 ch | – (PLAN G6b) |

### 3.4 nRF24L01 and CC2500-nRF emulation (Appendices C, D)
| Group | Protocols | Library |
|---|---|---|
| XN297 1 Mb/s, decoded | Bayang (all subs), MJXQ (WLH08 / X600 / X800), CX10 / Q2X2, JJRC345, H8_3D, E016H, Potensic | D (`xn297`, `toys`) |
| XN297 1 Mb/s, address known but no rule | CG023 / YD829, DM002, GW008 (enhanced), FX (6 subs), Hontai (4 subs), EazyRC, BugsMini, H36, Kamtom (enhanced), JIABAILE, MouldKg, Realacc (enhanced), SGF22, Shenqi2, V761, WPL, Xerall, Yuxiang, ZSX, MT99xx / MT99xx2 (1M subs), Q303 CX35 / CX10D / CX10WD, XK X420 / Cars | T (`xn297_like` with the descrambled address) |
| **XN297 / XN297L 250 kb/s** (CC2500 when fitted) | KF606, V911S, GD00X, BumbleB, OMP, Q90C, Q303 (unscrambled), MJXQ E010 / Phoenix, MT99 YZ (unscrambled) / F949G, XK X450 / MoFly, XK2, WL91X (unscrambled), UDIRC | – (PLAN G6b) |
| Plain nRF 250 kb/s | SymaX (std), V2x2 MR101, Hisky HK310, FY326, Cabell, LOLI, NCC1701, ASSAN data, SLT (NRF250K), Bluefly, ESky150v2 / E016HV2 (CC2500) | partly D (SymaX); rest – |
| Plain nRF 1 Mb/s | V2x2 / JXD506, SymaX5C, Hisky, KN, ESky, CFlie, YD717 (ESB ACK), Propel (ESB + ACK payload), NanoRF, Kyosho2, MJXQ H26D / H26WH | D (V2x2, SymaX5C); rest – (1 Mb/s GFSK bursts may be seen by the BLE / BR-EDR paths, unlabelled [?]) |
| nRF 2 Mb/s | ESky150 | T (ESB-like 2 Mb/s detector) |
| LT8900 emulation | Shenqi (sync 9A9A9A9A, 2402 + ch MHz) | – |
| SSV7241 emulation | FQ777 (250k, CRC seed 0x3C18, ×3 per period) | – |
| no TX | Bayang_Rx, XN297Dump, Fake | (n/a) |

## 4. Two-way links (the second emitter)
A detector should expect a burst from the far end after each Boxer packet, on the same channel unless noted.
- **CC2500:**
  - FrSky D8: every 4th 9 ms slot.
  - FrSky X / X2: S.Port frame each 9 ms frame.
  - HoTT: 22 B each 10 ms frame, telemetry sync 0x2C6E.
  - Hitec Optima: once per 22.5 ms.
  - RadioLink: 15 B reply.
- **A7105:**
  - AFHDS 2A: 37 B after each TX packet.
  - Hubsan: handshake, then battery.
  - Bugs: 16 B on hop channel − 1 MHz.
  - WFLY2: 32 B.
- **CYRF6936:**
  - DSM: telemetry window after the CH2 packet.
  - Devo: 3 of 4 slots.
  - Traxxas TQ2 and M-Link: reply each frame.
- **nRF / XN297:**
  - Every packet: CFlie and YD717 (ESB ACK); Propel (ACK + payload).
  - Optional telemetry: Bayang, BugsMini, Cabell V3_TELEM, FX QF012 / 9630 / Q560 / BM26, Kamtom, LOLI, NCC1701,
    V761, Yuxiang, OMP, SGF22, XK, MT99 Dragon, Shenqi2.
  - Bind replies only: CX10 Blue, GW008, EazyRC, FY326 / FY319, ASSAN, JIABAILE, BumbleB, MouldKg, Realacc WLV8TX,
    Xerall, UDIRC, XK2 (the model starts the bind).
- **Hubsan H107D:** the 0x40 packet sets the quad's **5.8 GHz analog video channel** (5645–5900 MHz), so a 2.4 GHz
  Hubsan link can come with an analog VTX carrier (`analog_vtx` sees it).

## 5. On-air behaviour that shapes detection
- **Model switch:** chips reset, then ≥ 100 ms with no RF, calibration (no TX), then a new link (new ID / hops).
- **Bind:** 1.8–12 s of packets at bind power (24–40 dB down), on a fixed bind channel / address per protocol:
  - FrSky: 2404 / 2405 MHz;
  - AFHDS 2A / Kyosho: 2406.5 / 2470 MHz;
  - DSM: 2413 MHz;
  - J6Pro: 2482 MHz;
  - Bayang: ch 0;
  - CX10: ch 2.
  Several nRF toys **autobind at every power-up** (Bayang, CX10, H8_3D, MT99xx, Hubsan H107, …), so a Boxer flying
  a toy sends a bind burst each time the model is powered.
- **Low-power and range-check modes:** 12–30 dB down for minutes. The same link looks like a far-away emitter.
- **The carrier offset** can be set deliberately (CC2500 `option`). Do not use it as a unit fingerprint without the bench.
- **Packet period alone separates most families.** Examples:
  - A7105 at 500 kb/s: 1.51 ms FlySky, 3.85 ms AFHDS 2A / Kyosho, 3.6 ms WFLY2, 6 ms Joysway;
  - A7105 at 250 kb/s: 6.1 ms Bugs, 0.93 ms Hype;
  - CC2500: 9 ms FrSky, 6.8 ms S-FHSS, 10 ms HoTT, 22.5 ms Hitec / Corona, 19.9 ms RadioLink, 6.67 ms Ares;
  - CYRF6936: 11 / 22 ms DSM, 9.6 ms Devo.

## 6. Identification hooks (model / module level)

### 6.1 Kyosho FHSS vs AFHDS 2A (a library fault today)
Kyosho FHSS (MPM 73) and AFHDS 2A are almost identical on air:
- same A7105 PHY, ID code 0x5475C52A, 38 B, Hamming FEC + CRC;
- types 0x58 (data) / 0xBC (bind), the same as AFHDS 2A;
- the same bind channels;
- packet period 3852 µs vs 3850 µs.

Differences:
- **Bytes 5–8 are always FF FF FF FF** in Kyosho data packets (`Kyosho_a7105.ino`). In AFHDS 2A, FF×4 only appears
  while binding.
- No RX telemetry.
- Hops only within 2401–2437 MHz in MPM, 32 channels (AFHDS 2A: 16 channels over 2400.5–2482 MHz).
- Bind packet byte 27 = 5 (FHSS) / 7 (Syncro).

So `afhds2a.py` labels a Kyosho data stream "FlySky AFHDS 2A, binding" with a CRC pass. Fix: item **K1**.

### 6.2 Fixed IDs, addresses and hop tables
These are signatures of the protocol, and in some cases of an MPM-based transmitter:
- **A7105 ID words:**

  | ID word | Protocols |
  |---|---|
  | 0x5475C52A | FlySky, AFHDS 2A, Kyosho FHSS, Joysway beacon |
  | 0x25A53C45 | Height |
  | 0x06230623 | Pelikan |
  | 0xAC59A453 | Bugs bind |
  | 0x55201041 / 0xAA201041 | Hubsan bind |
  | 0xAF00FF00 | Hype bind |
  | 0x50FFFFFE | WFLY2 bind |

  Bugs also sends the fixed bytes 76 71 94 in every packet.
- **nRF / XN297 family-wide addresses:**
  - CC×5: CX10 / Q2X2, GW008, FX816, JJRC345, GD_V1, MT99 (bind), XK2 / Q303 (bind).
  - Others: 26A86735CC (CG023, DM002 bind), C4570965 21 (H8_3D), EEDDCCBB11 (H20H), CC6C479053 (H36),
    CCDDEEDD (Kamtom), "GDKNx" (GD_V2), 695310ACEF (Kyosho2), 155923 (FY326), E7×5 (CFlie), C7953CBBA5 (SGF22),
    6688686868 (V2x2), 6D6A77 / 6D6A73 (MJXQ / SymaX5C), 74D13AF56C (Shenqi2), "Nano1", 46147B08 (WL91X).
  - Bind addresses: Appendix C §3.
- **Every MPM unit sends the same ID** for WPL (96 2A A9 32 B4, ch 12 / 42 / 61 / 29), UDIRC (F6 96 01 00 81),
  Kyosho2 (0A BD 31 DF, ch 32 / 63) and BumbleB (33 65, ch 2 / 40). Each is forced in the source.
  - A capture of one of these is therefore an MPM (or the original toy TX, which the forced ID imitates).
- **FrSky D8 through MPM** uses one fixed 47-channel table, n = (30·i) mod 235 with +1 at i = 3, 23, 47
  (`FrSkyD_cc2500.ino:104-112`). If genuine FrSky D8 transmitters derive their table from the TX ID [?], the hop order
  separates **MPM D8 from genuine D8**. That would be the first passive MPM-vs-genuine discriminator (file 11 §4.3 has
  none). It needs one genuine D8 capture (item K5).
- **Ares** uses one fixed 60-channel table for every transmitter; **HoTT** uses one of 16 fixed hop orders.
- **DSM:** the CRC seed reveals 2 bytes of the CYRF manufacturing ID; data bytes 0–1 hold ID2:ID3 (DSMX) or their
  complement (DSM2). MPM forces `sop_col ≠ 0` except for DSMR (an OrangeRX fix). That is an MPM tell [?].
- **RX_num → a different ID per model memory:** one Boxer flying two models shows as two unrelated TX IDs. Linking them
  needs the global ID, which is not on air.

### 6.3 Boxer vs other MPM radios
No on-air difference is known between the Boxer's internal module, the RM 4IN1 external module, a TX16S / Zorro /
TX12 internal 4-in-1 and other STM32 MPM modules (same firmware, same chips). The best report is "Multiprotocol
module (RadioMaster Boxer / TX16S / Zorro / RM 4IN1 / other STM32 MPM), model unresolved". It can say more only when:
- the protocol is LBT-only (EU build);
- or the EdgeTX build's protocol list excludes something [?].

## 7. What this means for the library (items for PLAN.md)
| # | Item | Effort / value |
|---|---|---|
| K1 | **Kyosho FHSS vs AFHDS 2A** in `afhds2a.py`: RX ID FF×4 on 0x58 packets + 2401–2437 hop range + no telemetry → "Kyosho FHSS / Syncro (A7105)". Also stop calling a 0x5475C52A hit "AFHDS 2A-like" when the period is 6 ms on 2405 MHz (Joysway beacon) | small; removes a wrong label |
| K2 | **A7105 ID-word table** (Height, Pelikan, Bugs, Hubsan, Hype, WFLY2, Joysway prefix 0xF8) in the existing A7105 correlator → "-like" labels with rate / period checks; decode where the payload layout is known (CRC / sum) | small–medium; covers 7 protocols |
| K3 | **250 kb/s XN297 path** (G6b part 1): same descrambler as `xn297.py` at 250 kb/s, CC2500 grid 0.99976 MHz × n; plus unscrambled XN297 (Q303, MT99 YZ, WL91X) and the plain nRF 250k frame (SLT, Bluefly) | medium; ~17 protocols, many toy drones |
| K4 | **HS6200 / RF2500 / LT8900 / SSV7241 emulations** (G6b part 2): the frame layouts are now in Appendices A / D (guard bytes, 4-chip coding, scramble tables, CRC seeds) | medium |
| K5 | **MPM fingerprints** (§6.2): fixed-ID protocols → "Multiprotocol module" model block; FrSky D8 fixed hop order, which needs a genuine D8 capture | small; the D8 part needs a genuine D8 capture (K6) |
| K6 | **Bench captures of a Boxer 4in1** into `testdata/live` (one per protocol family): FrSky D8 / X / X2 / L, AFHDS 2A, FlySky, Hubsan, DSM2 / DSMX, Devo, Bayang, a 250k XN297 protocol, Kyosho, HoTT, Hitec. LOs 2420 and 2460 MHz cover the band; burst-ms = 3 × period; record RX_num and protocol in the README row | needed to promote anything to `proven` |
| – | Other CYRF6936 DSSS (Devo, J6Pro, WK, WFLY, Traxxas, M-Link) | stays with R5 / G11 (deferred) |
| – | FrSky V / L, Corona, Redpine, Ares, Skyartec (CC2500, sync words known) | low priority: legacy / surface / niche, but the blind FSK frame (F1) already finds their sync words |

Every item is research-tagged (`schema/capabilities.json`, `sources: research/drone_transmitters/19_radiomaster_boxer_4in1.md`),
"-like" until a CRC verifies it, and Python first, then C++ with vectors. Bench → Python → C++ applies: K6 comes first
for anything that needs real-signal validation.

## Sources
- Oscar Liang, "RadioMaster Boxer review": https://oscarliang.com/radiomaster-boxer/
- GetFPV, Boxer listing (4-in-1 / CC2500 / ELRS): https://www.getfpv.com/radiomaster-boxer-radio-transmitter-4-in-1-multi-protocol-cc2500-elrs-2-ghz.html
- NextFPV RM 4IN1 module (FCC vs EU LBT builds, chips, 20 dBm): https://nextfpv.com/products/radiomaster-2-4ghz-rm-4in1-module
- Boxer quick start (2025-01): https://originhobbies.com/wp-content/uploads/2022/12/boxer-quick-start-en-2025-01.pdf
- DIY Multiprotocol (GPL-3, oracle only): https://github.com/pascallanger/DIY-Multiprotocol-TX-Module, in particular
  `Protocols_Details.md`, `Multiprotocol/Multiprotocol.h` (protocol enum, power tables), `_Config.h`, the chip layers
  (`CC2500_SPI.ino`, `A7105_SPI.ino`, `CYRF6936_SPI.ino`, `NRF24l01_SPI.ino`, `XN297_EMU.ino`, `NRF250K_EMU.ino`,
  `HS6200_EMU.ino`, `RF2500_EMU.ino`) and every `*_cc2500 / *_a7105 / *_cyrf6936 / *_nrf24l01 / *_ccnrf.ino`.

---
# Appendices: per-protocol PHY extracted from DIY Multiprotocol (facts only, `file:line` = that tree)


## Appendix A — CC2500 and CYRF6936

### DIY Multiprotocol TX module (MPM, pascallanger, GPL-3): on-air PHY of the CC2500 and CYRF6936 protocols

Facts and numbers only, extracted from the local source tree the MPM tree (no code copied).
CC2500 values are derived from the register values with the datasheet formulas (26 MHz crystal):
f0 = 26 MHz/2^16·FREQ; spacing = 26 MHz/2^18·(256+CHANSPC_M)·2^CHANSPC_E; rate = 26 MHz·(256+DRATE_M)·2^DRATE_E/2^28;
deviation = 26 MHz/2^17·(8+DEV_M)·2^DEV_E; f = f0 + CHANNR·spacing. Datasheet facts that are not in the MPM source
(reset defaults, CYRF DSSS rates) are marked [ds]. Numbers that I could not verify in the source are marked [?].

Common to every protocol:
- **Fine tuning:** `option` (−127..+127) is written to FSCTRL0 (≈1.59 kHz/step) on most CC2500 protocols, so the
  carrier can sit up to ±200 kHz off nominal (CC2500_SPI.ino:167-174; _Config.h:93-110).
- **CC2500 power** (Multiprotocol.h:803-827): bind −30 dBm (PATABLE 0x50), "low" −6 dBm, high +1 dBm, range-check
  −30 dBm, LBT (channel busy) −4 dBm. Low power is selectable per model (CC2500_ENABLE_LOW_POWER is on, _Config.h:143).
  Bind is always sent at −30 dBm unless a protocol overrides it. An external PA (4-in-1 modules) adds gain [?].
- **CYRF power** (Multiprotocol.h:832-843): bind −35 dBm (PA 0), low −18 dBm, high +4 dBm, range −30 dBm
  (CYRF6936_SPI.ino:149-165).
- **Enabled by default** (_Config.h:192-225): all listed CC2500/CYRF protocols except IKEA Ansluta (commented out) and
  TEST (no define). The `*_ccnrf.ino` protocols (GD00X, KF606, MJXQ, MT99XX, OMP, Q303, Q90C, SLT, UDIRC, V911S, WL91X,
  XK, XK2, Bluefly, BumbleB) can also run on the CC2500 as an nRF24/XN297 emulator through `CC2500_250K_Init`; they
  are outside this note (see the nRF24 note).
- **Telemetry and RX modes:** DSM_TELEMETRY, SPORT/HUB, HOTT_FW, HITEC_FW, DEVO_HUB, RLINK_HUB and MLINK_FW telemetry
  are enabled (_Config.h:346-378). Where it applies, the model receiver transmits back on the same band and is a second
  on-air signal.

---------------------------------------------------------------------------------------------------------------------

### 1. CC2500 (TI, 2400–2483.5 MHz, 2-FSK/GFSK/MSK/OOK, up to 500 kbit/s)

Chip-PHY summary [ds]: packet = preamble (0x55/0xAA bytes, NUM_PREAMBLE) + sync word (SYNC1:SYNC0, default **0xD391**;
in sync mode 30/32 the 16-bit word is sent twice) + optional length byte + optional address byte + payload + optional
CRC-16 (poly 0x8005, init 0xFFFF). Options: data whitening (PN9), Manchester, and FEC (rate-1/2 convolutional, K=4, with
interleaving; FEC needs fixed length). Reset carrier 2433.0 MHz (FREQ 0x5D93B1). MPM resets the chip, so a protocol
that does not write SYNC uses 0xD391. A "variable length" protocol has its first payload byte as the length.

### 1.1 Summary table

| MPM # / name (file) | Mod, rate, deviation | Sync / preamble / framing | Channel grid (MHz) | Hop set | Period / dwell | Telemetry back |
|---|---|---|---|---|---|---|
| 3 FrSkyD (FrSkyD_cc2500.ino; regs FrSkyDVX_common.ino:262-282) | GFSK 31.04 kb/s, ±31.7 kHz, RX BW 135 kHz | D391 15/16, 4 B preamble, var. len (18 B incl. len byte 0x11), ADDR byte = TX ID[3], HW CRC on | 2404.000 + n·0.29993 | 47 ch, **fixed table** n=(i·30) mod 235 (+1 at i=3,23,47) (FrSkyD:104-112) — same for every TX; D-clone uses a cloned table | 9 ms per packet, hop each 9 ms slot; 3 TX slots then 1 RX slot (36 ms cycle) (FrSkyD:128-213) | Yes: D8 RX replies in the 4th slot, ≤20 B (FrSkyD:175-186) |
| 25 FrSkyV (FrSkyV_cc2500.ino; regs FrSkyDVX:240-259) | GFSK 26.98 kb/s, ±28.6 kHz | D391 30/32 (32-bit), 4 B, var. len 15 B, HW CRC + CRC-8 (init from ID) | 2401.000 + n·0.29993, n = 5·k+6, k=0..49 → 2402.80–2476.28 | 50 ch, LCG seed·0xAA mod 0x7673 (seed in packet, not ID-based) (FrSkyV:80-86,126) | 9.006 ms, hop every packet | No |
| 15 FrSkyX (D16 v1) (FrSkyX_cc2500.ino; FrSkyDVX:286-306) | FCC/"CH_16/CH_8": GFSK 70.02 kb/s, ±57.1 kHz, BW 232 kHz | D391 30/32, 4 B, var. len 30 B (0x1D), HW CRC **off**, SW CRC-16 (poly 0x1021 table) over bytes 3.., ADDR = ID[3] | 2404.000 + n·0.29993 | 47 ch from TX ID (start ID[0]&7, step ID[1], mod 235; skip 0,0x5A,0xDC) (FrSkyDVX:125-144); chanskip 1..46 random, sent in packet | 9 ms frame: TX, then RX window (5.2 ms + 3.4 ms + 0.4 ms) (FrSkyX:146-242) | Yes, 17-B S.Port frame each frame |
| 15 FrSkyX EU_16/EU_8 (LBT) | **2-FSK 99.98 kb/s, ±69.8 kHz** (FrSkyDVX:307-326) | D391 30/32, 4 B, var. len 33 B (0x20), SW CRC | 2405.000 + n·0.29993 | as above | 9 ms; listens 0.4 ms first (LBT, −65 dBm threshold), drops to −4 dBm if busy (FrSkyX:151-173) | Yes |
| 64 FrSkyX2 (D16 v2.1) (same file, PROTO_FRSKYX2) | FCC: GFSK **76.97 kb/s** (MDMCFG3 0x84); LBT: 2-FSK 99.98 kb/s | as X v1 but **HW CRC on** (PKTCTRL0 0x05), 30 B (FrSkyDVX:517-525) | FCC 2404.0 / LBT 2405.0 + n·0.29993 | 47 ch: n = 5·((inc·i) mod 47)+offset, inc=(ID mod 46)+1, offset=ID mod 5, ID=ID[2..3]; FCC/LBT exception lists (FrSkyDVX:146-177) | 9 ms | Yes |
| 67 FrSkyL (LR12, LR12 6CH) (FrSkyL_cc2500.ino; FrSkyDVX:327-346) | **2-FSK 124.97 kb/s raw, ±47.6 kHz, no sync, infinite length**; each bit spread to 11 chips (1 = 0x712, 0 = 0x0ED) → 11.36 kb/s | chip preamble 2 B; frame = 256 B (2048 chips): 6×0xAA encoded (528 chips) + 17-B packet encoded + 3×0x55 (FrSkyL:100-138, 233-236); packet: 0x4E, ID, skip/hop, 12 ch, CRC-16 seeded with RX number | 2404.0 + n·0.29993 | 47 ch, X2 formula (FrSkyL:225) | 18 ms per frame (~16.4 ms on air), hop each frame (FrSkyL:22-23,140-211) | No |
| 55 FrSky_Rx (FrSky_Rx_cc2500.ino) | — | — | — | — | — | **Receive only:** no STX/WriteData in the file; the module never transmits in this mode |
| 21 Futaba / SFHSS (Futaba_cc2500.ino) | **2-FSK 128.14 kb/s, ±38.1 kHz** (regs :69-75) | D391 30/32 (32-bit), 4 B, **fixed 13 B**, HW CRC on, CC2400-compat bit (PKTCTRL0 0x0C) | 2400.000 + n·0.249938, n = 6·k+16 → 30 ch 2404.00–2447.49 (1.4996 MHz step) | 30 ch; next = +fhss_code+2 with wrap (:115-124); fhss_code random 0..27, sent in packet; TX ID 16 bits in packet[1..2] | 2 packets 1.625 ms apart per channel, hop every **6.8 ms** (:235-268) | No; no bind phase (RX learns ID) |
| 37 Corona COR_V1 (Corona_cc2500.ino) | **2-FSK 99.98 kb/s, ±47.6 kHz** (regs :30-37) | D391 30/32, 4 B, var. len, HW CRC on; data pkt 0x10 len, 8 ch + 4-B TX ID | 2400.000 + n·0.3999 | 3 ch from TX ID: n = 2 + ID[3−i] mod 39 + 40·i (→ 2400.8–2464.0) (:98-100) | 4.99, 4.99, 12.52 ms per ch (22.5 ms cycle) (:220-239) | No; bind ch n=0xD1 (2483.58), alternating ID/hop packets 3.7/3.4 ms, 1400 pkts (~5 s) |
| 37 Corona COR_V2 | 2-FSK 99.98 kb/s, ±50.8 kHz | as V1 | **2405.000** + n·0.3999 | 3 ch as V1 | 4.25, 4.35, 13.47 ms; after power-up 400 ID packets on n=0 (2405.0) every 6.65 ms (:163-177) | No; bind n=0xB8 (2478.58), 26.8 ms period |
| 37 Corona FD_V3 (Flydream V3) | 2-FSK 99.98 kb/s, ±50.8 kHz | as V1 | 2400.000 + n·0.3999 | 3 ch + 1 ID channel = ID[3] | 4 ms per data packet, 6 ms + 8 ms around the ID packet (:179-253) | No; bind 5 ms period, 2000 pkts |
| 39 Hitec OPT_FW / OPT_HUB / MINIMA (Hitec_cc2500.ino) | **MSK 249.94 kb/s** (regs :42-48) | **24-B preamble**, sync 30/32 = **TX ID (ID[3]:ID[2])** in data, D391 in bind (:239-241); **whitening on**, HW CRC on, var. len 27 B (bind 23 B) | 2405.600 + n·0.29993 | 21 ch, even n ≤ 140 (2405.6–2447.6) from TX ID by LCG, max 8 per third (:65-95) | 22.5 ms frame on one channel: 4 identical TX packets 2.736 ms apart, then 4.64 ms RX (:259-293) | Yes (Optima telemetry, 1 per frame) ; bind on 14 ch n=10·k (2405.6–2444.6) |
| 57 HoTT (HOTT_SYNC, HOTT_NO_SYNC) (HOTT_cc2500.ino) | **MSK 249.94 kb/s + FEC** (net 125 kb/s), whitening on (regs :74-80) | D391 30/32, 4 B, **fixed 50 B** TX, HW CRC; RX reply 22 B, sync D391 or **0x2C6E** for sync telemetry (:374-378) | 2403.012 + n·0.338013, n = 3·(k+1) → 75 ch 2404.03–2479.07 (1.014 MHz) | All 75 ch; order = Fisher-Yates shuffle seeded by one of **16 fixed seeds** (HOTT_hop_val), seed index random, seed sent in packet[0..1] (:120-157) | **10 ms**: 1.1 ms CCA listen, TX, ~4 ms RX on same channel (:325-389); LBT power drop if busy | Yes, every frame. 5-B TX ID in packet[40..44]; bind: [40..44]=0xFA, same hopping |
| 50 Redpine RED_FAST (Redpine_cc2500.ino) | **MSK 249.94 kb/s** (regs :136-172) | D391 30/32, 4 B, var. len 11 B, HW CRC | 2433.000 + n·0.27136, n = 1..255 → up to **2502.2 (out of band)** | 49 ch from TX ID (LCG, no adjacent) (:198-223) | **2 ms** per packet, hop each packet | No; bind n=0 (2433.0) fast PHY, 2000 pkts at 4 ms (8 s) |
| 50 Redpine RED_SLOW | **2-FSK 9.99 kb/s, ±38.1 kHz** | D391 30/32, 4 B, 11 B, HW CRC | 2433.000 + n·0.19995 (→ 2484.0) | same 49 | **20 ms** per packet | No |
| 108 Ares (Ares_cc2500.ino) | **2-FSK 49.99 kb/s, ±38.1 kHz** (regs :36-42) | **sync 0x5A60** 30/32, 4 B, var. len 17 B, HW CRC | 2410.000 + n·0.29993 | 60 ch **fixed table** (:46-54), same for all TXs; step 1..58 sent in packet | 6.67 ms per packet, hop every packet; each frame sent 3× (:175-228) | No; no bind phase |
| 68 Skyartec (Skyartec_cc2500.ino) | **MSK 228.5 kb/s** (regs :41-48) | sync = **ID[3]:ID[2]**, 30/32, 4 B, var. len 20 B, ADDR = ID[1], HW CRC | 2433.000 + n·0.19995, single channel n = ID[0] (2433–2484) | none (fixed channel) | 3 ms TX + 3 ms idle → one packet per 6 ms (:121-155) | No; bind: sync/ADDR/CHANNR = 0x7D (2457.99 MHz), 12 B, once per 36 ms cycle, 250 pkts |
| 74 RadioLink (Surface, Air, DumboRC, DumboRC_P) (RadioLink_cc2500.ino) | **GFSK 37.99 kb/s, ±38.1 kHz** (regs :197-201) | sync **0xABCD** (DumboRC 0xBADC) 30/32, 4 B, whitening on, HW CRC, var. len 34 B + sum checksum | 2402.000 + n·0.3999 | 16 ch n = 12·i + 3·(ID[0]&3), shuffled with ID, one slot replaced by 192+inc (→ 2402.0–2481.2); next ch = LCG pseudo & 0x0F (:72-155) | 19.9 ms; RX window after 10.5 ms (:413-467) | Yes (15-B RX reply; telemetry request flag) ; no bind phase |
| 74 RadioLink RC4G | same PHY, sync 0xABA5 | 16 B | same grid | **2 channels** picked by RSSI scan at start (one in n=0..0x5D, one in 0x63..0xBD, multiples of 3) (:102-145) | 14.46 ms, 2 pkts per channel | No |
| 69 ESky150v2 (ESky150v2_cc2500.ino) | **nRF24L01 emulation**: GFSK 250 kb/s, ±127 kHz, no HW sync (CC2500_250K_Init, CC2500_SPI.ino:176-260) | 1 B preamble 0xAA/0x55, 4-B address, plain (non-ESB) payload 40 B, CRC-16 init 0xFFFF over addr+payload (NRF250K_EMU.ino:73-91) | 2400 + n (1 MHz; CHANNR = 3n at 333.25 kHz) | 70 ch from TX ID (`calc_fh_channels`, n = 2..74, ≥5 MHz between consecutive) | 10 ms, hop every packet | No; bind n=0 (2400 MHz), address 73 73 74 63, 150-B payload with the hop table, 30 ms, 100 pkts |
| 80 E016HV2 (E016HV2_cc2500.ino) | nRF24 ESB emulation, GFSK 250 kb/s | 6×0xAA + address E7E7E7E7 + 9-bit PCF + 11-B payload + CRC-16, all written into the FIFO (:93-114) | 2400 + n MHz | **single channel** n = (ID[2]+ID[3]) mod 32 + 42 (2442–2471) | 10 ms | No; bind on n=5 (2405 MHz), 300 pkts (3 s), autobind |
| 87 IKEA Ansluta (IKEA_Ansluta_cc2500.ino, **disabled by default**) | **MSK 249.94 kb/s + FEC** (regs :60-96) | D391 30/32, 4 B, var. len 8 B, HW CRC | single channel n=0x10 → 2436.20 | none | 65.5 ms | No; pairing = command 0xFF, 30 pkts |
| 54 Scanner (Scanner_cc2500.ino) | — | — | sweeps n=0..249 at 333.25 kHz from 2400 | — | — | **Receive only (RSSI scan), never transmits** |
| 127 TEST (TEST_cc2500.ino, not enabled) | XN297L emulation on CC2500 | address "RADIO", 10-B payload | 2400/2440/2480 (CH5 selects) | none | 10 ms; power from CH6 | No |

### 1.2 Notes per CC2500 protocol (identification hooks)
- **FrSky D (3):** same 47-channel hop table for all MPM D8 TXs → a fixed hop fingerprint. TX ID ID[3],ID[2] in bytes 1–2,
  ADDR filter = ID[3]. Bind: CHANNR 0 (2404.0 MHz), ADDR 0x03, bind packets every 9 ms carrying 5 hop channels each,
  −30 dBm (FrSkyD:128-142). DCLONE uses the cloned original radio table (identical to a genuine FrSky TX).
- **FrSky X (15/64):** bind on hop[47] = CHANNR 0 (2404.0 FCC / 2405.0 LBT), ADDR 0x03, ~9 ms. v2.1 bind packets are XORed
  with 0xA7 (FrSkyX:49-72). A real FrSky RX replies in every frame (17-B S.Port frame, 2nd on-air signal on the same
  channel). Packet bytes 1–3 = TX ID; byte 4 = chanskip/hop index.
- **FrSky V (25):** bind CHANNR 0 (2401.0 MHz), 15 B, every 53.46 ms, 200 pkts (~10.7 s) (FrSkyV:141-148). 15-bit ID.
- **FrSky L (67):** a spread-spectrum-like 11-chip/bit code on top of 125 kb/s 2-FSK; it looks like a 250 kHz-wide 2-FSK
  burst ~16.4 ms long every 18 ms. Bind on CHANNR 0 (2404.0). FrSkyFormat is not set in FRSKYL_init, so it uses the FCC
  exception list unless a previous protocol left it set [?].
- **SFHSS (21):** the MDMCFG2 comment says 15/16 but the value 0x83 is 30/32 (32-bit sync sent) (Futaba:60,72).
  TX ID is a 16-bit run-limited value. Packets are 13 B fixed. Recognisable by the 1.5 MHz grid of 30 channels and the
  pair of packets 1.625 ms apart.
- **Corona (37):** the code writes `packet[0]+2` bytes to the FIFO while the length byte is packet[0] (Corona:275); the
  on-air length follows packet[0] [?]. V2 sends ID/hop packets on 2405.0 MHz for ~2.65 s after power-up.
- **Hitec (39):** DEVIATN 0x01 (MSK phase setting). Sync = TX ID, so the ID is in the sync word itself.
- **HoTT (57):** CCA/LBT before every TX (MCSM1 0x10 during listen) (HOTT:342-358). One of 16 hop orders → hop-order
  fingerprint.
- **Redpine (50):** bind always uses the fast PHY (REDPINE_RF_init(0), Redpine:104-106). FAST channels with n > 194 are above
  2483.5 MHz.

---------------------------------------------------------------------------------------------------------------------

### 2. CYRF6936 (Cypress WirelessUSB LP, 2400–2498 MHz, 1 MHz channels, channel = 2400 + ch MHz [ds])

Chip-PHY summary [ds]: chip rate 1 Mchip/s GFSK. Modes (TX_CFG bits 5:3): GFSK 1 Mb/s (0x00); **8DR** (8 bits/symbol):
250 kb/s with 32-chip codes, 125 kb/s with 64-chip; **DDR** 62.5/31.25 kb/s; **SDR** 31.25/15.625 kb/s. Packet =
preamble (count × 16-bit pattern, PREAMBLE reg; MPM uses 0x3333 ×4 or ×2) + SOP code (32 or 64 chips, FRAMING_CFG bit7
enables, bit6 = 64-chip) + optional length + data (DSSS with the 16-B DATA_CODE pair) + CRC-16 (seed CRC_SEED) + EOP.
TX_CFG bits 2:0 = PA level. In the code: TX_CFG 0x28 = 64-chip 8DR, 0x08 = 32-chip 8DR, 0x38 = 64-chip SDR,
0x3C/0x3E = 64-chip SDR. FRAMING 0xEA/0xEE = SOP 64 chip + LEN; 0xE8 = SOP 64 + LEN; 0xA4 = SOP 32 + LEN; 0x4A = no SOP.
The 64-chip PN codes are the Cypress table, transmitted LSB first (DSM.ino:7-55; CYRF6936_SPI.ino:307-331).
The CYRF manufacturing ID (6 B, unique per chip) is the TX ID for DSM/Devo/J6Pro (CYRF6936_SPI.ino:79-103).

### 2.1 Summary table

| MPM # / name (file) | Mode / rate | SOP / data code / CRC / preamble | Channels (2400+ch MHz) | Hop set | Period | Telemetry back |
|---|---|---|---|---|---|---|
| 6 DSM: DSM2_1F, DSM2_2F (DSM_cyrf6936.ino, DSM.ino) | data **8DR 64-chip (125 kb/s)**, 16 B; bind **SDR 64-chip (15.6 kb/s)** (DSM.ino:66-95) | preamble 0x3333×4 (DSM.ino:101); SOP 64-chip + LEN in data; SOP/data codes from Cypress PN table: row = ch mod 5, col = (ID0+ID1+ID2+2)&7 (DSM.ino:110-136); CRC seed = ID0:ID1 (CH2) or its complement (CH1) (DSM.ino:117-124, DSM_cyrf:682); EOP 2 | 2 ch chosen by RSSI scan in 3..74, ≥5 apart (DSM_cyrf:689-700) | 2 | CH1 then CH2 4.01 ms later, frame 22 ms (<8 ch) or 11 ms (DSM_cyrf:332-581) | Yes (DSM_TELEMETRY): RX window after CH2 on CH2's channel |
| 6 DSM: DSMX_1F, DSMX_2F, AUTO | as above | as above, DSMX row = (ch−2) mod 5; data bytes 0–1 = ID2,ID3 (DSM2 sends their complement) | 23 ch in **3..75 from the CYRF ID** (LCG 0x19660D/0x3C6EF35F, parity = ID3 bit0, ≤8/7/8 per third) (DSM.ino:146-178) | 23, CH1/CH2 alternate | 11 or 22 ms | Yes |
| 6 DSM: DSMR (surface) | **8DR 32-chip (250 kb/s)** (SetPower 0x08, DSM_cyrf:441-442) | row = (ch+2) mod 5; 4-B ID and 23 channels from a **fixed table of 22 rows**, row = rx_tx_addr[3] mod 22 (DSM_cyrf:589-629) | fixed table entries | 23 | 11 ms, one packet per frame | Yes |
| 6 DSM: DSM2_SFC | 8DR 64-chip, packet 2·(n+1) B | as DSM2 | 2 | 2 | 16.5 ms or 11 ms | Yes |
| DSM bind (all) | SDR 64-chip, SOP off, CRC off, data code = row 0 col 8 | bind packet 16 B: ~ID ×2, checksum, num ch, mode byte (0x01/0x02/0x12/0xA2/0xB2/0x23) (DSM_cyrf:85-130) | **ch 13 = 2413 MHz** (DSM_cyrf:26) | — | 10 ms, 180 pkts (1.8 s) at −35 dBm, then 4.2 s listening for the RX's 10-B bind reply (data code 98 88 1B E4 30 79 03 84) | Yes (bind reply) |
| 70 DSM_Rx (DSM_RX, CLONE, ERASE) (DSM_Rx_cyrf6936.ino) | receives DSM | — | scans odd channels | — | — | **Transmits only during bind:** a 10-B bind response like a real RX (:313-316); otherwise receive only |
| 7 Devo (8/10/12/6/7 ch) (Devo_cyrf6936.ino) | **8DR 32-chip (250 kb/s)** (TX_CFG 0x08, :335) | SOP 32-chip + LEN (FRAMING 0xA4); SOP = one of 10 Devo/J6Pro codes, index = ((ID0<<2)+ID1+ID2) mod 10; CRC seed = c·0x0101, c = ID0+(ID1>>6)+ID2 (:320-331); payload scrambled with the ID; preamble = chip default [?] | 3 ch by RSSI in 4..79, ≥4 apart (:362-367) | 3 | 2.4 ms per packet, 4 packets per channel → hop every 9.6 ms (:421-531) | Yes: 1.3 ms RX window in 3 of 4 slots (:469-475) |
| Devo bind | same PHY, CRC seed 0, SOP code 0 (:573-578) | bind pkt alternates with data | hop channels | — | 5000 pkts (~12 s) | — |
| 22 J6Pro (J6Pro_cyrf6936.ino) | 8DR 64-chip (SetPower 0x28) | preamble 0x3333×2; SOP 64 + LEN (0xEE); bind SOP = code 19, CRC 0; data SOP/CRC from ID | bind TX on ch **0x52 (2482)**, listen on 0x53, 0x54 (:141-181); data 3 ch by RSSI 8..76 | 3 (+1 repeat) | 4 packets 3.55 ms apart + 13.9 ms → 24.55 ms (:200-225) | During bind only |
| 30 WK2x01: WK2801, WK2401, W6_5_1, W6_6_1, W6_HEL, W6_HEL_I (WK2x01_cyrf6936.ino) | 8DR 64-chip (0x28) | SOP 64 + LEN (0xEE), fixed WK SOP code (:35); SW CRC with init per sub-protocol; ID ID[2] in packet[12] | 3 ch by RSSI 4..79 | 3 | 2.8 ms per packet, hop every 4 packets (11.2 ms) (:440-465) | No |
| 40 WFLY (WFLY_cyrf6936.ino) | **8DR 32-chip (250 kb/s)** (:49) | SOP 64 + LEN (0xE8), bind/data SOP tables; bind CRC seed 0 | hop = ch, ch+0x1E, ch+0x2D (ch = 0x0A..0x17 random) + table ch 0x0C+3·(ID1&3) (:255-268) | 4 | 4 packets: 1.393/1.330/1.555/1.093 ms (5.37 ms cycle) (:144-157) | Bind only: ch 9, 2.5 ms, 1500 pkts |
| 43 TRAXXAS TQ2 (TRAXXAS_cyrf6936.ino) | 8DR 32-chip (0x08) | bind SOP code 0, CRC seed 0x5A5A, ch 0x2B (2443); check ch 0x22 SOP 9 CRC 0xA5A5; data SOP = code (ID-derived) mod 20 | **1 data channel** chosen by RSSI in 0x02..0x21 (:329) | 1 | 10 ms, RX window each frame (:158-271) | Yes |
| 43 TRAXXAS TQ1 | 8DR 32-chip | TQ1_FORCE_ID is **defined** (:22): fixed ID, CRC 0x3F1B, SOP code 6 (:77-81), data ch 0x0B [?] | bind 0x04; check 0x34 | 1 + check ch | 7.1 + 12.8 ms (:286-298) | No [?] |
| 78 MLINK (MLINK_cyrf6936.ino) | **SDR 64-chip (15.6 kb/s)** (TX_CFG 0x3C/0x3E, :45) | **no SOP** (FRAMING 0x00), HW CRC off, SW CRC-8 init = ID[3]; preamble 0x3333×4; bind data code fixed (:576) | odd ch 3..79 (39 ch) | 78-entry table = two ID-seeded shuffles of the 39 odd channels (:536-553) | ~4.5–4.6 ms per hop (:416-456) | Yes (FW telemetry) ; bind ch 1, 696 pkts (~20 s) |
| 89 Losi (Losi_cyrf6936.ino, DSM-family) | SDR 64-chip (0x38) | preamble 0x3333×4, no SOP (0x4A), no CRC; data code from DSM table (row ch mod 5, col ID sum mod 8) (:130-158) | **1 odd channel** by RSSI 7..0x4F (:170) | 1 | 8.763 ms (bind 19.738 ms) | No |
| 98 Kyosho3 (Kyosho3_cyrf6936.ino) | 8DR 64-chip (0x28) | SOP 32 + LEN (0xA4), CRC off, data inverted (TX_OVERRIDE 0x05); preamble 0x3333×4; 9-B data, 4-B bind | **1 even channel** by RSSI 4..0x50; bind ch 4 (2404) (:96-110) | 1 | 6.96 / 9.05 ms (:73-80) | No; bind 8217 pkts at 2.43 ms |
| 94 Scorpio (Scorpio_cyrf6936.ino) | 8DR 64-chip (0x28) | SOP 64 + LEN (0xE8); CRC seed 0x0001 bind, then ID-derived | 3 ch from ID (`calc_fh_channels`, 2..74) | 3 | 3 packets 2.58 ms apart, 12 ms cycle (:22-65) | No; bind on hop[0], 1000 pkts at 12 ms |
| 45 E01X: E012, E015, E016H (E01X_cyrf6936.ino) | **HS6200 emulation**: CYRF in GFSK 1 Mb/s mode (CYRF_GFSK1M_Init: SOP off, HW CRC off, 1×0xAAAA preamble) (CYRF6936_SPI.ino:348-386) | HS6200 (nRF24-like ESB): 5-B address + 2 guard bytes (=addr[0]) + 9-bit PCF (len, PID, no_ack=1) + payload XOR fixed 15-B scramble table + CRC-16 (init 0xFFFF over address) (HS6200_EMU.ino:28-110) | E012: 4 ch 0x10+LFSR mod 0x32 (2416–2465) from ID, bind ch 0x3C (2460), bind addr 55 42 9C 8F C9; E015: single ch 0x2D (2445), bind addr 62 54 79 38 53 | 4 / 1 | E012 4.525 ms, E015 9 ms | No; 500 bind pkts |
| 81 E010R5 (E010R5_cyrf6936.ino) | **RF2500 emulation** in GFSK 1 Mb/s | 2× preamble, 4-B address **0E 54 96 EE** (bind and data), 0xC3C3, then 14-B payload + CRC-16 each bit coded as 4 chips (1→1100, 0→0011) → 250 kb/s net; not scrambled (RF2500_EMU.ino:23-114; E010R5:95-96) | hop[0..1] from a small table (0x30–0x41), hop[2..3] = +0x10; bind 0x30+8k | 4 | 5 packets/channel: 1.183 ms × 4 + 3.4 ms (≈8.1 ms per hop) (:62-84) | No |
| 83 E129 (E129, C186) (E129_cyrf6936.ino) | RF2500 emulation, **scrambled** (19-B XOR table, CRC xorout 0xAEE4/0xE7C5) | 4-B address = TX ID; bind address E2 32 E0 C8; payload 16 B (E129) / 19 B (C186) | 4 ch from ID (`calc_fh_channels`, 2..74), bind ch 0x2D (2445) | 4 | 1.26 ms per packet [?] (:112) | No |

### 2.2 Notes per CYRF protocol
- **DSM identification:** the SOP code and data code pair are a function of the RF channel and of the CYRF ID, and the CRC
  seed is ID0:ID1 (complemented on CH1). A decoder that tries the 5×8 PN table and both seeds identifies any DSM TX;
  the seed reveals 2 bytes of the CYRF ID and bytes 0–1 of each data packet reveal ID2:ID3 (DSMX) or their complement
  (DSM2/DSMR). MPM forces sop_col ≠ 0 (OrangeRX fix) except DSMR and clones (DSM_cyrf:671-679).
- **DSM telemetry:** with DSM_TELEMETRY (default) MPM opens an RX window after the CH2 packet; Spektrum telemetry RXs answer
  there, on the CH2 channel (DSM_cyrf:490-556). DSMR answers after its single packet.
- **Devo/J6Pro/WK/Traxxas** reuse the 20-entry Devo/J6Pro SOP table (CYRF6936_SPI.ino:307-331).
- **GFSK-1M emulations (E01X, E010R5, E129):** the CYRF sends bytes LSB first, so MPM bit-reverses every byte
  (HS6200_EMU.ino:104-106, RF2500_EMU.ino:106-108); the on-air bit order is that of the emulated chip. HS6200 = the
  nRF24-compatible "HS6200" toy chip (1 Mb/s GFSK, scrambled ESB with 2 guard bytes); RF2500 = a 1 Mb/s GFSK chip whose
  4-chips-per-bit coding gives 250 kb/s net with a 4-byte address and preamble 0xAAAA ×2 [chip identity per MPM naming].
- Power for the GFSK-1M emulations follows CYRF_SetPower (bind −35 dBm, high +4 dBm).

### 2.3 Modes that do not transmit
- **FrSky_Rx (55, CC2500)** and **Scanner (54, CC2500):** receive only (no STX or WriteData in either file).
- **DSM_Rx (70, CYRF):** receive only, except the 10-B bind reply during bind (DSM_Rx_cyrf6936.ino:313-316).
- Trainer/"RX" modes forward data to the radio over serial, not over the air.


## Appendix B — A7105, FrSky R9 (SX1276) and module behaviour

### DIY Multiprotocol TX module (MPM): A7105 protocols, FrSky R9 (SX1276) and general behaviour, as seen on air

Source: pascallanger DIY-Multiprotocol-TX-Module (GPL-3), copy of the MPM tree. This note records only facts and numbers; no code is copied.
`[?]` marks a value that is not stated in the MPM source. These values come from A7105/SX1276 datasheet knowledge or from computation, and need bench verification.
References are `file:line`.

---

### 1. A7105 PHY (common to all A7105 protocols)

### 1.1 Frequency synthesis
- **Base LO.** Register 0x11 (BIP) is 0x4B = 75, and 75 × 32 MHz = **2400 MHz**. 0x4A is 2368 MHz, used only for negative tuning (A7105_SPI.ino:238-252).
  BFP is the fractional part: f = 32 MHz × (BIP + BFP/2^16). One BFP LSB is about 488.3 Hz.
- **Default BFP.** Registers 0x12/0x13 are 0x00/0x02, so BFP = 2 and the carrier sits about +0.98 kHz above the nominal channel (register tables, A7105_SPI.ino:280-355). Joysway uses 0x13 = 0x03, about +1.46 kHz.
- **Channel step.** Register 0x10 (PLL II) is 0x9E in every table (Hubsan leaves it at the reset value 0x9E, A7105_SPI.ino:104). That gives DBL=1 and CHR=15, so the step is 32 MHz / (4 × 16) = **500 kHz** [? bit decode from the datasheet; it agrees with the code comment "0x4b = 2400 MHz" and with known FlySky channel maps].
  The channel is written to register 0x0F before each TX strobe (A7105_SPI.ino:37).
  **f_TX = 2400.0 + 0.5 × ch MHz** (+ about 1 kHz). Usable ch 0–167 covers 2400–2483.5 MHz.
- **TX vs RX.** The TX carrier is the LO. In RX the chip adds the IF offset itself (bit AIF in register 0x01) [?].
- **Fine tune (option, A7105_AdjustLOBaseFreq, A7105_SPI.ino:174-257).**
  - It is enabled only by compile flags: `USE_A7105_CH15_TUNING` (CH15 maps −100..+100 % to −300..+300), or `FORCE_<PROTO>_TUNING` set to a value in −300..+300 (_Config.h:116-128). All of these are off by default.
  - BFP = 2·(offset+1), so the step is about **0.98 kHz per unit**, a range of about **±293 kHz**.
  - For a monitor, an MPM A7105 carrier can sit up to ±0.3 MHz off grid (plus crystal error), though it is normally within a few kHz.
- **VCO band calibration** happens at channels 0 and 0xA0 during init (A7105_SPI.ino:476-486). This takes a few ms with no TX.

### 1.2 Modulation, rate, deviation
- **Modulation.** A7105 2-FSK/GFSK.
  - TX I register 0x14 = 0x16 in all tables except Joysway (0x56; bit 6 = TX data invert? [?]) and Hubsan (not written, reset value).
  - Whether the Gaussian filter is on is not stated in the source [?].
- **Deviation.** TX II register 0x15 = 0x2B gives FD = 11. With FDP = 6 (from 0x14), the datasheet formula F_dev = F_pfd·127·2^FDP·(FD+1)/2^24 gives about **±186 kHz** [? formula from the datasheet]. This is the same for all protocols (Hubsan 0x14 is the reset value [?]).
- **Data rate.** Register 0x0E (SDR): rate = 500 kb/s / (SDR+1) [? datasheet formula, F_sys 16 MHz/32]. The per-protocol SDR values are in the table below.
- **Clock.** Register 0x0D = 0x05 (Joysway 0xF5).

### 1.3 Frame format (A7105 FIFO mode)
- Register 0x1F (CODE I) holds PML[1:0] (preamble length), IDL (ID length), CRCS (CRC on), FECS (FEC on) and WHTS (whitening) [? bit map from the datasheet].
  - **0x07**: 4-byte preamble, 4-byte ID, no CRC, no FEC.
  - **0x0F**: as 0x07, plus CRC-16.
  - **0x1F**: as 0x0F, plus FEC (Hamming (7,4) [?]), which costs ×7/4 on payload+CRC.
  - The whitening bit is never set in any table, so **no protocol uses whitening**. Register 0x21 (whitening seed) is irrelevant.
- **On-air frame:** preamble 4 B (0xAA/0x55 pattern [?]) + **ID code 4 B** (register 0x06, sent MSB byte first as written, A7105_SPI.ino:109-118) + fixed-length payload + CRC-16 (CCITT [?]) if CRCS is set.
- **Payload length** is fixed by FIFO end pointer register 0x03 (FEP), so length = FEP+1. If the code writes fewer bytes than FEP+1, the chip still sends FEP+1 bytes [? A7105 FIFO behaviour]. This matters for Height bind and Pelikan Pro (see the table).
- **Re-send without rewriting:** `A7105_Strobe(TX)` re-sends the FIFO content. This is used for repeats by Height, Kyosho Hype bind and Pelikan Lite.

### 1.4 Power (Multiprotocol.h:771-785, A7105_SPI.ino:148-164)
- Register 0x28 holds PAC/TBG. The power levels below are the chip output; the module's external PA (about +16 dBm per code comments) is not included.

| Mode | Level | Chip output |
|---|---|---|
| Bind | POWER_0 | −23 dBm |
| Normal ("high") | POWER_7 | +1 dBm |
| Low power (A7105_ENABLE_LOW_POWER is on by default, _Config.h:141) | POWER_3 | −11 dBm |
| Range check | POWER_0 | −23 dBm |

- **Bind power is 24 dB below normal**, so bind packets are much weaker on air.

---

### 2. Per-protocol table (A7105)

**Common to every row:** the ID is 4 bytes and the TX frequency is 2400 + 0.5·ch MHz.

**Abbreviations:** "MPID" means MProtocol_id = module global ID + RX_num (Multiprotocol.ino:1192). `calc_fh` is the shared hop generator described in the note below the table.

**Packet length:** the value given is the on-air payload, i.e. FEP+1. Air time is an estimate [?].

| Proto (MPM #) | File | Rate | CODE_I | Payload | ID code (sync) | Hop set | Period / dwell | Bind on air | Telemetry (RX transmits?) |
|---|---|---|---|---|---|---|---|---|---|
| **FlySky 1** sub Flysky/V9X9/V6X6/V912 | FlySky_a7105.ino | 500 kb/s (0x0E=0x00) | 0x0F CRC | 21 B (FlySky_a7105.ino:156); about 0.5 ms [?] | 0x5475C52A fixed for all TX (A7105_SPI.ino:409) | 16 ch from a fixed 8×4-nibble table chosen by TXID byte 3 (low nibble selects row/order, high nibble is an offset 0..9). Values 10..80 / 90..160 minus offset, i.e. about ch 1–160 = 2400.5–2480 MHz (FlySky_a7105.ino:178-230) | **1510 µs**, a new channel every packet (FlySky_a7105.ino:236) | ch 0x01 = 2400.5 MHz, packet[0]=0xAA, 2500 packets ≈ 3.8 s (FlySky_a7105.ino:22,140,156) | none, TX only |
| FlySky sub **CX20** (4) | same | **250 kb/s** (0x0E→0x01) | **0x1F FEC+CRC** (A7105_SPI.ino:433-438) | 21 B | 0x5475C52A | same table; 0x0A→0x41, 0xA0→0x37/0x2D/0x29 | **3984 µs** | same | none |
| **Hubsan 2** H107 / H301 / H501 | Hubsan_a7105.ino | 100 kb/s (0x0E=0x04) [?] | 0x07 (no CRC) in bind, **0x0F** in data (Hubsan_a7105.ino:337,366,466) | 16 B; last byte = 256 − sum(0..14) (:90-96); about 2.1 ms [?] | Bind: 0x55201041 "normal" / 0xAA201041 "plus", alternating every 20 attempts (:304-311, A7105_SPI.ino:358-359). Data: session ID = MPID, after the handshake (:355) | **Single fixed channel** = one of {0x14,0x1E,…,0x82} = 2410, 2415 … 2465 MHz (12 options, MPID mod 12) (:451-454). H107 normal-ID: every 5th packet on ch+0x23 (+17.5 MHz) (:390-391) | 10 ms frame: TX, then 7 × 1 ms RX listen (:399,438-440) | Same channel; handshake states 1,2,…,9; TX packet every 7.5 ms with RX replies in between (:302-372). H107 is **autobind** on every power-up (:457) | **yes**: the quad answers in the bind handshake; telemetry 0xE0/0xE1 (battery) from H107D+/H501 (:277-285) |
| **AFHDS 2A 28** (PWM/PPM×IBUS/SBUS, Gyro off/on/rev) | AFHDS2A_a7105.ino | 500 kb/s | **0x1F FEC+CRC** | **38 B** TX (:19); RX telemetry 37 B; about 1.25 ms [?] | 0x5475C52A for all (bind and data) | **16 ch** from MPID LCG (×0x19660D + 0x3C6EF35F); 4 sub-bands of 41 (band order from TXID[3]); ch 1..164 = 2400.5–2482 MHz, min spacing 5 ch (2.5 MHz) (:42-70) | **3850 µs**: TX, then RX (:482). Hop every packet, sequence of 16 | Ch **0x0D (2406.5) / 0x8C (2470.0)** alternating; type 0xBB (phase 1), 0xBC (phases 2-4); 3850 µs; ends when the RX answers 0xBC (:149-181,323) | **yes**: the RX sends 37 B telemetry (0xAA sensors, 0xAC extended) on the same channel after each TX packet (:442-466) |
| **AFHDS2A_RX 56** | AFHDS2A_Rx_a7105.ino | 500 kb/s | 0x1F | MPM **is the receiver**: TX 37 B only during bind (:161) | 0x5475C52A | listens on the 16 learned channels | — | Replies 0xBC on 0x0D/0x8C, about 20 packets (:150-170) | MPM transmits only during bind |
| **Bugs 41** (MJX Bugs 3/6/8) | Bugs_a7105.ino | 250 kb/s (0x01) | 0x0F CRC | **22 B** TX (FIFO 21, :175,317); RX reply 16 B (FIFO 15); about 1.0 ms [?] | Bind: **0xAC59A453**. Data: derived from the RX's 16-bit rxid (table algorithm, :127-152) | **Fixed tables** (same for every MPM). Bind: 0x1D,0x3B,…,0x63; data: 0x4B,0x19,…,0x27; 16 ch each, ch 0x0A–0x63 = 2405–2449.5 MHz (:270-273). **2 packets per channel** (:299-308) | **6.1 ms** (TX 2 ms, RX on ch−2, i.e. −1 MHz) (:310-313,347,406) | Bind table + bind ID; also **fixed TX-ID bytes 0x76 0x71 0x94** in every packet (:217-219). Payload byte 0 = XOR(0x6D, bytes 1..21) | **yes**: the quad replies with 16 B on hop-channel − 2 every frame |
| **Height 53** 5CH / 8CH | Height_a7105.ino | 250 kb/s (0x01) | 0x1F FEC+CRC | 8 B (5CH); 11 B (8CH, FIFO 0x0A) (A7105_SPI.ino:441-442); about 0.8 / 1.0 ms [?] | **0x25A53C45** fixed (A7105_SPI.ino:383) | 2 ch: c0 = 4·(rand 0..15 + 2) = ch 8..68; c1 = c0+80 (:85-86) | Burst every **1.5 ms**: c0,c0,c1,c1,… (FIFO re-strobe). New data every 30 ms (:61-78) | ch **0x18 = 2412 MHz**, payload {0x1B, id2, id3} (on air padded to FEP+1 [?]) every **22.7 ms**, 220 packets ≈ 5 s (:23-24,49-57) | none |
| **Pelikan 60** Pro | Pelikan_a7105.ino | 250 kb/s (0x01) | **0x07 no CRC** (8-bit sum bytes) | Data 15 B written but FIFO set to 0x28, so **41 B** on air [?] (:139,188). Bind 10 B written / FIFO 0x10 = 17 B | **0x06230623** fixed (A7105_SPI.ino:391) | **29 ch** from TXID byte 1 (+RX_num); arithmetic progression mod 62, ≤ ch 70 (2435 MHz) (:349-375) | **7.98 ms**; 5 packets per channel = 39.9 ms dwell (:30,132) | ch **0x3C = 2430 MHz**, 400 packets ≈ 3.2 s (:27-28,600) | none |
| Pelikan **Lite** (1) | same | 250 kb/s | 0x07 | 17 B (FIFO 0x10) | 0x06230623 in bind; **MPID** after bind (:190,544-546) | 29 ch, **one fixed table** (0x1E–0x5C = 2415–2446 MHz) (:498-501) | Each packet sent **3×** at 942 µs spacing, every **18 ms**; new channel each packet (:201-213) | ch 0x3C, 400 × 18 ms ≈ 7.2 s | none |
| Pelikan **SCX24** (2) (Axial/HPI/Panda) | same | **125 kb/s** (0x0E=0x03) [?] (:589); VCO band 0x0A | 0x07 | **14 B** (FIFO 0x0D) | 0x06230623 | 29 ch, ≤ ch 90 (2445 MHz), shuffled (:397-479) | **15.069 ms**, 3 packets per channel = 45.2 ms dwell (:32,94-99) | ch 0x3C, about 6 s | none |
| **Kyosho 73** FHSS (Mini-Z KT-531P; Syncro) | Kyosho_a7105.ino | 500 kb/s | 0x1F FEC+CRC | **38 B** (FIFO 0x25; 37 written) | 0x5475C52A | **32 ch** from MPID via `calc_fh` → ch 2..74 = **2401–2437 MHz** in MPM; original TXs use up to about 0x94 (2474 MHz) (:183,190) | **3852 µs**, new channel each packet (:224) | ch 0x0D / 0x8C alternating (same as AFHDS2A), header 0xBC, sends the 32-ch table in two halves; byte 27 = 5 (FHSS) / 7 (Syncro); 2500 packets ≈ 9.6 s (:38-57) | none (TX only in MPM) |
| Kyosho **Hype** (1) (ST6DF/HK6S) | same | 250 kb/s (0x01) | 0x1F | Data **6 B** (FIFO 0x05); bind 17 B | Bind: **0xAF00FF00**. Data: MPID with byte 3 = 0xAF − (id1 & 0xF), byte 1 = 0xFF − id3 (:200-217) | **15 ch** via `calc_fh` (ch 2..74) | **931 µs**, new channel each packet (:131) | ch **0x01** (2400.5 MHz), packet re-strobed every 1421 µs, about 3.6 s (:96-116) | none |
| **WFLY2 79** (RF20x receivers) | WFLY2_a7105.ino | 500 kb/s | 0x0F CRC | **32 B** both ways; about 0.67 ms [?] | Bind: **0x50FFFFFE**. Data: **0x50xxxxxx** (MPID low 24 bits) (:321-328) | 64 ch: A7105 ch = 2·rf + 0x10, rf 0..63, i.e. **2408–2471 MHz step 1 MHz**. Pseudo-random 16-bit LFSR (poly XOR 0x8A87) XOR TXID[3]; next channel ≥ 10 apart or upper half toggled (:74-95,286) | **3.6 ms** (TX, then RX) (:205-308) | Hops rf = 8,10,…,0x36 (ch 32..124 = 2416–2462 MHz) cyclically; header 0x0F; up to 2777 frames ≈ 10 s, or until the RX answers (:23,50-69) | **yes**: the RX sends a 32 B telemetry/bind reply in the RX slot |
| **Joysway 84** | Joysway_a7105.ino | 500 kb/s | 0x0F CRC | 16 B (8-bit sum in byte 15) | **MPID with top byte 0xF8** (:103-104). Every 254 packets one packet uses **0x5475C52A** on ch 0x0A (2405 MHz) (:27-37) | Alternates ch **0x30 (2424 MHz)** with a cycling ch 0x30..0x44 (2424–2434 MHz) | **6 ms** (:96) | none (BIND_DONE at init) | none |

**Hop generator `calc_fh` (Multiprotocol.ino:1916-1957).** It is an LCG seeded with MPID. It produces channels 2..74, never repeats a channel, keeps consecutive channels at least 5 apart, and spreads them evenly over the thirds 2-26, 27-50 and 51-74. It is used by Kyosho FHSS and Hype.

**Identifying fields in payload**
- **AFHDS2A:** bytes 1-4 TXID, 5-8 RXID. Type byte 0x58 = sticks, 0xAA = settings (every 1313 packets ≈ 5 s), 0x56 = failsafe (:183-293, 426-441). Byte 34 high nibble and byte 36 carry the next hop index.
- **FlySky:** bytes 1-4 TXID, byte-reversed.
- **Kyosho FHSS:** bytes 1-4 TXID, 5-8 = 0xFF.
- **Hubsan:** bytes 11-14 = 0xDB042679 (fixed in H107 normal); 0x40 packet carries the vTX channel.
- **Bugs:** fixed 76 71 94.
- **Height:** bytes 1-2 = TXID[2..3].
- **Pelikan:** TXID bytes plus hop index and counter.
- **WFLY2:** byte 3 = TXID[3], byte 4 = TXID[2] & 3.
- **Joysway:** bytes 1-4 TXID.
- **R9:** bytes 0-2 TXID, byte 5 RX_num.

**Hubsan side note.** The H107D 0x40 packet sets the **quad's 5.8 GHz analog video channel** (5645–5900 MHz, option = vTX freq) (Hubsan_a7105.ino:144-152). A 2.4 GHz Hubsan link may therefore have a companion 5.8 GHz FM-video carrier.

---

### 3. FrSky R9 (SX1276, MPM #65) — FrSkyR9_sx1276.ino

### Modem settings
- **LoRa, SF6, BW 500 kHz, CR 4/5, implicit header** (:200-203; SX1276_SPI.ino:145-160).
- **Preamble:** 9 symbols (+4.25 auto) (:204).
- **Payload CRC:** off. The FrSky CRC-16 is inside the payload (:97-102). EU uses CRC-8 poly 0x07, init 0xFF (:105-121).
- **Sync word:** not written, so it stays at the reset default 0x12 [?]. IQ is not inverted.
- **Symbol time:** 128 µs.

### Payload and air time
- **Payload 26 B** (FCC/Flex). Layout: TXID 3 B, hop index, chanskip, RX_num, channels, S.Port, CRC-16. Air time ≈ 1.70 ms preamble + 48 symbols ≈ **7.8 ms** [? computed].
- **EU payload 14 B**, ≈ 5.3 ms [?].

### Frequency plan
f = num·256 · 32 MHz / 2^19, i.e. **15.625 kHz per num unit** (:17-65).

| Sub (MPM sub #) | Base | Step | Slots | Band |
|---|---|---|---|---|
| R9_915 / _8CH (0/2) Flex 915 | 915.000 MHz (0xE4C0) | 0.5 MHz | 29 per cycle: idx 0..26, then slots 27/28 = chanskip and chanskip+1 | **915.0–928.0 MHz** |
| R9_868 / _8CH (1/3) Flex 868 | 860.000 MHz (0xD700) | 0.5 MHz | 29 (same scheme) | **860.0–873.0 MHz**; bind uses the 915 table (:25) |
| R9_FCC / _8CH (4/6) | 904.000 MHz (0xE200) | 0.5 MHz | 43 | **904.0–925.0 MHz** |
| R9_EU / _8CH (5/7) | 863.250 MHz (0xD7D0) | 0.25 MHz | 19 | **863.25–867.75 MHz**; channel data not implemented ("TODO", :137) |

### Hopping
- idx += chanskip (mod N), where chanskip = 1 + random % 24 is chosen per session (:21,175).
- Packet index and chanskip are sent in clear (bytes 3-4).

### Timing (:229-316)
- Frame **20 ms** (50 Hz): retune and settle 460 µs, TX, 11.14 ms, then RX window 7.4 ms (+1 ms).
- Without TELEMETRY the frame is TX every 20 ms.

### Telemetry
- **The receiver transmits** a 13 B LoRa packet in the RX window on the same frequency (:263-300).

### Bind
- Same PHY. Byte 6 bit 0 = bind; flags 0x20 (868), 0x40 (telemetry off), 0x80 (ch 9-16) (:85-94).

### Power
- PA_BOOST, PaDac off: P = 2 + option dBm, option 0..15 gives **2–17 dBm** (:209-214, 238-242).
- The Jumper T18 internal module is fixed at 2 dBm.

---

### 4. General module behaviour shaping emissions (Multiprotocol.ino)

### Identity
- The module **global ID** (MProtocol_id_master) is random, stored in EEPROM, and on STM32 resettable from the STM32 UUID via CONFIG (Multiprotocol.ino:562,1874-; Multi_Config.ino:53-69).
- **MPID = global ID + RX_num** (:1192). So every RX_num (0..63, serial frame byte 2 low nibble + byte 26 bits 4-5, :1454-1456) gives a **different TX ID, hop set and ID code** on the same module.
- Protocols with fixed IDs ignore this:
  - FlySky / AFHDS2A / Kyosho ID code 0x5475C52A;
  - Height 0x25A53C45;
  - Pelikan 0x06230623;
  - Bugs fixed bytes 76 71 94.

### Power flags (serial frame)
- Byte 1 bit 5 = **range check**: A7105 −23 dBm, i.e. 24 dB down.
- Byte 2 bit 7 = **low power**: −11 dBm, 12 dB down (:1316-1327).
- Bind always uses the lowest A7105 level.

### Option byte (serial byte 3)
| Protocol | Meaning |
|---|---|
| AFHDS2A | Servo refresh rate 50..400 Hz, sent in the settings packet only; does **not** change the RF period |
| Hubsan | vTX channel |
| WFLY2 | PPM/WBUS |
| R9 | RF power |

- Option is not used for A7105 tuning; that is a compile-time setting (section 1.1).

### Bind
- Starts from the bind flag (serial byte 1 bit 7), the module button, autobind (byte 1 bit 6), or bind-on-channel (CH16 by default, throttle low) (:883-890, 1444-1462).
- Duration is per protocol: see the table (about 3–10 s, or until the RX answers).
- **Autobind:** Hubsan H107 always binds at start.

### Protocol / model switch (`protocol_init`, :1141-1215)
- Every chip is reset (`modules_reset`), followed by a 100 ms pause with no RF (:1629-1646).
- Then the new protocol's init runs (A7105 calibration, a few ms of no TX), and the first packet follows.
- So a model switch produces a gap of more than 100 ms, then a new ID / hop set.

### Failsafe
- Sent only by protocols that support it (AFHDS2A, WFLY2, R9; _Config.h:315).
- Failsafe values come from the radio or from a 5 s button press in PPM mode (:905-921).
- On air they appear as special packets:
  - AFHDS2A type 0x56, at most once per 1569 packets after a change;
  - WFLY2 header 0x01, 2 packets;
  - R9 failsafe flag byte.

### PPM mode vs serial mode
- Same RF. In PPM mode the protocol comes from the rotary switch / bank table (:566-650). Power and autobind come from that table.

### Telemetry.ino
- This is **serial telemetry to the radio only** (no RF).

---

### 5. Special / non-RF protocol numbers

| # | Name | RF? |
|---|---|---|
| 0 | PROTOLIST | **No RF**: serial export of the protocol list (Multi_Protos.ino:566-) |
| 86 | CONFIG | **No RF** (rfSwitch 0): writes the global ID / CYRF CID to EEPROM (Multi_Config.ino) |
| 27 | OpenLRS | **No RF from MPM**: number reserved for OpenLRSng modules that reuse the Multi serial protocol (Protocols_Details.md:2664-2667). An OpenLRSng module emits its own RFM22B FSK at 433/868/915 MHz — out of scope here |
| 88 | WILLIFM | **No RF from MPM** (no code in the tree): external 27/35/40/41/72 MHz FM-PPM module project (Multiprotocol.h:118) |
| 126 | NanoRF | nRF24L01, **1 Mb/s GFSK**, fixed ch 40 = 2440 MHz, address "Nano1", 7 B payload, every 40 ms (NanoRF_nrf24l01.ino:20-23,49-50; NRF24L01_SPI.ino:39). Not enabled in _Config.h by default |
| 127 | TEST | Intended as XN297L-style 250 kb/s test packets on CC2500 at hop ch 0/40/80, period 10 ms, address "RADIO", 10 B, power from CH6 (TEST_cc2500.ino). Its XN297L_* helper functions are missing from this tree and it is not enabled in _Config.h, so treat it as **not built** [?] |

---

### 6. Monitoring cues (derived)

### 2.4 GHz A7105 family
- Common traits: 0.5 MHz grid (+about 1 kHz), about ±186 kHz FSK deviation [?], 4-byte preamble plus a 4-byte ID word.
- Fixed public ID words make detection easy:

| ID word | Protocols |
|---|---|
| 0x5475C52A | FlySky, AFHDS2A, Kyosho FHSS, Joysway beacon |
| 0x25A53C45 | Height |
| 0x06230623 | Pelikan |
| 0xAC59A453 | Bugs bind |
| 0x55201041 / 0xAA201041 | Hubsan bind |
| 0xAF00FF00 | Hype bind |
| 0x50FFFFFE | WFLY2 bind |

- Packet period and rate separate the families:

| Rate | Period | Protocol |
|---|---|---|
| 500 k | 1.51 ms | FlySky |
| 500 k | 3.85 ms | AFHDS2A / Kyosho |
| 500 k | 3.6 ms | WFLY2 |
| 500 k | 6 ms | Joysway |
| 250 k | 6.1 ms | Bugs |
| 250 k | 1.5 ms pairs | Height |
| 250 k | 0.93 ms | Hype |
| 250 k | 7.98 / 18 ms | Pelikan |
| 125 k | 15.07 ms | SCX24 |
| 100 k | 10 ms, single channel | Hubsan |

- **Two-way links** (a burst from the far end follows each TX): AFHDS2A, Hubsan, Bugs (−1 MHz), WFLY2.

### 868/915 MHz
- R9 LoRa SF6/500 kHz, 20 ms frames, 0.5 MHz grid (EU 0.25 MHz), with a second LoRa burst from the RX about 11 ms after each TX.


## Appendix C — nRF24 protocols A–K (+ CC2500 nRF emulation)

### DIY Multiprotocol (MPM) nRF24-family protocols A–K: on-air facts

Source: the local copy of pascallanger DIY-Multiprotocol-TX-Module (GPL-3) in the MPM tree. This file records facts and numbers only. No code is copied.
`file:line` refers to that copy. `[?]` marks a number that is unverified or inferred, or a value that comes from datasheets rather than the source.

### 1. Chip layers

### 1.1 Native nRF24L01(+) (`NRF24l01_SPI.ino`, `iface_nrf24l01.h`)
- **Default init** (`NRF24l01_SPI.ino:27-44`): auto-ack off (EN_AA=0), pipe 0 only, 5-byte address, no retransmit, 1 Mb/s, DYNPD=0, FEATURE=0x01 (EN_DYN_ACK). `SetTxRxMode(TX_EN)` sets CONFIG EN_CRC|CRCO, which gives a **2-byte CRC** (`:199-205`). A protocol changes these only where the tables below say so.
- **Data rates:** 250 kb/s, 1 Mb/s or 2 Mb/s (enum `iface_nrf24l01.h:85-88`; `SetBitrate` `:140-151`). The modulation is GFSK. Deviation is about ±160 kHz at 250k/1M and about ±320 kHz at 2M, BT 0.5 [?: nRF24L01+ datasheet, not in the source].
- **Channel:** f = 2400 + RF_CH MHz, with 1 MHz steps.
- **Frame:**
  - Without DPL: preamble 1 B (0x55, or 0xAA when the first address bit is 1) | address 3–5 B | payload (fixed length) | CRC 1–2 B. MPM always uses CRC-16-CCITT, init 0xFFFF, over the address and payload.
  - With DPL enabled (DYNPD/FEATURE EN_DPL): a 9-bit PCF (6-bit length, 2-bit PID, NO_ACK) sits between the address and the payload [?: datasheet].
  - Without EN_AA and DPL, the frame is ShockBurst-compatible with no PCF. The XN297 emulation depends on this.
- **Byte order:** MPM writes TX_ADDR LSByte first. **On air, the last array byte goes first**. This follows from the XN297 trick (array 55 0F 71 0C 00 appears on air as 00 0C 71 0F 55, `XN297_EMU.ino:125`) and from the CC2500 nRF emulation, which sends `addr[len-1]` first (`NRF250K_EMU.ino:80-81`). **In the tables, addresses are given in source-array order. Reverse them for on-air order.**
- **Power:** set by NRF_POWER. Bind uses a reduced "bind power" (`NRF24l01_SPI.ino:173-192`).

### 1.2 XN297 emulation on nRF24 (`XN297_EMU.ino`, `iface_xn297.h`)
- **Configuration and modulation:**
  - `XN297_Configure(crc, scramble, bitrate, force_nrf)` (`XN297_EMU.ino:70-114`).
  - The radio is the nRF24 at 1M. At 250k it is the CC2500 when installed, otherwise the nRF at 250k.
  - On the nRF the CRC is **disabled** (CONFIG = PWR_UP only, `:184`), so the nRF sends raw ShockBurst.
- **Fake preamble:** the nRF address field carries the XN297 preamble. SETUP_AW = len−2, and the nRF address is taken from the array {55,0F,71,0C,00} (`:125-127`). The on-air result:
  - XN297 address length 5: nRF pre 0x55, then `00 0C 71 0F 55`, then the XN297 address.
  - Length 4: 0x55, then `0C 71 0F 55`, then the address.
  - Length 3: nRF address `0C 71 0F`, and 0x55 is put as the first payload byte (`:279-282`).
  - **Common signature on air: `…0C 71 0F 55` followed by the scrambled address.** The XN297 preamble is 0x710F55, and the comment calls it "0xC710F55 (28 bit)".
- **Address:** sent last array byte first (`:287-288`), scrambled.
- **Payload:** every byte is **bit-reversed** (the XN297 is LSB-first) and then scrambled (`:291-292`).
- **Scrambling:**
  - Whitening x^7+x^3+1, seed 0x71, MSB first. The stream starts **E3 B1 4B EA 85 …** (`XN297_EMU.ino:9-12`; seed constant 0xE3B14BE0 at `iface_xn297.h:23`).
  - The stream starts at the first address byte and runs continuously through the payload and CRC.
- **CRC:**
  - CRC-16/CCITT (poly 0x1021), init 0xFFFF, computed over the *unscrambled* address and the bit-reversed payload.
  - Then ~crc, XORed with the next 16 scramble bits (`:297`). The CRC is 2 bytes. All protocols in this list use CRC ON and SCRAMBLED.
- **"Enhanced" mode** (`XN297_WriteEnhancedPayload`, `:306-359`):
  - After the address comes a PCF: a byte holding `len<<1 | pid>>1`, then 2 bits (pid low, noack). That makes 0 + 6-bit length + 2-bit PID + NO_ACK, 10 bits in this code [? some references give 9].
  - The payload and CRC are then shifted by 2 bits. The PID increments mod 4 per packet.
  - CRC init is 0xFFFF when scrambled (0xB5D2 with no xorout when unscrambled). The CRC tail is ~crc ^ (lfsr>>14).
- **Max frame:** 32 bytes in the nRF payload: (0x55) + address + payload + CRC.
- **Not used A–K:** the LT8900 emulation (`NRF24l01_SPI.ino:247-441`; channel = 2402 + ch) and the HS6200 / NRF51822 paths are not used by any protocol in this A–K list.

### 1.3 XN297L at 250 kb/s on CC2500 ("ccnrf") (`CC2500_SPI.ino:176-289`, `XN297_EMU.ino:225-239`)
- **Modem:**
  - CC2500_250K_Init: GFSK, **249.94 kb/s** (MDMCFG4/3 0x3D/0x3B), **deviation 126.95 kHz** (DEVIATN 0x62).
  - Base 2400.0 MHz (FREQ 0x5C4EC5); channel spacing 333.25 kHz; RX filter about 406 kHz.
  - No HW CRC, no whitening, fixed length.
  - TX MDMCFG2 0x10 means "no preamble / no sync". Whether the CC2500 still emits preamble bits in that mode is [?].
- **Channel mapping:** the nRF channel n is sent as CHANNR = 3n, so f ≈ 2400 + 0.99976·n MHz (ch 80 → 2479.98 MHz). FSCTRL0 adds a user fine offset (option = RFTUNE, `XN297_EMU.ino:110`).
- **TX FIFO:** `0C 71 0F 55` + XN297 address + payload + CRC (`XN297_EMU.ino:234-236`). This is the same scrambling and CRC as §1.2. On air it looks the same as the nRF path minus the leading `55 00`.
- **NRF250K variant** (`NRF250K_EMU.ino`), used by Bluefly:
  - Plain nRF ShockBurst at 250k, with no XN297 scrambling.
  - On the nRF it is the native chip with HW CRC16.
  - On the CC2500 the FIFO is: preamble 0xAA/0x55 (0xAA if bit 7 of `addr[len-1]` is set) + address (last byte first) + payload + CRC-16 (init 0xFFFF over address+payload) + 0x00 (`:73-92`).
  - The CC2500 path writes a length byte into the FIFO first while in fixed-length mode. Whether that byte goes on air is [?].

### 1.4 TX ID
`set_rx_tx_addr` (`Multiprotocol.ino:1865-1872`):
- `rx_tx_addr[0..3]` = the big-endian bytes of the 32-bit MProtocol_id, where MProtocol_id = master ID + RX_num (`:1192`).
- `rx_tx_addr[4]` = (id[2]&0xF0) | (id[3]&0x0F).

`calc_fh_channels(n)` (`Multiprotocol.ino:1916+`):
- Uses an LCG seeded with MProtocol_id: rnd = rnd·0x19660D + 0x3C6EF35F, ch = ((rnd>>8)%73)+2, giving channels 2..74.
- Consecutive channels are at least 5 apart, there are no duplicates, and the picks are spread over the 2–26, 27–50 and 51–74 thirds.

### 2. Protocols

Common fields:
- **R** = data rate.
- **XN** = XN297 emulation (scrambled, XN297 CRC16, payload bit-reversed).
- **nRF** = native ShockBurst with HW CRC16 unless stated otherwise.
- **AW** = address width.
- **PL** = payload bytes (application payload, before the XN297 address and CRC).
- **ch** = nRF channel number (MHz above 2400).
- **Ack/telemetry:** "none" means the model never transmits.

| MPM # / sub | File | Chip / R | Bind addr (AW) → data addr | PL / CRC | Bind ch | Data channels & hop | Period / pkts per ch | Model TX? | ID fields / checksum |
|---|---|---|---|---|---|---|---|---|---|
| 4 HISKY/Hisky(0) | Hisky_nrf24l01.ino | nRF 1M | bind 12 23 23 45 78 (5) (:154) → rx_tx_addr[0..4] (:181) | 10 / HW CRC16 | 81 (:65,155) | 20 ch from calc_fh_channels (2..74), 1 pkt/ch | 9 ms frame (9×1 ms phases): in bind both one bind pkt (ch81) and one data pkt per frame (:202) | none | bind pkts cycle 4 types: FF AA 55 + ID, then (sum_l,sum_h,idx,7 channels)×3 (:40-57) |
| 4 HISKY/HK310(1) | same | nRF **250k** (:70) | same | 10 / CRC16 | 81 | 20 *consecutive* ch starting id0%50 (:213-215) | 5 ms frame, 2 pkts per ch (comment :113) | none | bytes 7,8 = 55 67 (failsafe AA 5A) |
| 9 KN/WLTOYS(0) | KN_nrf24l01.ino | nRF 1M, **DPL on (PCF)** (:243-246) | "KNDZK" (5) (:81) → id0 id1 id2 id3 'K' (:185,294) | 16 / CRC16 | 83 (:112) | 4 ch, LCG 2..74 with parity filter (:200-219); 5 pkts per ch | 2 ms/pkt → 10 ms per ch; bind 500 pkts at 1 ms | none | bind pl "KNDZ"+ID+4 ch+…+0x01; pl[13] = sent<<5 \| ch_idx<<2 |
| 9 KN/FEILUN(1) | same | same | "KNDZK" → derived id (:170-185) | 16 | 83 | ch0 = sum(id0..3) (mod 256 [?]), ch1 = ch0+32, pattern a,b,a,b (:223-226); 8 pkts per ch | 1.2 ms/pkt; bind 200 pkts | none | — |
| 12 CX10 GREEN(0)/DM007(2)/JC3015_1(4)/JC3015_2(5)/MK33041(6) | CX10_nrf24l01.ino | XN 1M | **CC CC CC CC CC (5), never changed** (:168) | 15 / XN CRC | 2 (:40) | 4 ch: 0x03+(id0&F), 0x16+(id0>>4), 0x2D+(id1&F), 0x40+(id1>>4) (:237-240); hop every pkt | 1.316 ms; bind 4360 pkts (~5.7 s) on ch 2 | none | pl[0]=AA bind / 55 data; pl[1..4] = TX ID |
| 12 CX10 BLUE(1) | same | XN 1M | CC×5 | 19 / XN CRC | 2 | same 4 ch | 6 ms; bind = TX then RX until model replies (:188-211) | **yes, during bind** (model reply, pl[9]==1) | same + 4-byte aircraft id |
| 29 Q2X2 Q222/Q242/Q282 (→ F_Q222/F_Q242/F_Q282, sub\|0x08) | same | XN 1M | CC×5 | 21 / XN CRC | 2 | 4 ch 0x46+2i+off, off 0/2/3 for Q282/Q242/Q222 → Q282 70,72,74,76; Q242 72..78; Q222 73..79 (:225-234) | 1.316 ms | none | pl[15..20] start 10 10 AA AA 00 00 |
| 13 CG023/CG023(0), YD829(1) | CG023_nrf24l01.ino | XN 1M | 26 A8 67 35 CC (5), fixed (:122) | 15 / XN CRC | 0x2D=45 (:24) | **single fixed channel** = (0x80\|id0%0x40)−0x7D → 3..66 (≠45) (:142-145) | 8.2 ms (YD829 4.1 ms); bind 500 pkts | none | pl[0]=AA bind / 55 data; pl[1..2]=id0,id1 |
| 14 BAYANG BAYANG(0)/H8S3D(1)/X16_AH(2)/IRDRONE(3)/DHD_D4(4)/QX100(5) | Bayang_nrf24l01.ino | XN 1M | 00 00 00 00 00 (5) (:244) → rx_tx_addr[0..4] (:274) | 15 / XN CRC | 0 (X16_AH, IRDRONE: 10) (:248-251) | 4 ch: [0 (DHD_D4: (id2&7)\|1), c=(id3&0x1F)+0x10, c+0x20, c+0x40] (:328-334); hop every pkt | 2 ms (5 ms with telemetry); bind 1000 pkts (2 s) on bind ch (:22-23) | **optional telemetry**: 15 B reply, header 0x85, 1.6 ms RX window (:203-238,307-319) | bind pl[0]=A4/A2/A3/A1 (QX100 0x53), pl[1..5]=addr, pl[6..9]=ch; data pl[0]=A5 (A6 X16_AH/IRDRONE); pl[14]=sum(0..13) |
| 59 BAYANG_RX | Bayang_Rx_nrf24l01.ino | XN 1M, **receiver** | listens on 00×5, ch 0 | — | — | — | — | MPM does not transmit | (RX only) |
| 16 ESKY STD(0) | ESky_nrf24l01.ino | nRF 1M | bind 00 00 00 (**AW3**) (:44-46) → id0,id1,id3,0xBB (AW4) (:33-35,185-194) | 13 / CRC16 | 50 (:50) | c1=10+((37+5k)%74), c2=10+(5k%74), k=id0%74 (:65-69); 7-pkt cycle c1,c1,c1,c2,c2,c2,**ch 6** (7th uses table index 6, an MPM quirk) (:120-135) | 3.333 ms; bind 1000 pkts | none | pl[12] end byte = 6 / 2·c1 / 2·c2; bind pl[3] channel code |
| 16 ESKY ET4(1) | same | nRF 1M | same | 13 | 50 | 41 / 18 alternating (:88-89) | 15 pkts at 1.19 ms then a gap (20.3 ms "frame" in the code; it computes to about 21.5 ms [?]) (:25-26,162-168) | none | pl[12]=0x87 |
| 20 FY326 FY326(0) | FY326_nrf24l01.ino | nRF **250k**, DPL+FEATURE 0x07 (PCF) (:103-106) | 15 59 23 (**AW3**), same in bind and data (:98-99) | 15 / CRC16 | 0x17=23 (:26) | 5 ch: id0&F, 0x10+(id0>>4), 0x20+(id1&F), 0x30+(id1>>4), 0x40+(id2>>4) (:193-197); hop every pkt | 1.5 ms; bind: TX one pkt about every 24 ms, RX in between | **yes, during bind** (model sends rxid) | pl[0]=id3, pl[1]=55 bind; pl[13]=rxid |
| 20 FY326 FY319(1) | same | same | 15 59 23 C6 29 (AW5) | 15 | 23 | **single ch** = id0&0x7F (:198-200) | 1.5 ms; MPM listens first, then 255 bind pkts | yes (model transmits first) | pl[1]=80/40 in bind |
| 23 FQ777 FQ777(0), XBM37(1) | FQ777_nrf24l01.ino | **SSV7241 emulated** on nRF 250k, nRF CRC off (:193,208) | bind E7 E7 E7 E7 67 (:48) → id0 id1 (0 or RX_num&0x3F) E7 67 (:244-246) | 8 app bytes → 12-byte nRF pl (PCF+pl+CRC repacked) | — | FQ777 4D 43 27 07; XBM37 49 34 26 07 (:235-242); hop every period | 2 ms; **3 identical frames back-to-back per period** (:198-200); bind 1000 | none | inside: 9-bit PCF (len, PID = channel index, noack 0); payload XOR table `ssv_xor`; CRC16 init 0x3C18 over the addr/PCF header + payload, XORed with table (:50-95) |
| 24 ASSAN | ASSAN_nrf24l01.ino | nRF; bind 1M, data **250k** (:71,112) | bind 80 80 80 B8 (AW4) (:41) → two addresses: ID1 = id[0..3], ID2 = each byte +1 (:145-150) | 20 / CRC16 | 3 (:21) | 2 ch: main ((Σid%25)+2)<<1 (\|1 if bit1); alt random in [2·main−5, +8] (:154-164); ch0 uses ID1, ch1 uses ID2 | cycle 12 ms: hop + 2 ms, pkt, 5 ms, pkt, 5 ms → 2 pkts per ch, channels alternate (:115-131) | **yes, bind**: model sends first on ch 3 (1M); then the TX sends 20 bind pkts every 22.52 ms | pl[16..19] = TX addr bytes |
| 26 HONTAI HONTAI(0), X5C1(2), FQ777_951(3) | Hontai_nrf24l01.ino | XN 1M | bind D2 B5 99 B3 41 (:201) → table address (4 bytes from id3/id4 nibbles) + 0x24 (:212-227) | bind 10 / data 12, XN CRC **plus software CRC16** in the last 2 bytes (bit-reversed, CCITT, xorout FFFF) (:148-157) | 0 (:26) | 5, 25, 40 (0x05,0x19,0x28) (:210); hop every pkt | 13.5 ms (FQ777_951 10 ms); bind 80 pkts | none | bind pl = id[0..4]; rx_tx_addr = 4C 4B 3A + id (X5C1 4B 59 3A) |
| 26 HONTAI JJRCX1(1) | same | **native nRF 1M**, DPL+FEATURE 0x07 (PCF), nRF HW CRC off (via XN297 init) (:190-197) | D2 B5 99 B3 4A → same table address | 10/12 + software CRC16 | 0 | 10, 30, 45 (+5) (:248-249) | 13.5 ms | none | — |
| 26 HONTAI XKK170(4) | same | XN 1M | D2 B5 99 B3 4A → table address | 12; last 2 bytes AA AA | 20 (:27) | 60, 70, 80 (:243-244) | 8.085 ms | none | — |
| 32 GW008 | GW008_nrf24l01.ino | XN 1M **enhanced (PCF)** (:72) | **CC×5 fixed** (:79) | 15 / XN CRC | 2 (:26) | 4 ch 0x10+(rand%0x37) (random per session, not from TX ID) (:88-90); **2 pkts per ch** (:50) | 2.4 ms; bind cycle TX, then RX 5 ms (5.85 ms) | **yes, bind** (enhanced reply, sets id2) | pl[0]=id0, pl[14]=id1, pl[13]=id2 from RX; bind pl[1]=55, pl[13]=AA |
| 33 DM002 | DM002_nrf24l01.ino | XN 1M | 26 A8 67 35 CC (:92) → one of 3 tables: 47 93 00 00 D5 / AC A1 00 00 D5 / 92 45 01 00 D5 (id3%3) (:117-131) | 12 / XN CRC | 0x27=39 (:24) | tables {34 39 43 48},{35 39 3B 3D},{32 37 41 46}. **The hop code keeps index 0, so it is effectively a single channel** (0x34/0x35/0x32) (:68-77, apparent MPM bug) | 6.1 ms; bind 655 pkts (~4 s) | none | pl[0]=AA/55; pl[10] even counter 0..14; pl[11]=sum |
| 34 CABELL V3(0), V3_TELEM(1), FAILSAFE(6), UNBIND(7) | CABELL_nrf224l01.ino | nRF **250k**, DPL (PCF) (:369-374) | bind A4 B7 C1 23 F7 (40-bit; register LSB first → on air A4 first) (:44) → 40-bit address from id[0..4] (:343-347); telemetry RX address = ~addr (:357) | 6 hdr + up to 24 (12-bit channels); max 30 B, −3 B per 2 channels removed / CRC16 | hops from the start (bind address seeds the sequence) | 45 ch = 3..47: 9-value permutation from the address × 5 bands, band step +3 mod 5 each pkt (:80-107,280-331); hop every pkt | 3 ms (+100 µs per channel above 6 with telemetry) (:271); bind 2000 pkts | **V3_TELEMETRY: 4-byte reply** (RxMode 4) (:110-145) | byte0 RxMode with bit 7 toggling per pkt; byte1 = channel; byte3 modelNum=RX_num; 16-bit sum checksum |
| 35 ESKY150 4CH(0)/7CH(1) | ESky150_nrf24l01.ino | nRF **2M**, AW4, DPL+ACK_PAY+DYN_ACK (PCF) (:34-41) | bind "sstc" 73 73 74 63 (:48) → id[0..3] (:158) | 15 / CRC16 | 1 (:72) | c0 = id3%37+2, c1 = c0+40 (:30-31); alternate every pkt | 4.8 ms; bind 2 ms × 3000 (6 s) | none (EN_AA off) | pl[0..1] = the two channels; pl[14]=sum |
| 36 H8_3D H8_3D(0)/H20H(1)/H20MINI(2)/H30MINI(3) | H8_3D_nrf24l01.ino | XN 1M | **fixed** C4 57 09 65 21 (H20H: EE DD CC BB 11) (:158-161) | 20 / XN CRC | H8_3D: hop[0]; H20H 0x49 (:30,128-133) | H8_3D: 4 ch 6+15i+((nib_hi+nib_lo of id[i])%15) (:200); H20H 2 table ch, 8 pkts each; H20MINI/H30MINI 4 table ch, 1 pkt each (:185-218) | 1.8 / 9.34 / 3.1 ms; bind 1000 pkts | none | pl[0]=13 (H20H 14); pl[1..4]=ID; pl[8]=ID sum; pl[19]=sum |
| 38 CFLIE | CFlie_nrf24l01.ino | nRF, **real ESB: auto-ack on, 3 retries at 500 µs, DPL + ack payload** (:652-662) | E7 E7 E7 E7 E7 (5) (:791-795) | search pl 1 B 0xFF; data CRTP 15 B (hdr 0x30 + 3 floats + u16) / CRC16 | search: ch 10 at 1M, then ch++ to 126; wraps with rate cycling 1M→2M→250k (:226-253,825-826) | after ACK: **single fixed channel/rate** | 10 ms; search step about 10 ms per channel | **yes: Crazyflie ACKs every packet** (ACK may carry payload) | CRTP port/channel header |
| 42 BUGSMINI BUGSMINI(0), BUGS3H(1) | BUGSMINI_nrf24l01.ino | XN 1M | bind "mjxRC" (:348) → id from rxid + hash table (:162-219) | TX 24 / RX 16 | 15 bind ch table (:316) | 15 ch from 4 tables (id3%4) (:311-315); **2 pkts per ch** (pl[12] bit6 toggles) | 6.84 ms; TX then RX 4.84 ms | **yes: bind reply + optional telemetry** (16 B) | pl[0]=XOR checksum seed 0x6D; pl[1..3]=table txid |
| 61 EAZYRC | EazyRC_nrf24l01.ino | XN 1M | bind AA BB CC DD EE (:97) → id0, id3, rx0, rx1, id2+rx2 (:124-129) | 10 / XN CRC | 18 (:23) | f0=(id3%20)+30, f0+10, f0+20, f0+30 (:82-91); hop every pkt | 5 ms; bind cycle 1 ms TX + 10 ms RX | **yes, bind** | pl[8]=0x78 bind / 0xAB data; pl[9]=sum |
| 85 E016H | E016H_nrf24l01.ino | XN 1M | bind "ZSF01" 5A 53 46 30 31 (:107) → A5 00 id2 id3 id4 (:133-134) | 10 / XN CRC | 80 (:27) | 4 ch random()%80 (session random) (:137-142); hop every pkt | 4.08 ms; bind 500 | none | bind pl = addr[1..4] + 4 ch + 0x23; pl[9]=sum |
| 58 FX FX816(0) | FX_nrf24l01.ino | XN 1M | **CC×5 fixed** (:228) | 6 / XN CRC | 40 (:26) | {9,27,48,66}+(id3&7) (:268-270); hop every pkt | 10 ms; bind 300 | none | pl[0]=55 bind / AA data; pl[1]=0x35+(id3&7), pl[2]=09; last byte = sum |
| 58 FX FX620(1) | same | XN 1M, **AW3** | bind AA BB CC → id3 id1 id2 (:235,331) | 7 | 18 | h0 = (0x18+id3)&7 (operator precedence in the source), then +10, +20, +30 (:275-281) | 3.25 ms (bind 4.5 ms) | none | data pl[0]=1F, pl[5]=AB; bind pl[5]=78 |
| 58 FX FX9630(2)/Q560(3)/QF012(4) | same | XN 1M, **AW4** | bind 56 78 90 12 → id[0..3] (:254,336) | 8 (bind: 7+0x55) / XN CRC; sum^0xFF | 51 (:37) | 3 ch: 0x13, RX_num&0x29, id3&0x47 (precedence quirks) (:286-290); hop every pkt | 8.124 ms (QF012 12.194) | **optional telemetry**: 3 B reply (QF012/9630/Q560), RX window after 500 µs | bind pl = id + ch1, ch2 |
| 58 FX BM26(5) | same | XN 1M AW4 | bind 12 34 10 10 → id | 8 | 40 (:45) | 3 ch [0x0C, …] | 14.066 ms | optional 3 B reply | — |
| 58 FX A570(6) | same | XN 1M AW4 | bind 56 78 92 13 → id | 8 | 51 | 3 ch [0x0E, …] | 10.27 ms | none | — |
| 71 JJRC345 JJRC345(0), SKYTMBLR(1) | JJRC345_nrf24l01.ino | XN 1M | **CC×5 fixed** (:133) | 16 / XN CRC | 5 / 40 (:26-27) | 4 ch calc_fh_channels; hop every pkt; pl[1] = next channel (:74-77) | 7.45 ms; bind 500 | none | pl[14..15]=id2,id3; pl[13] sum low, pl[3] sum high bits |
| 93 KYOSHO2 | Kyosho2_nrf24l01.ino | nRF 1M | **fixed** 69 53 10 AC EF (:85) | 28 / CRC16 | 0x50=80 (:23) | 2 ch alternating per new payload: 0x13+k and table[k] (table 0x4A step +5 / −0x21); k = id3%15, never advanced (:54-56,90-102). **FORCE_KYOSHO2_ID is defined (:29)**, so the ID is 0A BD 31 DF → ch 32 and 63 | 1.12 ms; **each payload sent twice** (REUSE_TX_PL); bind 1.6 ms × 6000 (~9.6 s) | none | pl[0..3] = TX ID; bind pl 01 02 05 08 1A 2B 3C 4D + ID |
| 102 JIABAILE STD(0) | JIABAILE_nrf24l01.ino | XN 1M | bind A7 07 57 A7 26 (:198) → A7 + 3 bytes from the model's bind reply (:279-288) | 8 (RX 7) | hops {7,39,69} even in bind (:168) | s=rx1&7: [(s>4?30:8)+s (+1 if s=4/7), 40+s (+21 if s&6=6), 70+s] (:290-297); hop every pkt | 2.408 ms; bind cycle 12.7 ms (TX + RX) | **yes, bind** (7 B reply) | pl[0..2]=id; pl[7] = 0x55 + channel + Σ |
| 102 JIABAILE GYRO(1) | same | XN 1M AW4 | bind 14 41 11 13 → id[0..3] (:204,102) | 8 | 41 (:205) | (id0&F)+5 + 20i, i=0..2 (:173-175) | 8.205 ms; bind 40 pkts | none | checksum Σ^0xFF |
| 103 H36 | H36_nrf24l01.ino | XN 1M | **fixed** CC 6C 47 90 53 (:97) | 13 / XN CRC | 50 (:98) | 4 ch calc_fh_channels; **4 pkts per ch per frame** (hop at DATA1) | burst of 4 at 0, 1.83, 4.915, 8.0 ms, then a 10.5 ms gap → **18.5 ms frame** (:101-120); bind 648 | none | pl[0]=2E; pl[2..4]=id; pl[1]=AA^XOR(5..11); bind pl[12]=ED |
| 104 KAMTOM | Kamtom_nrf24l01.ino | XN 1M **enhanced**, AW4 | **fixed** CC DD EE DD (:114) | 16 / XN CRC | 40 (:25) | 4 ch calc_fh_channels; hop every pkt; pl[1] = next channel | 3.585 ms (TX, then RX after 650 µs); bind 2000 (~7 s) | **yes**: enhanced 16 B reply, hdr 0xA0 (bind + battery) | pl[14..15]=id2,id3; pl[13] sum, pl[3] high bits |
| 95 BLUEFLY | Bluefly_ccnrf.ino | **NRF250K** (plain nRF frame at 250k; CC2500 preferred, else nRF) | bind 32 AA 45 45 78 (5) (:79) → rx_tx_addr[0..4] | 12 (10 + software CRC16) + frame CRC16 | 81 (:23) | 15 ch start+2i, start = id3%47+2 (:86-88). **A stray `;` (:40) resets the index every packet, so it is effectively single channel = start** | 6 ms; bind 800 (4.8 s) | none | bind pl = ID + ch0, filled with 0x55 |
| 96 BUMBLEB | BUMBLEB_ccnrf.ino | XN **250k** (CC2500 XN297L, or nRF 250k) | bind 55×5 (:102) → 33 65 rx0 rx1 55 | 7 / XN CRC | 42 (:24) | 2 ch alternate. **FORCE_BUMBLEB_ORIGINAL_ID is defined (:20)**, so the ch are 2 and 40 and the ID is 33 65 | 10.2 ms; bind TX + RX (850 µs) | **yes, bind** (7 B reply) | pl[4] = channel; pl[5] = sum |
| 47 GD00X GD_V1(0) | GD00X_ccnrf.ino | XN **250k** | **CC×5 fixed** (:135) | 15 / XN CRC | 2 (:25) | 4 ch: s=76+(id0&3), s−2, s−4, s−6 (:146-148); hop every pkt | 3.5 ms; bind 857 (3 s) | none | pl[0]=AA bind / 55 data; pl[1..4]=ID |
| 47 GD00X GD_V2(1) | same | XN 250k | **fixed "GDKNx"** (:137) | 6 / XN CRC; pl[5]='D' | 0x43=67 (:31) | h0 from crc8(65,id…) &0x1F, h1=h0+0x20 (:170-175); toggles every 12 pkts | variable 2.7 / 3.0 / 4.3 ms, 35-pkt cycle (:97-109); bind 5.11 ms | none | pl[3] = sum^crc8 |
| 49 KF606 KF606(0)/MIG320(1)/ZCZ50(2) | KF606_ccnrf.ino | XN **250k** | bind E7×5 (:129) → id3 id1 id2 (**AW3**); ZCZ50: AA id3 id2 id3 (AW4) (:87,111-115,143) | 4 (MIG320 5; ZCZ50 data 3) / XN CRC | 7 (:27) | (id&0x3F)+9 and +3, alternate every pkt (:88-89) | 3 ms; bind 857 | none | pl[0]=AA bind / 55 data |
| — FAKE | Fake_nrf24l01.ino | dev stub: CC2500 RX dump only | — | — | — | — | — | does not transmit | not in the protocol enum |

### 3. Notes for detection
- **XN297-family signature** (all XN rows, nRF and CC2500 paths): the bit sequence `0C 71 0F 55` (after 0x55 00 on the nRF path), followed by the scrambled address. Descrambling uses the fixed LFSR seed 0x71 (E3 B1 4B EA 85 …), which recovers the address. Payload bytes are bit-reversed. Rate: 1 Mb/s (nRF, ±160 kHz [?]) or 250 kb/s (CC2500: dev 127 kHz; nRF: ±160 kHz [?]).
- **Fixed, model-family-wide addresses** (they identify the model family directly):
  - CX10/Q2X2, GW008, FX816, JJRC345 and GD_V1 use CC×5.
  - CG023 (also DM002 bind) uses 26A86735CC.
  - Others: H8_3D C4570965 21, H20H EEDDCCBB11, H36 CC6C479053, Kamtom CCDDEEDD, GD_V2 "GDKNx", Kyosho2 695310ACEF, FY326 155923, CFlie E7×5.
- **Bind addresses:**
  - Bayang 00×5; BUGSMINI "mjxRC"; E016H "ZSF01"; KN "KNDZK"; ESKY150 "sstc"; ESKY 000000 (AW3).
  - Hisky 1223234578; ASSAN 808080B8; FQ777 E7E7E7E767; CABELL A4B7C123F7.
  - EazyRC AABBCCDDEE; FX620 AABBCC; FX9630 56789012; FX BM26 12341010; FX A570 56789213.
  - Hontai D2B599B341/4A; JIABAILE A70757A726 / 14411113; Bluefly 32AA454578; BUMBLEB 55×5; KF606 E7×5.
- **Other on-air chips/modes:**
  - Native nRF with PCF (DPL): CABELL, ESKY150, FY326, KN, CFlie and Hontai JJRCX1.
  - FQ777 is SSV7241-style: an XOR-whitened PCF+payload with CRC seed 0x3C18, inside an nRF frame with the nRF CRC off.
- **Only these transmit back from the model:** CFlie (ESB ACK), Bayang (opt.), BUGSMINI, CABELL V3_TELEM, FX (QF012/9630/Q560/BM26, opt.), Kamtom, and bind replies of CX10_BLUE, GW008, EazyRC, FY326/FY319, ASSAN, JIABAILE STD and BUMBLEB.
- **MPM implementation quirks that change the on-air pattern:**
  - DM002 and Bluefly effectively stay on one data channel.
  - ESky STD sends its 7th packet on ch 6.
  - FX620/FX9630 channel formulas have precedence bugs.
  - Kyosho2 and BUMBLEB have a forced ID enabled.
  - These are read from the code, not confirmed on air [?].


## Appendix D — nRF24 protocols L–Z (+ ccnrf)

### MPM nRF24L01 / ccnrf protocols L–Z: on-air facts

Source: DIY Multiprotocol TX module (pascallanger, GPL-3), copy of the MPM tree. This note records facts and numbers only; no code is copied. Citations use `file:line`. `[?]` marks a value that is unverified or that the source itself flags as uncertain.

### Conventions shared by all protocols (chip layers)

- **RF channel:** f = 2400 + ch MHz on the nRF. An LT8900 channel is written to the nRF as ch+2, so an LT8900 channel means 2402 + ch MHz (NRF24l01_SPI.ino:285).
- **CC2500 at 250 kb/s ("ccnrf", NRF250K):**
  - GFSK, 249.94 kb/s, deviation register 0x62 (about 127 kHz), base about 2400.0 MHz (CC2500_SPI.ino:186-187, 226-234).
  - Channel spacing is 333.25 kHz × 3 per nRF channel = 999.76 kHz. The CC2500 frequency therefore runs 0.24 kHz × ch low, for example about 19 kHz low at ch 80 (CC2500_SPI.ino:261-285).
  - The CC2500 sends no hardware preamble or sync (MDMCFG2 = 0x10). The firmware writes everything into the FIFO.
- **When the CC2500 is used instead of the nRF:** for XN297_250K, if both chips are installed, the firmware uses the CC2500 (XN297_EMU.ino:77-92). If only the nRF is installed, it uses the nRF at 250 kb/s. Either way the on-air bits are the same, apart from the frequency error described above.
- **Native nRF defaults (`NRF24L01_Initialize`):**
  - 1 Mb/s, no auto-ack, no retransmit, 5-byte address, static payload (no DPL) (NRF24l01_SPI.ino:27-44).
  - `NRF24L01_SetTxRxMode(TX_EN)` turns on a 2-byte CRC (CRC-16-CCITT over address and payload, init 0xFFFF; the nRF's own) (NRF24l01_SPI.ino:201-203).
  - Protocols that write CONFIG themselves override this. That is noted per row below.
- **Address byte order on air:** the protocol stores each address as an array, and it is sent last byte first (array[n-1] … array[0]). This holds for the nRF register, the XN297 emulation (XN297_EMU.ino:288) and the CC2500 nRF emulation (NRF250K_EMU.ino:81). The tables below list the arrays as they appear in the source.

### XN297 / XN297L emulation (XN297_EMU.ino)

- **Frame on air:**
  - nRF preamble 0x55, then the XN297 preamble 0x0C 0x71 0x0F 0x55 (28-bit 0xC710F55). With a 5-byte address an extra 0x00 is sent first.
  - These bytes are carried in the nRF TX_ADDR (XN297_EMU.ino:125-127). With a 3-byte address the trailing 0x55 goes into the payload instead (:279-282).
  - Then come the XN297 address (3–5 bytes), the payload and a 16-bit CRC.
- **On the CC2500 the FIFO holds:** 0C 71 0F 55, the address, the payload and the CRC. There is no preamble byte of 0x55/0xAA (XN297_EMU.ino:232-236).
- **nRF CRC is off:** in XN297 mode CONFIG = PWR_UP only (XN297_EMU.ino:184).
- **Scrambling (when on):**
  - LFSR x^7 + x^3 + 1, seed 0x71. The first bytes are E3 B1 4B EA 85 … (XN297_EMU.ino:9-24; iface_xn297.h seed 0xE3B14BE0).
  - The scrambling covers the address, the payload and the CRC.
- **Payload bit order:** payload bytes are bit-reversed (sent LSB first). Address bytes are not bit-reversed (:292).
- **CRC:**
  - CRC-16 with polynomial 0x1021 and init 0xFFFF, computed over the unscrambled address and payload.
  - The firmware complements it and XORs it with the next scramble bits (:285-299).
  - This equals the classic MPM form: a CRC over the sent bytes from init 0xB5D2, with an xorout table.
  - When unscrambled and not enhanced, the CRC is the plain ~CRC.
- **"Enhanced" (ESB-like) mode:**
  - A 9-bit PCF follows the address: a 6-bit length, a 2-bit PID (increments every packet) and a 1-bit NO_ACK (:318-326).
  - The payload is then shifted by 9 bits relative to byte boundaries, and the CRC covers the PCF as well.
  - When unscrambled and enhanced, the CRC init is 0xB5D2 and there is no xorout (:318).

### LT8900 emulation on the nRF (NRF24l01_SPI.ino:248-441; used only by Shenqi)

- **Raw frame:** the nRF runs with CRC off. It sends the whole LT8900 frame as raw nRF address and payload bytes:
  - preamble: (preamble_len − 1) bytes of 0x55/0xAA, after the nRF's own preamble;
  - sync word: bit-reversed bytes;
  - trailer: trailer_len bits of 0101…;
  - optional length byte;
  - payload: bit-reversed bytes;
  - optional CRC-16 (poly 0x1021, 8-bit init value) (:314-333, 400-439).
- **Bit rate:** 1 Mb/s, from the init default.

### Other chip notes

- **2 Mb/s:** none of the protocols in this L–Z set use 2 Mb/s. Only XN297Dump can listen at 2 Mb/s.
- **SSV7241 / HS6200:** none of the protocols in this set use them.
- **TX ID:** `MProtocol_id` = RX_num + a random module ID kept in EEPROM (Multiprotocol.ino:1192).
  - rx_tx_addr[0..3] = the ID, big-endian.
  - rx_tx_addr[4] = (a[2] & 0xF0) | (a[3] & 0x0F) (Multiprotocol.ino:1865-1872).
- **`calc_fh_channels(n)`** (Multiprotocol.ino:1916-1957):
  - n channels in the range 2..74, from an LCG seeded with `MProtocol_id` (rnd = rnd × 0x19660D + 0x3C6EF35F; ch = ((rnd >> 8) % 73) + 2);
  - consecutive channels at least 5 apart, no duplicates;
  - at most n/3 + 2 channels in each of the bands 2–26, 27–50 and 51–74.

### Protocol table

Column key: "XN" means emulated XN297 (scrambled unless marked "unscr", CRC16 on); "enh" means enhanced PCF mode; "pk/ch" means packets per RF channel before a hop. "Model TX?" says whether the model transmits back.

| Proto (#) / sub | File | Chip / mode | Rate | Bind addr → data addr (width) | Payload | CRC / scrambling | Bind ch → data ch (how) | Period, pk/ch | Model TX? | Identifying fields |
|---|---|---|---|---|---|---|---|---|---|---|
| LOLI (82) | LOLI_nrf24l01.ino | native nRF | 250k (:31) | "LOVE!" → rx_tx_addr (5) (:28,209) | 11 (:21) | nRF CRC-8 (CONFIG 0x0A, :145) | 33 (:20) → 5 ch `calc_fh` (ch 33 avoided), with addr[1] %= 0x30 first (:283-287) | 20 ms (:278), 1 pk/ch | yes: bind reply "OK" in 11 B; telemetry 11 B (RSSI, 2 voltages) in a 19 ms RX window (:186-273) | p[0]=A0 bind / A1 data / A2 Rx-config. Bind packet carries 5 hop ch + 5-B addr. 4×10-bit ch packed |
| MouldKg (90) / ANALOG4=0, DIGIT4=1, ANALOG6=2 | MouldKg_nrf24l01.ino | XN | 1M (:123) | "KDH" (3) → RX ID (3 B learned from the model) (:124,201) | bind 7; data 5 (digit) / 10 (analog) (:25-27) | XN CRC, scrambled | TX bind ch 11, model reply ch 76 (:23-24) → 4 ch from the RX ID nibbles: 0x0C+lo(b0), 0x1C+hi(b0), 0x2C+lo(b1), 0x3C+hi(b1) (:203-213) | 5 ms per RX (callback 1.25 ms, up to 4 RXs round-robin) (:225); 2 pk/ch [?] | yes: bind reply 7 B on ch 76 (5A + TXID + RXID) (:137-160) | p[0]=C0 bind, 30/31 digit, 36 analog. p[1..3]=TX ID (3 B) |
| NanoRF (126) | NanoRF_nrf24l01.ino | native nRF | 1M | "Nano1" fixed (5) (:297) | 7 (:271) | nRF CRC-16 | fixed ch 40 (:270) | 40 ms (:268) | no | p[6] = sum(p[0..5]) + 0x55. No bind, no ID |
| NCC1701 (44) | NCC1701_nrf24l01.ino | native nRF | 250k (:42) | E7 E7 C7 D7 67 fixed (5) (:38-39) | TX 16, RX 13 (:22-23) | nRF CRC off. Software CRC16 (poly 0x1021, init 0) over 14 B, ^0x60DE (TX) / ^0xA950 (RX). Payload XOR-whitened with a 14-byte table (:49-61) | bind alternates 0x08 / 0x2A (:260-261) → 3 ch from a table of 9 IDs (ID = addr[3] % 9) (:229-251) | 10.333 ms (:21), 1 pk/ch; RX window 2 ms after TX | yes: bind replies and telemetry 13 B (crash flag) (:194-209) | p[0]=AA data / BB bind; p[1..2]=TX ID; p[3..4], [9..11] = RX ID |
| POTENSIC (51) | POTENSIC_nrf24l01.ino | XN | 1M | 01 01 01 01 06 → rx_tx_addr (5) (:347-349) | 10 (:289) | XN | fixed 4 ch 0x32 0x3E 0x3A 0x36 (bind and data) (:357) | 4.1 ms (:287), 1 pk/ch | no | p[0]=61 bind / 64 data; p[9] = hop counter; 4-bit checksum in p[8]. Bind 400 pk (:290) |
| PROPEL (66) | Propel_nrf24l01.ino | native nRF ESB: auto-ack, 6 retries × 1 ms, DPL + ACK payload (:160-172) | 1M | 99 77 55 33 11 → rx_tx_addr with [4]=0x11 (5) (:166, 179) | 14 (:29) | nRF CRC-16 | bind 0x23 (:25) → 3 ch from a 12-entry table (random group of 4) + 0x23 (:175-185) | 10 ms (:24), 1 pk/ch | yes: ESB ACKs + ACK payload 0xA3 (telemetry) (:234, 258) | p[0]=D0 bind / C0 data; 16-bit custom checksum p[12..13] (:41-90) |
| REALACC (76) / std=0 | REALACC_nrf24l01.ino | XN enh | 1M (:174) | "MAIN" (4) → rx_tx_addr[0..3] with [3] &= 0x3F (:175, 122, 262) | data 13; bind 10 (:27-28) | XN, scrambled, enhanced (bind NO_ACK=1, data 0) | bind ch 80 (:26) → 5 ch `calc_fh` (:123) | 2.268 ms (:25), 1 pk/ch; bind 50 pk | no | p[0]=B1 bind (+4-B ID + 5 ch) / DC data |
| REALACC / WLV8TX=1 | same | XN enh | 1M | "MAIN" → addr with [2..3] ^= RX bytes, [3] \|= 0x80 (:193-195) | 13; bind2 12; RX 3 | same | 80 → 5 ch | 16.279 ms (:33); bind TX/RX thirds | yes: model sends B3 / B5 (3 B enhanced) during bind (:180-204) | B1, then B4 (with RX ID) bind |
| SGF22 (97) / F22=0, F22S=1, J20=2, CX10=3, T28=4 | SGF22_nrf24l01.ino | XN enh (CX10: XN plain) (:135-138) | 1M | C7 95 3C BB A5 fixed, same in bind and data (5) (:203) | 12 (:25) | XN | bind 78 / 10 / 28 / 48 / 28 by sub-protocol (:29-33) → 4 ch from a 5-row table, row = (addr[2]<<8 \| addr[3]) % 5 (:149-160) | 11.95 ms, each packet sent 3× at 1.55 ms then a gap (:24, 274, 294); hop once per period | optional: 3-B enhanced telemetry (SGF22_HUB_TELEMETRY) (:238-245) | p[0]=5B bind / 1B data (+6 F22S/T28, +3 J20, +0x6A CX10); p[1]=seq; p[2..3]=TX ID |
| SHENQI (19) | SHENQI_nrf24l01.ino | LT8900 emulated on the nRF | 1M | sync 9A 9A 9A 9A (4 B) for bind RX → data sync = rx_tx_addr (4 B; [0..1] from the model) (:38, 64) | 3 + length byte + CRC (:75) | LT8900: preamble 4, trailer 8 bit, length on, CRC16 init 0xAA (:36) | LT ch 2 (2404 MHz) for the sync packet → 60-step table {10..60} + (addr[2] & 0x0F) (LT ch, +2402 MHz) (:20-30, 67) | 7-packet cycle: sync packet on ch 2 (2508 µs), 6 hops × 1750 µs, then 3000 µs (:56, 72, 83); each packet sent twice back-to-back (:75-77) | yes: the model sends first in bind (TX listens on ch 2) (:97-106) | p[0]=0; ID in the sync word |
| SHENQI2 (105) | SHENQI2_nrf24l01.ino | XN enh, ACK requested | 1M | 74 D1 3A F5 6C fixed (5) (:227) | 8 (:143) | XN | bind 44 (:147) → 16 fixed ch 5,9,14,15,23,28,33,39,42,44,51,57,61,66,72,76 (:220) | data: 2.05 ms per packet (8210/4), hop every packet (:279); bind: 8.21 ms | yes: bind reply 8 B (TX ID + RX ID) (:245-255) | p[0]=counter 0..F (\|0x30 bind); p[1..3] TX ID; p[4..5] RX ID |
| SYMAX (10) / SYMAX=0 | Symax_nrf24l01.ino | native nRF, CONFIG 0x2E | 250k (:207) | AB AC AD AE AF → rx_tx_addr with [4]=0xA2 (5) (:225, 247, 312) | 10 (:208) | nRF CRC-16 | bind 4 ch 4B 30 40 20 (:232) → 4 ch from addr[0] & 0x1F (3 base tables) (:256-297) | 4 ms (:23), 2 pk/ch (:186); first packet 15 B on ch 8 (:231-238) | no | XOR checksum + 0x55; bind packet carries the address |
| SYMAX / SYMAX5C=1 | same | native nRF | 1M | 6D 6A 73 73 73 fixed (:225) | 16 (:203) | nRF CRC-16 | bind 16 ch table → data 15 ch table (fixed) (:233, 301) | 4 ms, 2 pk/ch | no | sum checksum; p[7..8]=AE A9 |
| V2X2 (5) / V2X2=0, JXD506=1 | V2X2_nrf24l01.ino | native nRF | 1M | 66 88 68 68 68 fixed (5) (:80-81) | 16 (:30) | nRF CRC-16 | 16 ch: one of 4 tables (sum of ID bytes & 3) + increment ((sum & 0x1E) >> 2) (:62-96); same channels for bind and data | 4 ms (:26), 2 pk/ch (:110); bind 1000 pk | no | p[7..9]=TX ID; p[14]=0xC0 bind flag; p[15]=sum |
| V2X2 / MR101=2 | same | native nRF | 250k (:79) | 66 88 68… → C9 59 D2 65 34 (forced, :236) | 16 | nRF CRC-16 | 7 ch forced (bind 05 12 08 0C 04 0E 10, data 03 05 15 0D 06 14 0B) (:103, 237) | 4 ms, 2 pk/ch | no | forced ID 83 03 AE |
| V761 (48) / 3CH=0, 4CH=1, TOPRC=2 | V761_nrf24l01.ino | XN | 1M (:144) | rx_id 34 43 10 10 (TopRC: 20 21 05 0A) (4) ↔ rx_tx_addr (4) (:205, 218, 328-333) | 8 (:24); RX 3 | XN | bind 0x28 (TopRC 0x2A) alternating with ch[0] every 20 pk (:200-234) → 3 ch: c0 = (addr[0] & 0xF) + 5; c1 = c0 + 5 + RX_num % 45; c2 = c0 + 0x37 (:183-188) | 7.06 ms (TopRC 14.12; 14.088 with telemetry) (:22, 30, 33), 1 pk/ch; bind 15.73 ms | yes: 3-B telemetry (XOR = 0xFF), not on TopRC (:270-290) | bind: 4-B ID + ch; ~sum checksum p[7] |
| WPL (107) | WPL_nrf24l01.ino | XN | 1M | 69 A5 37 4D 8B → 96 2A A9 32 B4 (forced original ID: every MPM uses it) (:21, 77, 87) | 16 (:25) | XN | bind 4 ch 23, 37, 70, 54 → data 12, 42, 61, 29 (forced) (:84-89) | 9.875 ms (:23), 1 pk/ch; bind 303 pk | no | p[0..2]=94 16 CC; p[15] = sum + 0x66 |
| XERALL (91) | XERALL_nrf24l01.ino | XN enh | 1M | 01 01 01 01 09 (bind) ↔ rx_tx_addr ([0]=a[3], [3]=00, [4]=13) (:72, 157-179) | 10 (:24) | XN | fixed 4 ch 56, 46, 61, 51 (:180-183) | 2.5 ms (:23); 19 pk/ch data, 25 pk/ch bind (:56-64) | yes: model sends 0x11 (ACK request) / 0x12 / empty enhanced packets. The TX replies with an empty (len 0) enhanced packet (:211-249) | p[0]=01 bind (alternating with 08 data every 16 counts); 4-bit sum in p[8] |
| XN297Dump (63) | XN297Dump_nrf24l01.ino | **receive only** (no TX calls; listens on address 55 0F 71) (:47-52) | 250k / 1M / 2M by sub-protocol (:16) | – | – | – | scans 0..84 or the option channel | – | n/a | does not transmit |
| YD717 (8) / YD717=0, SKYWLKR=1, SYMAX4=2, XINXUN=3, NIHUI=4 | YD717_nrf24l01.ino | native nRF ESB: auto-ack, 10 retries × 500 µs, DPL (:125-131) | 1M | 5× 0x65 (SYMAX4 0x60, NIHUI 0x64) → rx_tx_addr with [4]=0xC1 (5) (:136-143, 168) | 8 (YD717) / 9 (others, ~sum) (:106-114) | **nRF CRC-8** (CONFIG EN_CRC \| PWR_UP) (:146) | single ch 0x3C (:26) | 8 ms (:22) | yes: ESB ACK packets from the model | bind p[0..3]=data address, p[4..5]=56 AA |
| YUXIANG (100) | Yuxiang_nrf24l01.ino | XN | 1M | 00 00 00 00 00 (bind) → addr[0..3] + addr[4] = sum (5) (:48, 153-156) | 9 (:23) | XN | bind ch 48, bursts of 5 between groups of 8 data packets (:39-50) → 4 ch from addr[0], range 50..77 (:124-137) | 12.422 ms (:22), 1 pk/ch | yes: 9-B reply (sum checksum; 0x78 = telemetry) in a 11.4 ms RX window (:184-207) | p[0] bit 7 = bind; p[8] = sum; 10-bit sticks |
| ZSX (52) | ZSX_nrf24l01.ino | XN | 1M | C1 C2 C3 (3) → rx_tx_addr[0..2], [0]=a[3] (:240, 228, 253) | 6 (:199) | XN | bind ch 7 → data **ch 0 (2400 MHz)** fixed (:198, 254) | 10.093 ms (:197); bind 50 pk | no | p[0]=AA bind / 55 data; p[1..3]=ID |
| MJXQ (18) / WLH08=0, X600=1, X800=2, E010=4, PHOENIX=6 | MJXQ_ccnrf.ino | XN (E010/PHOENIX at 250k, so CC2500 if fitted) (:236-250) | 1M; E010/PHOENIX 250k | fixed 6D 6A 77 77 77 (WLH08/E010/PHOENIX) or 6D 6A 73 73 73 (X600/X800). The address never changes (:225-234) | 16 (:25) | XN | bind table → data table: WLH08 12 22 32 42 (both); X600/X800 bind 0A 35 42 3D → 3 tables by ID % 3; E010/PHOENIX bind 2E 36 3E 46 → 16-entry table by addr[3] & 0xF, (c0, c1, c0+0x10, c1+0x10) (:226-281) | 4 ms (:23), 2 pk/ch (:106-108); bind 150 pk | no | p[7..9]=TX ID (from tables, :284-309); p[14]=0xC0 bind; p[15]=sum |
| MJXQ / H26D=3, H26WH=5 | same | **native nRF** frame, no XN297 framing (:204-213) | 1M | 6D 6A 77 77 77 (nRF TX_ADDR) | 16 | nRF CRC appears off: CONFIG = PWR_UP only through XN297_SetTxRxMode [?] | bind 2E 36 3E 46 → H26D 32 3E 42 4E, H26WH 37 32 47 42 | 4 ms, 2 pk/ch | no | H26WH ID A4 03 00 |
| MT99XX (17) / MT99=0, H7=1, YZ=2, LS=3, FY805=4, A180=5, DRAGON=6, F949G=7 | MT99xx_ccnrf.ino | XN. YZ = unscrambled 250k; F949G = scrambled 250k; others scrambled 1M (:354-359) | see chip/mode | CC CC CC CC CC → addr[0..2] + CC CC (5). addr[0..2] fixed for YZ (53 00 00), FY805 (81 0F 00), LS (CC, a1, 00) (:360, 370-447) | 9 (:32) | XN | 16 base ch 0x02+10i / 0x48−10i, interleaved (:452-456). Data adds an offset ((s >> 4) + (s & 0xF)) % 8, s = a0+a1+a2 (:476-478). LS fixed 0x2D, FY805 fixed 0x4B (:136-140). YZ/A180/DRAGON/F949G skip alternate entries, so 8 ch (:334) | MT/H7/LS 2.625; YZ 3.125; FY805 2.46; A180/F949G 3.4; DRAGON 1.038 ms (:23-29, 547-564); 1 pk/ch; bind 928 pk | DRAGON only: model sends 3 telemetry packets after a request flag (~10.3 ms window) (:258-263, 486-519) | bind p[0]=20 + sub-protocol signature bytes, p[4..6] TX ID, p[7] = sum of ID; p[8] = sum checksum |
| MT99XX2 (92) / PA18=0, SU35=1 | MT99xx_ccnrf.ino | XN | 1M | as MT99XX. PA18: addr[2]=0x13, with an extra checksum seed (:441, 302) | 9 | XN | PA18 bind ch 2 (:132-133); data 8 ch (alternate entries) | PA18 1.338 ms; SU35 2.625 ms (:30, 562) | no | PA18 p[8]=0x55 in bind |
| OMP (77) | OMP_ccnrf.ino | XN enh | 250k (CC2500) (:104) | "FLPBD" → rx_tx_addr (5) (:105, 165) | 16 (:27) | XN, enhanced | bind ch 35 (:25) → 8 ch `calc_fh` (:116) | 5 ms (:24), 1 pk/ch; bind 600 pk | yes: telemetry request bit (p[0] \|0x40) every 7 packets; 16-B enhanced reply (:42-48, 188-200) | bind "BND" + 5-B addr + 8 ch; p[0] low bits = hop index |
| Q303 (31) / Q303=0 | Q303_ccnrf.ino | XN **unscrambled** | 250k (:288) | CC CC CC CC CC → rx_tx_addr with [0]=0x55 (5) (:284, 302, 345) | 10 | XN CRC, unscrambled | bind ch 2 (:22) → 4 ch 0x46 + 2i + (addr[1] & 3) (:306-311) | 1.5 ms (:362), 1 pk/ch; bind 1500 pk | no | p[0]=AA bind (addr[1..4]) / 55 data |
| Q303 / CX35=1, CX10D=2, CX10WD=3 | same | XN scrambled | 1M (:292) | same as Q303 | CX35 10; CX10D/WD 11 | XN | ch 2 → CX10WD: as Q303; CX10D: 16-ch sequence from 0x14, step 6 + 3 × (addr[1] & 7); CX35: entries 0, 3, 6, 9 of that sequence (:312-330) | 3 ms (:366-380), 1 pk/ch | no | as Q303 |
| Q90C (72) | Q90C_ccnrf.ino | XN enh | 250k (:138) | 4F 43 54 81 81 → rx_tx_addr with [4]=0x4B (5) (:140, 121) | 12 (:26) | XN | bind 0x33 (:27) → 3 ch `calc_fh` (:120) | 7.336 ms (:24), 1 pk/ch; bind 250 pk | no | bind p[10..11]=4B 4E; data p[11] = sum ^ (XOR of ID bytes) |
| SLT (11) / V1=0, V2=1, Q100=2, Q200=3, MR100=4, V1_4=5, RF_SIM=6 | SLT_ccnrf.ino | **native nRF framing** (NRF250K): nRF on option 0, else CC2500 software nRF (:85) | 250k | data = rx_tx_addr[0..3] (4). Periodic bind address 7E B8 63 A9 (:86, 263) | V1 7, V1_4 5, V2-family 11 (:25-27) | nRF CRC-16 (CC2500 path: CRC16 init 0xFFFF over addr + payload, then a 0x00 byte) (NRF250K_EMU.ino:86-92) | 15 ch from the 4 ID bytes (bases 0x03 / 0x10, collisions +7, max 0x50; Q200 max 45) (:89-123); bind ch 0x50 (:30) | 3 copies per hop (2 for V1_4) at 1.0 / 2.042 / 1.643 ms; frame 22 ms (V1), 18 ms (V1_4), ~18 ms (V2) (:271-407). One bind packet (4 B, or 11 B for V2) every 100 frames | no ("not a TX bind protocol") | Q200 forces addr[0..1]=01 02; V1_4 forces F4 71 |
| SLT / SLT6TX=7 | same | same | 250k | addr[0] ^ 0x00 / 0x06 / 0x09 for the 7-, 6- and 5-B sub-cycles (:73-75, 244-254) | 7, 6, 5 | nRF CRC-16 | hop +0 / +3 / +6 in the 15-ch table | each copy sent twice 1.633 ms apart; sub-cycles 5.994 ms; triple 18 ms (:78-81) | no | as SLT |
| UDIRC (101) | UDIRC_ccnrf.ino | XN enh, ACK requested | 250k (:119) | 01 03 05 07 09 → forced original ID F6 96 01 00 81 (RX_num 0) / D0 06 00 00 81 (5) (:21, 94-121) | 15 (:23) | XN | 4 ch 45, 59, 52, 67 (forced); hops only until the model answers, then stays on one channel (:39-45, 144) | 21 ms frame, 2 copies 5 ms apart (:25-28) | yes: model reply (enhanced) in the RX window (:138-151) | p[0]=01 bind / 08 data; p[14]=sum. Bind 2000 pk |
| V911S (46) / V911S_STD=0, E119=1 | V911S_ccnrf.ino | XN. STD plain, E119 enhanced (:112-115) | 250k (:123) | "KNBND" (STD) / "XPBND" (E119) → rx_tx_addr (5) (:125-127, 155) | 16 (:26) | XN | bind ch 35 (:27) → 8 ch 0x10 + 5i + (addr[3] % 5), in one of 4 random orders (rf_ch_num) (:135-141, 55-64) | data 5 ms; bind 3.3 ms (9.9 ms in the last 100) (:23-24, 158); 1 pk/ch | no | bind "BND" + addr + 8 ch; p[0] = (order << 3) \| channel |
| WL91X (106) | WL91X_ccnrf.ino | XN **unscrambled** | 250k (:66) | 46 14 7B 08 fixed (4); no bind (:68, 90) | 9 (:22) | XN CRC, unscrambled | fixed 3-step sequence 26, 59, 59 (:76) | 2.594 ms (:24), 1 pk/ch | no | p[4..7]=TX ID; p[8]=sum |
| XK (62) / X450=0, X420=1, XK_CARS=2 | XK_ccnrf.ino | XN | X450 250k; X420/CARS 1M (:237) | 68 94 A6 D5 C3 → 5 B taken from a 39-B table at (s & 0x1F) + ((s >> 5) & 3), s = a1+a2+a3 (:238, 196-203) | 16 (:27) | XN | 8 bind ch 07 24 3E 2B 47 0E 39 1C (:165) → 4 ch from a 32-entry table at start (s & 7) × 4 (:188-194) | 4 ms (:24), 2 pk/ch (:67); bind 750 pk | optional: 16-B telemetry (checksum seed 0x68) (:269-289) | p[7..9]=GID (a1..a3); p[15]=sum; bind p[14]=0xC0 |
| MoFly (109) | XK_ccnrf.ino (no separate file) | XN; treated as X450 (sub_protocol 0) | 250k (:237) | as XK | 16 | XN | as XK | 4 ms, 2 pk/ch | as XK | different payload layout (:117-144) |
| XK2 (99) / X4=0, P10=1 | XK2_ccnrf.ino | XN | 250k (:113) | CC CC CC CC CC → addr[0..2] + CC CC (5), with addr[0]=RX_num byte (:115, 124, 161) | 9 (:26) | XN | bind X4 71 / P10 69 (:24-25) → 4 ch 65 + 4i (P10 67 + 4i) (:130-133) | 4.911 ms (:27), 1 pk/ch | yes: **the model initiates bind** (9C … on the bind ch; ack 9B); optional telemetry (:171-206, 228-242) | bind 9D + TX ID; p[7] = sum of RX ID; p[8] checksum seeded with 0x21 + a0 − a1 + a2 |

### XN297Dump

XN297Dump never transmits. It is a receive-only scanner (no `TX_EN` or `WritePayload` call in the file).

### Notes and caveats

- **MJXQ H26D / H26WH CRC:** the code looks like it sends with no nRF CRC. The older MPM sent a 2-byte nRF CRC. Treat this as [?] and accept either.
- **Optional telemetry:** the `*_HUB_TELEMETRY` blocks are built in by default for most protocols, so a model that answers is likely, but not certain [?].
- **Fixed IDs:** WPL and UDIRC define `FORCE_*_ORIGINAL_ID` unconditionally. Every MPM running these protocols sends the same IDs and channels, which makes them easy to fingerprint.
