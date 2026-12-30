# 922.67 MHz GFSK packet, D_20251006-142803 (2026-12-09)

Capture: `~/Downloads/tmp/tmp/D_20251006-142803/D_20251006-142803.sigmf-data`. Details:
- cf32, 61.44 MSps, fc 915 MHz, 2,000,000 samples (32.6 ms), 2025-10-06 08:58 UTC;
- heavy ADC clipping: 18 % of samples at full scale;
- LTE B8 Vodafone Idea PCI 48 at 940.8 MHz is in the same capture, so it was recorded in India.

The scripts here are scratch copies. Their input paths are hard-coded.

## What the library said (before)
- **"sik like", conf 0.6, no decode:** 192 kb/s, deviation 52 kHz, at 922.658 MHz. The candidates were XBee-PRO 900HP and SiK 192k.
- **"unknown" 3.9 MHz and 1.9 MHz bursts:** at the same times as the packets. These are clipping splatter of the saturated packet.
- **"TETRA-like carrier" at 914.998 MHz:** this is the capture centre (DC/LO). Probably a receiver artefact, not TETRA.

## Measured from the IQ
- **Burst:** 25.55–28.91 ms (3.36 ms). A second burst starts at 32.05 ms and is cut off by the end of the block.
- **Tones:** −58 / +82 kHz, so the carrier is 922.672 MHz and the deviation is ±70 kHz.
- **Bit rate:** 64.0 kb/s (63.99 measured), not 192. The deviation index h ≈ 2.
- **Frame (MSB first):**
  - preamble 0101… (88 bits) + sync **0x2D 0xD4**;
  - then `00 19 | 07 | 00 e3 5f 6f 03 00 00 04 | 10 98`.
- **CRC:** CRC-16 poly 0x8005, init 0, not reflected (the Si443x/Si446x "CRC-16 IBM, seed 0"). It covers bytes 0–10 and **matches** 0x1098.
- **No whitening:** the bytes are raw. PN9 de-whitening gives garbage.

## Against SiK (ArduPilot/SiK master, BSD-2; radio_443x.c, radio_446x.c, tdm.c, main.c, parameters.c)
Matches:
- the default AIR_SPEED is 64;
- the 915 MHz table gives deviation register 0x66 × 625 Hz = 63.75 kHz at 64 kb/s (h ≈ 2);
- the sync is 2D D4 (Si446x property b4 2b, LSB-first);
- the CRC-16 seed is 0;
- the 2-byte header is written as `netid>>8, netid&0xFF` = `00 19`, and NETID 25 is the default;
- the 915 MHz band is 915–928 MHz;
- the TDM trailer is 2 bytes (window:13, command, bonus, resend).

Does not match stock SiK:
- **Whitening:** stock SiK enables it on both chips (Si443x reg 0x70 = 0x0D; Si446x "whitening compatible with Si1000"). This packet is not whitened.
- **Preamble:** 88 bits here, against the stock 16 nibbles (64 bits).
- **Length:** the length byte says 7, but 8 bytes come before the CRC.
- **Frequency grid:** with NETID 25 and default 50 channels the grid is
  `915 MHz + 125 kHz + (rand*625 % 250 kHz) + k*250 kHz`. 922.672 MHz is off it by 41 kHz (32-bit arithmetic) or 109 kHz (16-bit SDCC arithmetic), far more than the ppm error. So either MIN/MAX_FREQ/NUM_CHANNELS were changed, or this is not stock SiK.

Verdict: a Si443x/Si446x-family packet-handler FSK link, with SiK-style framing (2-byte header 0x0019, length, CRC-16 IBM seed 0), at 64 kb/s in 915–928 MHz. It is "SiK-like" until more packets show the hop grid and the whitening and length question is resolved.

## Recipe (generic, for any chip packet handler)
1. **Bit rate:** demodulate FM, then take the bit rate from the transition timing at the *lowest* rate consistent with every run length. Harmonic traps: 2× and 3× the rate.
2. **Preamble:** 0101… or 0x55/0xAA.
3. **Sync word:** match it against a table of chip defaults and known protocol syncs, for example:
   - Si443x/Si446x 2DD4;
   - CC1101 D391;
   - SX127x FSK configurable;
   - nRF905;
   - RFM69 default 0x2D 0x?? (network id).
4. **Bytes:** after the sync, try every header/length layout, whitening off / PN9 (CC1101/Si/SX variants), and the CRC-16 family (IBM/CCITT, seeds 0/FFFF, reflected or not). Accept only on a CRC match.
5. **Identify:** combine the CRC variant, header semantics, the rate/deviation table and the band/channel grid to name the chip family and firmware.

## Update: 3 captures (142803, 142804, 142807) — `decode64.py`
Rate fixed at 64 kb/s with transition tracking. The **CRC is sent low byte first** (Si446x "invert order of CRC bytes").
The 5 complete packets all pass CRC-16 (0x8005, init 0):

| capture | t (ms) | f (MHz) | after sync | CRC |
|---|---|---|---|---|
| 142803 | 25.56 | 922.6715 | `00 19 07 00 e3 5f 6f 03 00 00 04` + `10 98` | ok |
| 142804 | 26.27 | 925.6255 | `00 19 03 00 d0 1e 0b` + `ea 72` | ok |
| 142807 | 3.58 | 917.3652 | `00 19 07 00 e5 4f 1c 03 00 00 09` + `44 08` | ok |
| 142807 | 10.19 | 917.3656 | `00 19 03 00 34 1d 0a` + `3f f5` | ok |
| 142807 | 14.47 | 917.3627 | `00 19 03 00 30 1c 49` + `e6 72` | ok |

Cut off by the block end: 142803 at 32.06 ms and 142804 at 30.62 ms (header `00 19` seen).

Layout:
- `00 19` is the header (NETID 25), the same in every packet.
- `LEN` takes only two values, 3 and 7.
- Then come LEN+1 bytes. The first of them is always `00`.

If the last 2 bytes are a SiK TDM trailer (little-endian; window:13, command, bonus, resend):
- 0x0B1E, window 2846;
- 0x0A1D, window 2589;
- 0x491C, window 2332 with bonus=1;
- 0x0400, window 1024;
- 0x0900, window 2304.

In 142807 the two len-3 packets are 4.28 ms apart, and their window values differ by 257 × 16 µs = 4.11 ms. This fits a countdown, but it is not proven.

Hops: one channel per capture: 922.67, 925.62 and 917.36 MHz. The best-fitting spacings are a multiple of about 98.3 kHz (196.7, 295.0, 590.0 kHz), with ±2.5 kHz residual. Stock SiK grids (13 MHz/(N+2), with or without the Si443x 10 kHz step) do not fit within 3 kHz. More hops are needed.

Within a capture the packets repeat every ~4.3–6.6 ms on one channel. The dwell is > 13 ms, consistent with a TDM window rather than a per-packet hop.

Library on these captures:
- **142804:** "sik like", 64 kb/s, correct.
- **142807:** "sik like" at 907.9 MHz with 128 kb/s. Wrong: the real link is at 917.36 MHz.
