# OLEE2 2440 MHz captures (2026-12-15, Pluto, 61.44 MSps, 40 dB) — findings 2026-12-17

Data: `signal-vault-data/captures/2026-12-15/pluto/2440MHz_OLEE2_Height0m_Distance0m_ControllerDist0m_Gain40dB_BW61.44MHz`
(35 snapshots). The folder label is wrong and was ignored.

## What is in the air (measured from IQ)
- ESB-like 2 Mb/s GFSK link, ~44 dB: a 0.3 ms packet every 1 ms plus short 0.1 ms replies, ~20 ms on 2426 MHz then
  ~20 ms on 2450 MHz (as `LIVE_ESB2M_2440MHz`).
- FlySky AFHDS 2A hops (2413–2467 MHz) and an XN297 link (CRC ok), as in the OLEE captures.
- Bluetooth: BLE adverts at 2426 MHz (57 dB), BR/EDR piconets LAP E52CDC / 7225D0, and a **BLE connection**
  (new, below).
- Receiver artifacts: IQ images (2454 / 2430), 2nd-order products, spur 40 × 61.44 = 2457.6 MHz, own spur 2430.000 MHz,
  DC at 2440 MHz.

## BLE connection (new decoder `rc_link/ble_conn.py`, Py + C++)
Two 1 Mbaud bursts on 2422 MHz (data channel 9) at 23.40 / 23.62 ms of snapshot 152832_270, 80 / 100 µs, 134 µs apart
(T_IFS 150 µs): preamble + access address 0x50654AAD + empty PDUs (LLID 1, NESN 0 → 1). The CRCInit, recovered from
each packet by running the CRC-24 backwards, is the same, 0xADF3B1 (chance ~2^-24). In the full run the same
(access address, CRCInit) is verified in 10 of 35 snapshots on 8 data channels (2412–2448 MHz). The library only
knew advertising packets, so these were "unknown" (33 dB box) or "Bluetooth (BLE/BR)-like".
Testdata: `testdata/live/LIVE_BLE_CONN_2440MHz`.

## Other fixes (Python + C++)
1. **ESB link at 2450 MHz not decoded:** its skirts kept the scan component 3.12 MHz wide (limit 3 MHz) up to the
   1000 × k_sigma threshold; a 10000 × level gives the 2.6 MHz core (`fsk_scan`). 20 packets now decode there.
2. **ESB skirts as unknowns** (±2 MHz, 7–10 dB, only during its packets): the energy-share absorb now uses a band
   margin of one signal width for a receiver signal ≥ 15 dB stronger than the box.
3. **Image of two sources:** a 2454 MHz box mirrored both the ESB link and the BLE adverts at 2426 MHz; it is an image
   when each of its bursts overlaps one of them.
4. **Real packets flagged as 2nd-order products** (side effect of fix 1): AFHDS 2A / XN297 packets 1 MHz off the
   product spot of the 1 ms-periodic ESB link. A copy carries its source's packets, so a packet decoded (`success`)
   under another protocol is never its product.

## Counts (35 snapshots)
| | before | after |
|---|---|---|
| signals | 730 | 697 |
| unknown (+ band-edge unknown) | 172 + 11 | 129 + 11 |
| FlySky AFHDS 2A (CRC ok) | 125 | 128 |
| XN297 link (CRC ok) | 22 | 24 |
| ESB-like link entries | 62 | 64 |
| Bluetooth LE connection (verified) | 0 | 12 |
| "Bluetooth (BLE/BR)-like" | 15 | 5 |
| IQ images | 64 | 70 |
| Python run time, median per snapshot | 44.0 s | 46.7 s (all receivers +7–9 %, including untouched ones: machine load) |

## Left open
- 33 DC unknowns at 2440 MHz and 9 own-spur lines at 2430 MHz (need `receiver_ppm`).
- 6 wide (~9 MHz) whole-capture boxes at the 2466 MHz band edge (Wi-Fi ch 12/13 traffic, not confirmed).
- Weak short (< 5 ms) unknowns, mostly 6–10 dB: not examined one by one.
- LE 2M / Coded data packets, the connection's hop pattern.
- Full testdata regression + parity for the scan / artifact changes.
