# HOLI 2440 MHz captures (2026-12-15, Pluto, 61.44 MSps, 40 dB) — findings 2026-12-17

Data: `signal-vault-data/captures/2026-12-15/pluto/2440MHz_HOLI_Height0m_Distance0m_ControllerDist0m_Gain40dB_BW61.44MHz`
(19 snapshots). The folder label is wrong and was ignored.

## What is in the air (measured from IQ)
- SX1280 FLRC 1.3 Mb/s FHSS data link in all 19 snapshots; hop channels 2423.4, 2428.4, 2432.4, 2446.5, 2450.5,
  2461.5, 2466.5 MHz (CRC-32 0xF4ACFB13, as `LIVE_FLRC_1M3_2440MHz`).
- BLE adverts at 2426 MHz, ~60 dB (the ADC clips near 100 dB): IQ image at 2454 MHz, 2nd-order products at 2412 and
  2468 MHz (fc ± 2 × offset).
- Wi-Fi frames on ch 6 (and ch 12).
- A weak 15 kHz CP-OFDM (Tu 66.7 µs) at 2426 MHz, −1 to +6 dB: real by the blanked-CP test (z ≥ 5), not identified.
- Own spurs at 2430.000 / 2460.000 MHz (integer-MHz grid: flagged only with `receiver_ppm`), and the DC rise at 2440.
- Weak (0.4–2.7 dB) "OFDM hopping RC uplink-like" hops at 2429 / 2436 MHz: not verified.

## What went wrong, and the fixes (Python + C++, parity 4/4 identical)
1. IQ image rule needed 60 % overlap of the weak (stretched) box → a mirrored centre on the source also counts
   (`detect/artifacts.py`). The 2454 image is now flagged.
2. The energy detector stretched a 0.44 ms Wi-Fi frame into 3.8 ms boxes ("Wi-Fi OFDM-like", a false 12.3 Mchip PSK)
   → energy-share absorb: ≥ 90 % of the box's above-floor power inside receiver signals (`analyze._energy_share`).
3. rc_link `fsk_scan` rejected the FLRC 2428.4 MHz hop because the clipped BLE advert sat in its lower flank → a busy
   flank rejects only if the 0.4 MHz guard is busy too. FLRC at 2428.4 decoded 0 → 9 times; 2423.4 found.
4. digital_vtx weak-link path took its SNR from others' strong bursts (2426 OFDM reported at 44 dB) and reported a
   "link" at the FLRC 2446.5 channel made of the FLRC bursts → SNR from samples ≤ 100 × median, and a CP check with
   the strong bursts blanked (z ≥ 5) (`blind._cp_z_blanked`).
5. Products / images whose bursts were each smeared by the detector: accepted when every burst overlaps a source
   burst (`_each_overlaps`), which keeps the 2412 / 2468 products.

## Counts (19 snapshots)
| | before | after |
|---|---|---|
| signals | 222 | 209 |
| unknown | 65 | 37 (2430 spur 11, 2440 DC 10) |
| FLRC decoded (success) | 56 | 61 |
| IQ images / 2nd-order products flagged | 12 / 25 | 22 / 32 |
| "Wi-Fi OFDM-like" stretched boxes | 7 | 2 |
| false PSK | 1 | 0 |
| OFDM link entries | 10 | 7 (5 weak at 2426; 2 still at 35–42 dB SNR, see below) |
| Python run time, median per snapshot | 44.4 s | 42.3 s |

## Left open
- Own spurs 2430 / 2460 MHz stay "unknown" unless `receiver_ppm` is given (by design).
- DC-rise unknowns at 2440 MHz.
- The weak 15 kHz OFDM at 2426 MHz and the weak OFDM hops: unconfirmed.
- 2 OFDM link entries (2425.9 MHz at 42 dB, 2430.8 MHz at 35 dB) still carry the BLE / spur strength: they come from
  the segmented digital_vtx path, which the SNR fix did not touch. 2 "Wi-Fi OFDM-like" boxes (2431, 2444 MHz) remain.
- Full testdata regression + parity for these changes (the flank change adds FSK candidates on Phantom 4).
