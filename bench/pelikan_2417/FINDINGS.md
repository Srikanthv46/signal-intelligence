# Unidentified 2.4 GHz hopper in 20260421-132118 = Pelikan RC (A7105), 2026-12-19

Input: `~/Downloads/tmp/tmp/20260421-132118.sigmf-data` (cf32, 61.44 MSps, fc 2420 MHz, 2,000,000 samples,
2026-04-21 07:51 UTC, device unknown). Regression copy: `testdata/live/LIVE_PELIKAN_2417MHz`.
Bench script: `bench.py` (bits and decoded packets from the testdata).

## Input fault
The file's I channel has a +0.5 offset: I spans [-0.003, 1.0] with mean 0.499, Q has mean 0.018, and both have a
standard deviation of about 0.07. About 96 % of the power sits at DC, which comes from the export or conversion. The
library trusts its input, so the analysis used a copy with the mean subtracted, and nothing else changed. The values
are not clipped: one sample reaches the extremes. The tool that wrote the file should be fixed.

## What the hopper is
1. Measured: four 836 µs constant-envelope bursts, each 7.98 ms after the previous one.
   - 5.66 / 13.64 / 21.62 ms on 2417.0 MHz; 29.60 ms on 2407.0 MHz.
   - The 21.62 ms burst lies under a Wi-Fi OFDM burst.
   - 2-FSK; a transition line at 250.0 kHz gives 250 kb/s; deviation about ±190 kHz; 99 % bandwidth 0.75 MHz.
   - Carriers sit on an exact 1 MHz grid (2400 + 0.5 ch MHz, A7105 channels 34 and 14).
2. Bits:
   - 15 ramp bits, then 4 × 0xAA, then the 32-bit word 0x06230623.
   - The first byte-aligned reading gave 0x0C460C46, the same word one bit late.
   - The repeated 16-bit half first suggested a TI CC2500 doubled sync. No CC2500 protocol has 2-FSK at 250 kb/s with
     ±190 kHz on a 1 MHz grid. Hitec (MSK, 300 kHz grid) and FrSky ACCESS (125 kb/s) are ruled out.
   - No standard nRF24 ESB CRC-16 or blind CRC-8/16 fits.
3. Match: 0x06230623 is the AMICCOM A7105 ID code of the Pelikan protocol in the DIY-Multiprotocol project
   (`Pelikan_a7105.ino`, GPL, read as a reference only; nothing copied). That source also gives
   `PELIKAN_PACKET_PERIOD 7980` µs, the period we measured.
4. Decode: every packet is a 15-byte Pelikan Pro / Lite channel packet.

   | bytes | meaning |
   |---|---|
   | 0 | 0x15 |
   | 1, 7, 12, 13 | TX ID |
   | 2–5 | four 10-bit channel low bytes |
   | 6 | the channels' top 2 bits |
   | 8 | sum of bytes 0–7 |
   | 9 | 0x00 (channels 1–4) / 0xAA (channels 5–8) |
   | 10 | hop index |
   | 11 | packet counter |
   | 14 | sum of bytes 0–13 |

   Both sums pass on 4/4 packets, with 0 ID-code bit errors.

| t (ms) | MHz | A7105 ch | packet | channels | hop | counter |
|---|---|---|---|---|---|---|
| 5.66 | 2417 | 34 | 150002001bfea922fb000a02af6415 | ch1–4 514 / 512 / 539 / 510 | 10 | 2 |
| 13.64 | 2417 | 34 | 150000000000aa22e1aa0a03af648c | ch5–8 512 | 10 | 3 |
| 21.62 | 2417 | 34 | 150002001bfea922fb000a04af6417 | ch1–4 as above | 10 | 4 |
| 29.60 | 2407 | 14 | 150000000000aa22e1aa0b00af648a | ch5–8 512 | 11 | 0 |

- TX ID 0022af64.
- The counter runs 2 → 3 → 4 → 0 while the hop index moves 10 → 11, so it hops every 5 packets: **Pelikan Pro**.
  Lite hops every packet, every 18 ms.
- Channels range 153 / 512 / 871 for −100 / 0 / +100 %. The sticks are near centre, with ch3 at +7.5 %.
- The link is one-way: the transmitter sends every packet.

## Library (Py + C++, 2026-12-19)
- `rc_link/pelikan.py` / `pelikan.cpp`: ID-code search, packet parse (channels / SCX24 / bind) and sum checks.
  - Label `pelikan`, "Pelikan RC (A7105)"; `fields.pelikan`; model block "Pelikan".
  - Technology `pelikan` (technologies.json 1.19).
- Gate:
  - burst 0.55–1.1 ms, 0.4–1.1 MHz wide, 2400–2484 MHz, measured deviation 40–280 kHz;
  - no symbol-rate gate: the estimate read 0.25 / 0.37 / 1.0 MBd on these packets, and a mostly-zero payload
    measures about 65 kHz of deviation;
  - the burst's `symbol_rate` feature is the nominal 250 kb/s (`symbol_rate_measured` kept).
- Before: 2 "unknown" (BPSK-like) boxes at 2406.9 and 2416.9 MHz. After: 2 "Pelikan RC (A7105)" `success`,
  10 signals.
- Checks:
  - pytest `tests/receivers/test_pelikan.py` 4/4;
  - full pytest suite passes;
  - si_tests 214/214 incl. `test_pelikan` (vectors/pelikan);
  - parity identical on `LIVE_PELIKAN_2417MHz` (10/10).
- Run time: one slice and one demodulation per qualifying burst.
  - `pelikan.try_decode` takes 0.3 ms per burst: 4 calls, 1.2 ms in total.
  - Python rc_link `detect` on the whole capture takes 6.1–6.2 s (3 runs).
  - Whole capture with all receivers: Python 29.9 s, C++ 20.7 s (parity run).

## Open
- Pelikan Lite switches to a per-transmitter ID code after binding; that ID is not known, so it is not detected.
- The hop table derived from the TX ID is not implemented; only the A7105 channel is reported.
