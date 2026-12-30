# XN297 link at 2462 / 2468 MHz (OLEE captures, 2026-12-16)

Captures: signal-vault `2026-12-15/pluto/2440MHz_OLEE_*` (29 snapshots, folder label wrong). The library called the
bursts "XN297-like (toy drone)", partial, with a 5-byte address whose first byte changed between packets.

What the bursts are (`bits.py` dumps the raw 1 Mb/s bits):
- ~407 µs: a ~200 µs lead-in (narrow, ~70 kHz offset, almost unmodulated), then GFSK 1 Mb/s starting with the
  XN297 prefix 0x710F55 (0 bit errors in every burst) and ~190 data bits;
- one burst per 34 ms snapshot, mostly 2461.93 MHz, sometimes 2468.08 MHz (the same address: one device hopping).

CRC (the XN297 CRC-16 0x1021, init 0xB5D2 over the scrambled on-air bytes, XOR a length constant):
- with 19 CRC-covered bytes, 8 packets with different payloads give the same residual **0x3917**. That is the
  length constant; chance agreement is negligible. The other lengths give random residuals.
- the 5th on-air byte changes between packets, so the address is **4 bytes**: 50367094. The payload is 15 bytes,
  bit-reversed and de-scrambled, e.g. 58 7b 03 02 e6 01 82 80 80 80 28 30 00 00 dc. The 0x80 bytes look like
  centred sticks and byte 0 toggles bit 7, but the payload protocol is not identified.
- the constant does not follow from the scramble table under the models tried (crc of the table, init 0 / B5D2), so it
  is kept as a measured table entry (`xn297.CRC_XOR`), not derived.

Library change (Python + C++): a packet that meets the constant is "XN297 link (CRC ok)", status success, with the
address and payload. In the 8 snapshots checked, every XN297 burst now verifies, including one at 2468 MHz.
