# FlySky AFHDS 2A, live (OLEE captures, 2026-12-16)

Captures: signal-vault `2026-12-15/pluto/2440MHz_OLEE_*` (29 snapshots, folder label wrong). `extract.py` dumps the
coded bits after the A7105 ID code of every burst rc_link finds.

- PHY: 500 kb/s GFSK ±186 kHz, 32-bit preamble, ID code 0x5475C52A; burst ≈ 1295 µs = 64 + 560 bits.
- FEC: (7,4) Hamming per nibble, high nibble first, data bits first: d3 d2 d1 d0 p0 p1 p2 with p0 = d3^d2^d1,
  p1 = d2^d1^d0, p2 = d3^d2^d0 (found as the systematic linear map fitting the code words; layout "a7105").
- CRC-16: poly 0x1021, MSB first, init 0x1D0F (CRC-16/AUG-CCITT) over the 38-byte payload, big-endian (with the ID
  in front, init 0xBE5B is equivalent). One corrupted packet had to be excluded before the search converged.
- Packets: 0x58 sticks, TX ID 1bb24477, RX ID 75e3b241, 14 channels uint16 LE (low 12 bits = µs):
  1499 1499 1476 1502 1000 1000 1500 ×8; the high nibble of channel 14 counts. An 0xAA receiver telemetry
  packet passes the same CRC. Packets every ~3.85 ms; hop channels 2413.6–2467.1 MHz.
- Library (Python + C++): this convention is tried first and reported as verified; the old candidate conventions
  stay as fallbacks. Run on all 29 snapshots: 131 hops "FlySky AFHDS 2A (A7105)" success, 49 ID-only (bit errors).
- Testdata: `testdata/live/LIVE_AFHDS2A_2440MHz` (= OLEE_20261215_152639_483).
