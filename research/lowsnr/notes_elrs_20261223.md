# ExpressLRS 2.4 GHz, 2026-12-23 captures: every packet, control vs telemetry, low SNR (agent "elrs_20261223")

Data: `signal-vault-data/captures/2026-12-23/pluto/2440MHz_EXPRESSELRS_*` (Pluto, 61.44 MSps, fc 2440 MHz, 2 M samples).
At the user's request, before/after runs, AWGN sweeps and testdata use ONE capture per folder
(`bench/elrs_20261223/ten.txt`); the independent ground truth was run on all 659 captures before that request.
Bench: `bench/elrs_20261223/` (gt.py LoRa finder, fsk_gt2.py FSK finder, oracle.py, gt_report.py, compare.py,
awgn.py, guided_test.py, crop.py; outputs gt_packets.jsonl, ten_*.jsonl, awgn_*.jsonl, parity.log).

## Captures used (one per folder) and the real air mode
One binding throughout: UID4 0x23, UID5 0xF0 (FSK sync word 0xF023; every LoRa CRC seed's high byte 0x27 = UID4 ^ 4).

| folder label | capture used | real air mode (evidence) | TLM ratio seen |
|---|---|---|---|
| 100HZ_CONTROL (gain 49) | `..._131647_183` | **50 Hz** (SF8 / 812.5 kHz, OTA4, 20 ms), NOT 100 Hz | none seen (see below) |
| 100HZ | `..._130855_229` | 100 Hz Full (SF7, OTA8 13 B, CR LI 4/8, 10 ms), Gemini | 1:2 |
| 150HZ | `..._130835_963` | 150 Hz (SF7, OTA4, 6.667 ms), Gemini TX and RX | 1:2 |
| 250HZ | `..._130757_044` | 250 Hz (SF6, OTA4, 4 ms) | 1:2 |
| 333HZ | `..._130736_173` | 333 Hz Full (SF5, OTA8, 3.003 ms) | 1:2 here; sparse (>= 1:8) in earlier captures |
| 500HZ | `..._130134_419` | 500 Hz (SF5, OTA4, CR LI 4/6, 2 ms), Gemini | no telemetry in 56 captures |
| 50HZ (gain 70) | `..._130928_405` | 50 Hz (SF8, OTA4); SYNC rate_enum 21 = RATE_LORA_2G4_50HZ | SYNC: 1:2 and 1:4 |
| 50HZ (gain 49) | `..._131104_916` | 50 Hz (as above) | — |
| BK250 | `..._132527_691` | **FSK** 300 kb/s, 1 kHz air rate (LR1121 K family); DK250 vs DK500/K1000 not provable (no SYNC in 20 captures) | 1:2 |
| BK500 | `..._132447_983` | **FSK DVDA 500 Hz (DK500)**: SYNC rate_enum 35 | SYNC 1:64 early, 1:2 from 13:24:47 |

"BK" is not FLRC / DejaVu FLRC: no 0.65 / 1.3 Mb/s FLRC anywhere; both folders are the LR1121 FSK modes.

**100HZ_CONTROL (the user was not sure it is controller-only):** it holds 50 Hz packets (SF8), not 100 Hz. All 16
CRC-verified packets (of 35 captures, about one in-band packet per 32 ms capture) are the handset's: RC-data content,
on the handset's slot grid where two packets allow the check, and at least one even-slot packet is RC data, so the
ratio was not 1:2. No telemetry packet was found (0 of 16 verified + 7 weak unverified bursts). At the 50 Hz default
1:16 about 2-3 telemetry packets would be expected in this folder: probably controller alone (receiver off or out of
range), moderate certainty only (few packets per capture).

## Ground truth (independent of the library)
- LoRa: per-channel dechirp of the FFT-channelised block (1.625 MSps per ELRS channel), preambles by >= 4 equal-bin
  symbols or an 8-symbol non-coherent sum (Gamma(8) threshold 37 = ~0.01 false peaks / SF / capture), SFD timing/CFO
  split with fractional bins, payload values on the aligned grid; decoded with the bench-verified LI layout; verified
  by the known UID (CRC seed = 0x27F0 ^ nonce). 659 captures: LoRa 2,280 verified packets (Gemini copies merged), FSK 3,080.
- Roles by the slot schedule (telemetry iff N % TlmDenom == 0) with TlmDenom solved per capture from timing (handset
  packets on the grid +-2 us, receiver off it), packet content (link statistics / data) and SYNC packets.
- Timing measured: receiver offset from the handset's grid: 100 Hz Full -1816 us, 150 Hz -231, 250 Hz -127, 333 Hz
  Full -98 (5-95 %: -55...-133), FSK -10 (inside the handset's +-5 us).

## Library, before -> after (Python; ten captures; GT = CRC-verified packets, Gemini copies merged)

| folder | GT | detected | decoded | role right (of GT-known) |
|---|---|---|---|---|
| 100HZ_CONTROL | 2 | 2 -> 2 | 2 -> 2 | 2 -> 2 |
| 100HZ | 3 | 3 -> 3 | 3 -> 3 | 3 -> 3 |
| 150HZ | 5 | 5 -> 5 | 5 -> 5 | 5 -> 5 |
| 250HZ | 8 | 7 -> 8 | 7 -> 8 | 7 -> 8 |
| 333HZ | 11 | 11 -> 11 | 11 -> 11 | 11 -> 11 |
| 500HZ | 16 | 16 -> 16 | 16 -> 16 | 16 -> 16 |
| 50HZ (g70) | 2 | 2 -> 2 | 2 -> 2 | 2 -> 2 |
| 50HZ (g49) | 2 | 2 -> 2 | 2 -> 2 | 2 -> 2 |
| BK250 | 29 | 20 -> 28 | 0 -> 28 | 0 -> 28 |
| BK500 | 31 | 23 -> 29 | 0 -> 29 | 0 -> 29 |
| **total** | **109** | **91 -> 106** | **48 -> 106** | **48 -> 106, 0 wrong** |

An earlier 40-capture subset (4 per folder) gave the same picture: 333 Hz unknown roles 11 -> 1 (timing rule),
BK250 / BK500 decoded 0 -> 68 / 0 -> 95 with every role right. "Wrong payload" flags in 150 / 250 Hz are not errors: a
Gemini receiver sends two different CRC-valid telemetry buffers on the pair channels in the same slot.

## Low SNR (AWGN on the ten captures, per-packet in-band SNR of the stronger copy; >= 90 % threshold)

| mode | detect before -> after | decode before -> after | role | target (targets.md) |
|---|---|---|---|---|
| SF5 812.5k | about -4 -> -4 dB | -3 -> about -4 dB (-6..-3 dB bin: 22 % -> 70 %) | = decode | demod -2.5: met |
| SF6 812.5k | noisy (n small) | -6..-3 bin 57 % -> 71 % | = decode | -5: about 2 dB short |
| SF7 812.5k | about -7 dB | -3 -> about -6.5 dB (-9..-6 bin: 71 % -> 86 %) | = decode | -7.5: ~1 dB short |
| SF8 812.5k | about -10 dB | about -10 dB (unchanged) | = decode | -10: met |
| FSK 300 kb/s | +12 -> +10 dB | none -> about +10 dB | = decode | ~+5 dB (ELRS GFSK): 5 dB short |

Guided FSK search alone (UID known, `guided_test.py`): decodes 6-9 dB packets 6/6, 3-6 dB 2/5; below +3 dB the
discriminator preamble correlation is the limit. Noise-only (6 blocks x 2 M samples, full rc_link): 0 ExpressLRS /
LoRa packets. Extra (non-GT) emissions in the AWGN runs: 29 before = 29 after.

## Speed (per 2 M-sample block, 2 threads; machine shared)
- Python rc_link: 15.4 s -> 15.0 s mean on the ten captures (11-22 s). The FSK path dominates (profile: `_refine_local`
  10 s, local FFTs, fsk_scan median filter 2.2 s); LoRa 2.6 s; the new FSK decoder costs ~1 ms per burst and the guided
  search ~0.3 s only when an FSK packet decoded. **Not improved; open.**
- C++ si_analyze --enable rc_link: 4.7-8.5 s per capture (after; no before binary kept). Parity crops: C++ 1.3-6 s vs
  Python 3.6-16 s.

## Code changed (rc_link only; Python + C++ ported together)
- `python/.../rc_link/elrs.py`, `c++/.../elrs.{hpp,cpp}`: fsk2g4_* (layout, FEC, whitening, decode, check).
- `detector.py` / `detector.cpp`: FSK hook (fsk.cpp in C++), `_elrs_fsk_guided`, `_elrs_fsk_link`, `_elrs_timing_roles`,
  soft flags in link decodes, `_one_candidate` / `_elrs_ota_ok` / Gemini ignore soft candidates.
- `detector.py` / `lora.{hpp,cpp}`: walk soft metrics (`pay_soft`, `SOFT_SYMS` 64), `_elrs_fixed_length`, soft
  candidates in `_elrs_ota` (`SOFT_MAX_FLIP_FRAC` 0.25).
- `lora_phy.py` / `lora_phy.{hpp,cpp}`: `decode_li_soft`, `li_bit_llrs`, `_li_code`.
- `plugin.py` / `plugin.cpp`, `models.py` / `models.cpp`: elrs_gfsk summary (`sync_packets` = SYNC count, `packets`,
  roles), model evidence text.
- Tests: `python/tests/test_elrs_fsk2g4.py` (5), `c++/tests/unit/test_elrs_fsk2g4.cpp` (5) on
  `c++/tests/vectors/elrs_fsk2g4/` (gen_elrs_fsk2g4.py); `c++/tests/vectors/rc_more/cases.json` regenerated (summary).
- READMEs: rc_link Python + C++. `bench/lowsnr/cases.json`: 7 cases.
No core / schema / pipeline change. Core change suggested (not made): carry a link's UID5 / TLM ratio across blocks
(StreamAnalyzer / tracker) so a SYNC or FSK sync word seen once fixes every later LoRa packet's nonce and role.

## Checks
- Python: ELRS + rc_link-related tests 155 + 149 passed (incl. test_modularity); pyflakes clean on changed files.
- C++: si_tests ELRS / rc_link / LoRa / FSK / BLE / ESB / FLRC / rc_more selection 69 / 69 cases, 9,439 assertions;
  check_modularity 0 violations.
- Parity `--receivers rc_link --refresh`: 13 / 13 inputs identical (7 new crops + LIVE_ELRS_2G4_2440MHz,
  DUAL150_2G4, DUAL150_915, GEMINI, OTA8_CUT, OTA8_LINK); rc_link 90 / 90, energy 221 / 221.

## Doc text to merge

README.md signal table, ExpressLRS row (append): "2.4 GHz FSK modes (LR1121 K1000 / DK500 / DK250, 300 kb/s):
every packet decoded (sync word = UID5 / UID4, Hamming(7,4) interleaved OTA4, LR11xx whitening; measured
2026-12-23), roles from the exact slot nonce; receiver telemetry also told by its timing (off the handset's slot grid:
100 Hz Full -1.8 ms, 150 Hz -0.23 ms, 250 Hz -0.13 ms, 333 Hz -0.1 ms); soft-decision long-interleaving decode
verified by the link (SF5 decodes to about -4 dB, SF7 to about -6.5 dB, SF8 -10 dB in-band)."
Limitations: "ExpressLRS FSK decodes need about +10 dB in-band (5 dB short of the ELRS figure); a Gemini receiver's two
telemetry buffers differ per channel; DK250 / DK500 / K1000 are told apart only by a SYNC packet; rc_link still takes
11-22 s (Python) / 5-8 s (C++) per 2 M-sample 2.4 GHz block (FSK path)."

ROADMAP change-log: "2026-12-23 ExpressLRS 2026-12-23 captures: real air modes per folder (100HZ_CONTROL = 50 Hz;
BK = LR1121 FSK, BK500 = DK500), FSK packets decoded + roles (0 -> 57 of 60 on two captures), receiver-timing roles,
fixed-length + soft LI decode; ten captures 48 -> 106 / 109 decoded, roles 106 right / 0 wrong; Py + C++ (parity 13/13,
vectors/elrs_fsk2g4); open: FSK low SNR (+10 dB), rc_link speed."

c++/README.md rc_link row: "2026-12-23: ExpressLRS FSK 2.4 GHz decode + guided search + roles, receiver-timing roles,
fixed-length read, soft LI decode (== python on vectors/elrs_fsk2g4; parity 13/13 on the ELRS inputs)".

testdata/README.md rows (all: 2440 MHz, Pluto, 2026-12-23 signal-vault capture, crop of the 2 M-sample file noted in
the meta's custom:comment, ci16 as captured, no receiver_ppm; UID4 0x23 / UID5 0xF0):
| `LIVE_ELRS_500HZ_SF5_2440MHz` | crop 0-9.5 ms of `EXPRESSELRS_500HZ_20261223_130134_419` | ExpressLRS 500 Hz (SF5, OTA4, CR LI 4/6, 2 ms), Gemini pairs; 5 slots (nonces 72-76), all handset | rc_link: 11 ExpressLRS LoRa emissions, 10 CRC-verified (link), all control |
| `LIVE_ELRS_333FULL_SF5_2440MHz` | crop 0-14 ms of `..._333HZ_20261223_130736_173` | 333 Hz Full (SF5, OTA8), TLM 1:2: nonces 0-4, even = receiver | 5 verified; 3 telemetry (certain), 2 control |
| `LIVE_ELRS_250HZ_SF6_2440MHz` | crop 1-19.5 ms of `..._250HZ_20261223_130757_044` | 250 Hz (SF6, OTA4), TLM 1:2, receiver -127 us off grid | 6 verified; 3 telemetry (high), 3 control (certain) |
| `LIVE_ELRS_150HZ_SF7_2440MHz` | crop 0-26 ms of `..._150HZ_20261223_130835_963` | 150 Hz (SF7, OTA4), TLM 1:2; Gemini receiver sends two telemetry buffers | 8 verified; 4 telemetry (high), 4 control |
| `LIVE_ELRS_50HZ_SF8_SYNC_2440MHz` | crop 20-32.5 ms of `..._50HZ_20261223_131107_604` (gain 49) | 50 Hz (SF8): one SYNC packet (rate_enum 21) | 1 SYNC, CRC verified by its own UID |
| `LIVE_ELRS_FSK_DK500_SYNC_2440MHz` | crop 21-31 ms of `..._BK500_20261223_125911_418` | FSK DVDA 500 Hz (DK500, SYNC rate_enum 35, TLM 1:64), nonces 218-229 | 9 elrs_gfsk decoded, link-verified, control certain (SYNC) |
| `LIVE_ELRS_FSK_TLM2_2440MHz` | crop 0-8 ms of `..._BK500_20261223_132447_983` | FSK 1 kHz air rate, TLM 1:2: link statistics in even slots | 10 elrs_gfsk, 8 verified; 3 telemetry (high), 5 control (certain) |
