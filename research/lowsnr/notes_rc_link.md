# Low-SNR work: rc_link (LoRa / ExpressLRS, FlySky AFHDS 2A, Pelikan, FSK scan speed) — agent "rc_link"

Status and doc text for the coordinator to merge into README.md / ROADMAP.md / c++/README.md. SNR is in-band (the
harness definition, bench/lowsnr/sweep.py) unless stated. Thresholds: lowest level passing in >= 2/3 seeds.
Baseline = the code before this work (a copy run through the same harness, tag `rc_link_base`); after = tag
`rc_link_new` (out/lowsnr/<tag>/).

## Results (harness sweep, 3 seeds per level, levels 10/6/3/0/-3/-6/-10 dB; threshold = lowest level with >= 2/3)

Python s/block = harness mean per run (whole rc_link on the case block, machine shared with 6 other agents: +-20 %).
C++ s/block = `si_analyze --enable rc_link --threads 4`, receiver time on the clean capture (after only: no pre-change
C++ binary was kept). Target = `research/lowsnr/targets.md`.

| case | detect before -> after | decode before -> after | Py s/block before / after | C++ s/block after | target (flag) | gap after |
|---|---|---|---|---|---|---|
| lora_sf5 (SF5 812.5k) | -3 -> **-6** | 0 -> 0 | 3.3 / 3.7 | 0.9 | det -5.5 (S/E), demod -2.5 (S) | det met; decode 2.5 dB short |
| elrs_900_sf6 (SF6 500k) | -10 -> -10 (2/3 -> 3/3) | 3 -> **0** | 12 / 12 | 2.7 | det -8, demod -5 (S/C) | det met; decode 5 dB short |
| elrs_2g4_li | -6 -> **-10** | 3 -> 3 | 10 / 10 | 3.8 | as LoRa SF (S) | det met; decode ~5-8 dB short |
| elrs_2g4_full | <= -10 both | never (0/3 at 10 dB, both) | 9 / 9 | 3.8 | as LoRa | harness decode criterion never met (see open issues) |
| elrs_ota8 | <= -10 both | 0 -> **-3** | 10 / 11 | 3.1 | as LoRa | decode ~2-5 dB short |
| flrc_1m3 | 6 -> 6 | never | 9 / 9 | 2.6 | det -1..0, decode +3 (S/C/E) | 6 dB det, decode not working in harness |
| afhds2a | >10 (1/3 at 10) -> **6** | >10 -> **6** | 9 / 8 | 2.3 | ID -2.5, decode +10 (E) | decode met; ID ~8 dB short in harness (synthetic direct: ID ~0 dB) |
| esb_2m | 10 -> 10 | never | 10 / 8 | 3.2 | det -1, decode +10 (E) | 11 dB det; decode missing (snr>=6 gate + promiscuous) |
| pelikan | 10 -> 10 (6 dB: 0/3 -> 1/3) | 10 -> 10 | 7 / 7.5 | 1.8 | ~+10 (E, GFSK family) | met at target; narrow slice helps 1 seed at 6 dB |
| ble_adv | <= -10 both | -10 both (unchanged) | 7 / 7.5 | - | det -1..0, decode +7 (S/C) | met (harness SNR definition looks generous) |
| ble_conn | not scored: target label absent from the clean run, both | - | - | 3.0 | det +6 (E) | harness case unusable as defined |
| bt_br | >10 (1/3 at 10) both | never | 19 / 20 | 3.4 | not in targets.md | not improved |

Direct synthetic checks (exact detector call, 2 seeds x 3-4 packets; see Tests):
- LoRa: SF7/812.5k walked 4/4 at -10, 2-3/4 at -12 (before about -8); SF5 2-3/4 at -6 (before -4); SF6/500k 3-4/4 at -9
  (before -6). Noise-only: 0 LoRa in 10 blocks at each of 2.44 GHz and 900 MHz.
- AFHDS 2A: CRC-verified 3/3 at 6 dB, 2/3 at 3 dB (before about 10 dB); ID (-like) from about 0 dB (before 6 dB).
- Pelikan: 9/10 decoded at 5 dB on the +-300 kHz slice (3/10 on the old slice).

Real captures (12 rc_link inputs, Python before vs after): 9 identical. LIVE_BLE_CONN_2440MHz gains a CRC-verified
AFHDS 2A packet at 2448.06 MHz and an AFHDS 2A-like ID at 2413.6 MHz (testdata README: FlySky hops 2413.6-2467.1 MHz
in this capture). Two new LoRa detections in LIVE_ELRS_DUAL150_915MHz / LIVE_ELRS_2G4_2440MHz were artifacts and are
removed by guards 7-8 below (also an 'SF8 1625k' at 2418.85 MHz that the old code already reported).

## Guards added after the first sweep (Python + C++)

7. **Slice-leak ghost** (`_chirp_ghost`, `GHOST_LEAK_BW` 1.5 / `GHOST_LEAK_RATIO` 30; C++ `kGhostLeakBw/Ratio`): a
   strong packet leaks through the critically sampled slice of a sub-band 1-1.5 BW away; such a copy is dropped when
   >= 30x weaker in preamble correlation (ELRS 900 SF6 at z 3700 gave a z 12 copy 1.23 BW off).
8. **Squared-chirp copy** (`_nonlinear_copy`, `NL_COPY_DB` 20; C++ `nonlinear_copy`): a receiver nonlinearity squares a
   chirp, doubling its rate and BW at the same symbol duration (SF7/812.5k -> 'SF8/1625k' at 2x the LO offset); a LoRa
   detection with the same 2^SF/BW, another BW, its preamble starting within one symbol of a >= 20 dB stronger packet
   is dropped (LIVE_ELRS_2G4_2440MHz: 2418.85 = fc - 2 x 10.58 MHz and 2451.69 MHz, 27-28 dB below the SF7 packets).
9. **SF alias test** (`_twin_ratio`, `TWIN_MAX` 0.4; C++ `Walk::twin_ratio`, `kTwinMax`): SF s at BW B has the chirp
   slope of SF s-2 at B/2; such a chirp dechirps into two half-symbol tones N/2 bins apart. A 1625k SF7/SF8 walk whose
   preamble power N/2 bins away is >= 0.4 of the tone's is rejected (synthetic: SF6/812.5k read as SF8 0.67-0.80; real
   SF7/SF8 1625k <= 0.02).

## What changed (Python + C++, ported together; vectors identical)

1. **LoRa refinement at low SNR** (`detector.py` `_refine_walk` / `_local_peaks`, `lora.cpp` `refine_walk`): each
   preamble / SFD symbol's peak is searched within +-max(2, N/16) bins of the bin the current CFO / timing estimate
   predicts, not over all N bins. At low SNR one symbol's global argmax is often a noise bin (SF7 at -11 dB: tone ~9x
   the noise bin, the noise maximum over 128 bins ~5x), which pulled the weighted mean off and lost the packet
   (`_walk_packet` then found < 2 preamble symbols). Strong packets are unchanged (their argmax is inside the window).
2. **LoRa sync check only on confident symbols** (`_sync_sure`, `sync_r` in the walk): the "sync symbols are nibble x
   8" test rejects a packet only when the sync symbol was read confidently (peak / noise bin > 2 (ln N + 2)); the
   reported `sync_word` is null when a sync symbol is not confident (no guessed sync word).
3. **LoRa payload end at low SNR** (`_walk_packet` `nw`): an 8-symbol moving mean instead of 4 when the preamble tone is
   below twice the noise-only peak; the 4-symbol mean dipped to the noise level inside the payload and cut packets to
   1-3 symbols (`n_pay < 4` -> rejected). Unchanged when the preamble is strong.
4. **FlySky AFHDS 2A soft path** (`afhds2a.py` `try_identify_soft` / `find_id_soft` / `_bit_soft`,
   `detector.py` `_afhds2a_soft`; `afhds2a.cpp`, `fsk.cpp` `afhds2a_soft`): the last 16 preamble bits + the 32-bit ID
   code (48 known bits) by normalised correlation of the bit-integrated discriminator (median removed, clipped at half
   the clean tone's bit phase against FM clicks), on a +-300 kHz slice (DEV + 0.23 x RATE: 5x lower bit error rate
   than the old DEV + RATE slice at 3 dB); then soft (maximum-likelihood) Hamming (7,4) decoding on the verified
   convention, CRC-16 checked, at the correlation peak +-1 sample. Gates: (a) where the symbol rate was measured
   (0.45-0.55 MBd) after the hard decoder, replacing a hard result only with a CRC-verified packet; (b) new: 2.4 GHz
   pieces 0.4-1.4 MHz wide, >= 100 us, with no measured symbol rate (weak packets split into pieces and the rate
   estimate fails), searching from 200 us before the piece over one packet. ID-code-only reports need ncorr >= 0.80
   (noise on the +-300 kHz slice: max 0.74 over 1000 windows of 1.75 ms; 99.9 % 0.72). Later pieces of a soft-decoded
   packet join it (`covered`).
5. **Pelikan narrow slice** (`detector.py` `_pelikan_narrow`, `fsk.cpp` `pelikan_narrow`): `pelikan.try_decode` on a
   +-300 kHz slice when the DEV + RATE slice fails, in the existing gate and in the new no-rate gate (b); a decoded
   packet's later pieces join it.
6. **Speed (exact, same values):** `fsk_scan` shares the time pass of the box filters between the three widths
   (uniform_filter = time pass then frequency pass: 15 instead of 25 1-D passes; Python 2.4 s -> 0.6 s of filtering on
   a 2 M block, C++ the same restructuring) and stops the ascending detection thresholds at the first one no cell
   exceeds (the binary closings were 0.8 s -> 0.14 s in Python); `lora_scan` builds the 2x2 bin sums without
   `np.roll` copies (Python only).

## Tests
- Python: `python/tests/test_rc_link_lowsnr.py` (weak LoRa packets walked: SF7 / 812.5 kHz at -11 dB, SF6 and SF7 /
  500 kHz at -9 / -11 dB, none before; noise-only blocks: no LoRa; AFHDS 2A soft decode at 3 dB, ID at 0 dB, 40 noise
  windows: nothing). All rc_link-related Python tests pass (851 passed, 1 skipped). Also: slice-leak / squared-chirp copies dropped, SF alias (SF6 812.5k read as SF8 1625k) rejected while a real SF8 1625k packet at -12 dB is kept.
- C++: `c++/tests/unit/test_rc_link_lowsnr.cpp` on `c++/tests/vectors/rc_link_lowsnr/` (gen_rc_link_lowsnr.py):
  weak LoRa emissions, AFHDS 2A soft slices (exact JSON), AFHDS 2A and Pelikan captures (decoded JSON exact) ==
  python; slice-leak / squared-chirp dedup == python. 65 / 65 rc_link-related C++ test cases pass.
- `c++/tools/check_modularity.py`: 0 violations; pyflakes clean.

## Parity (final code, `c++/tools/parity.py --receivers rc_link --refresh` on the 12 inputs)
12 of 12 identical: rc_link 93 / 93 signals matched and identical, energy 98 / 98; 0 missing, 0 extra, 0 field diffs.
C++ 2.6-12.3 s vs Python 5.4-29.5 s per input in that run (2 threads, machine shared).
Final checks: rc_link-related pytest 851 passed / 1 skipped (incl. test_rc_link_lowsnr 5, test_lora_ghost 3);
si_tests rc_link/LoRa/ELRS/AFHDS/Pelikan/FSK/BLE/ESB/FLRC selection 65 / 65; vectors regenerated, cases.json identical.

## Doc text to merge

README.md signal table (rows to amend):
- LoRa / ExpressLRS: "... blind dechirp scan ...; at low SNR the per-symbol peaks are searched near the predicted bin
  and the sync word is judged only when read confidently: SF5 walks to about -5 dB, SF6 -9 dB, SF7 -12 dB in-band
  (synthetic; Semtech demodulation limits -2.5 / -5 / -7.5 dB)."
- FlySky AFHDS 2A: "... ID code by soft correlation of preamble + ID (48 bits) on a +-300 kHz slice, soft Hamming
  decoding, CRC-16: decoded from about 3 dB in-band, identified (ID code, -like) from about 0 dB (synthetic); before:
  6 dB ID / 10 dB CRC."
- Pelikan: "... decoded from about 5 dB in-band (narrow-slice retry; before 8 dB, synthetic)."

Limitations to add:
- LoRa payload values at the walk limit are often wrong (no soft decoding of the payload symbols): an ELRS / LoRa packet
  walked at -10 dB is detected and its parameters measured, but its payload CRC usually fails (decode needs a few dB
  more).
- AFHDS 2A soft decoding uses the verified convention only (layout a7105, CRC 0x1021 / 0x1D0F); other candidate
  conventions stay on the hard path.
- The GFSK paths for ESB, FLRC and BLE connection packets keep their `snr_db >= 6` gate (unchanged; below it they are
  energy detections only).

c++/README.md rc_link row: "low-SNR LoRa refinement, AFHDS 2A soft path, Pelikan narrow slice, fsk_scan pass reuse
(2026-12-23, == python on vectors/rc_link_lowsnr; parity on the 12 rc_link low-SNR inputs: see notes)".

ROADMAP change-log line: "2026-12-23 rc_link low SNR: LoRa walks ~2-4 dB weaker (local symbol peaks, confident sync,
8-symbol payload end), AFHDS 2A soft ID + soft FEC (decode 10 -> ~3 dB, ID 6 -> ~0 dB), Pelikan narrow slice
(8 -> ~5 dB), fsk_scan pass reuse; Py + C++ (vectors/rc_link_lowsnr)."
