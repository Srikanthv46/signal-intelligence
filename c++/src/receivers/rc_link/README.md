# rc_link (C++) — LoRa / ExpressLRS, GFSK/FSK RC links, BLE advertising, 2 Mb/s ESB-like links, 1.3 Mb/s FLRC links

Port of `python/spectrum_intel/receivers/rc_link` (detector.py, esb.py, lora_phy.py, label_check.py, plugin.py). Same
method; see the Python README for the details.

## What it does
- **LoRa / ExpressLRS:** blind dechirp scan per sub-band, SFD verification, symbol walk, ELRS channel grid (sub-band copies of a packet up to one BW away dropped: `detail::chirp_ghost`, as Python `_chirp_ghost`); ExpressLRS 2.4 GHz payloads through the measured SX1280 long interleaving (`lora_phy::decode_li` / `n_symbols_li`, mode `dual_150hz_2g4`; walked LoRa packets skip the raw mirror-power test), link check and roles as on 900 MHz; single packets get roles from slot parity (CRC seed ^ UID5 bit 0 from the IQ polarity) + content (`elrs::single_role`, `detail::elrs_single`, `crc_basis` "single", as Python `_elrs_single`); Gemini twins decoded at the first copy's SFD time (`detail::elrs_gemini`, `refine_walk` f64 guided path, as Python `_elrs_gemini`) and FEC-clean packets no rule verifies shown as `crc_basis` "unverified" (`detail::elrs_unverified`); 2026-12-21: OTA8 single packets (`elrs::ota8_fields` / `ota_fields`, `single_role` OTA8 type 0 in an even slot = unknown, UID5 bit-0 sign for every 2.4 GHz LoRa mode) and packets cut by the capture end (`Walk::cut`, `lora_phy::decode_li_partial` / `li_partial_need`, `li_partial` with >= 20 parity checks, `truncated` / `parity_checked` / `data_bits_unchecked` / `codewords_partly_checked` keys, role `medium` when partly checked) as Python; same-polarity LoRa packets are never images; hop recovery skips preamble-only detections; `osc_groups` never reads one oscillator from a small spread; payload
  chain as gr-lora_sdr (Gray, deinterleave, Hamming, header checksum, de-whitening, CRC-16) with the LoRaWAN and
  Meshtastic plain header fields. `success` when the CRC passes.
- **LoRa latency (2026-12-20, bit-identical to before and to Python):** `lora_refine` keeps a `StreamMemo` (streams by
  slice centre bin + t_adv) and a `SpecMemo` (`sym_spec` per stream and start) for one refinement; the preamble
  profile is lazy; `sym_spec` reuses its buffers; `core` has an exact vectorised `np::argmax` and per-thread FFT
  plans up to 16384 points. One ELRS SF7 packet, 5 ms block at 3.84 MSps (Mac M-series): scan 0.77 -> 0.55 ms
  (0.17 ms with `f_range` at the known carrier +-BW/4), refinement + walk 2.7 -> 1.55 ms.
- **GFSK/FSK RC and telemetry links:** matched-area energy scan, local refinement, symbol rate, labels
  (FrSky-like, ELRS FLRC/GFSK-like).
- **BLE advertising:** access address, de-whitening, CRC-24 → PDU type and advertiser address.
- **ESB-like 2 Mb/s links (`esb.cpp`):** 2 Mb/s slicing behind a 0101 preamble, joint CRC-16/CCITT check of the
  packets sharing a sync word (span and init from the packets alone).
- **FLRC 1.3 Mb/s links (`flrc.cpp`, `flrc_dwell` / `flrc_try` in fsk.cpp):** dwell re-cut, 1.3 Mb/s slicing (shared
  `esb::slice_packet` with FLRC parameters), joint CRC-32 0xF4ACFB13 span / multi-seed search, link + nodes + role hints
  (python `flrc.py`).
- **Frequency-label check:** `check_frequency_label` reports a wrong capture centre from CRC-valid BLE adverts.

## C++ API (`namespace si::rx::rc_link`, depends on core/ and io/ only)
```cpp
#include "receivers/rc_link/detector.hpp"
#include "receivers/rc_link/label_check.hpp"
std::vector<si::Emission> em = detect(iq, fs, fc);          // LoRa + FSK + BLE, images suppressed
std::optional<si::Json> fix = check_frequency_label(em);     // nullopt = label consistent
```
Building blocks (`lora_scan`, `lora_refine`, `walk_packet`, `fsk_scan`, `refine_local`, `fsk_classify`,
`ble_try_decode`, `lora_phy::*`) are public for tests.

## Implementation notes
- dtypes and operation order as numpy (float32 spectra, `fft::np_*`, `np::cabs` / `np::cmul`); numpy temporary
  elision on ≥ 256 KiB arrays changes complex-multiply operand order, mirrored by `mul_conj(..., elided)`.
- `dsp_util` holds receiver-local helpers (`pymod`, `slice`, `upchirp`, `kmeans2`); candidates for core/.

## Parity / tests
- `tools/parity.py --receivers rc_link`: 16/16 inputs identical (9 rc_link signals, 141 energy signals).
- `tests/unit/test_rx_rc_link.cpp`: LoRa PHY (whitening, CRC, header checksum, symbol count), scan/refine/walk and
  FSK/BLE stages against Python vectors.

## 2026-10-22 market-gap batch (ported with Python, PLAN G2-G6)
`radiolink.cpp`, `hubsan.cpp`, `toys.cpp`, AFHDS 1 in `afhds2a.cpp`, LR1121 GFSK SYNC in `elrs.cpp`, variable XN297
payloads + the toy table in `xn297.cpp`, `sik::demod_bits_mid` / `two_level_threshold`, `lora_phy::mavlink_in`; the
FSK chain (`fsk.cpp`) gates, the split-packet carry and the RadioLink piece absorption, plugin fields and model rules
as in Python. `tests/unit/test_rc_more.cpp` (vectors `tests/vectors/rc_more/gen_rc_more.py`): hop tables, detect labels
and decoded packets, plugin fields and model blocks identical to Python; `test_drone_links.cpp` covers MAVLink over LoRa.

## 2026-12-07 (ported with Python, PLAN I5)
- 902–928 MHz band note: `fields.band_note` and the evidence note on emissions centred in 902–928 MHz
  (not delicensed in India), as in Python `plugin.BAND_NOTE_915`. Synthetic pipeline parity identical.

## 2026-10-20 (ported with Python)
- LoRa SF5 at 500 kHz in the scan; `lora_phy::decode_sf5_implicit` (implicit-header SX126x SF5 packets, length and
  CR found by the payload CRC-16, `cr_ambiguous`); the walk's repeated-symbol end rule scales with N (3 / 4 / 5).
- LoRa-only mode on 860–930 MHz for captures outside the RC bands (`detect(..., lora_only)`, `lora_scan` f_range,
  plugin `in_range` / `can_decode`). `tools/parity.py --receivers rc_link --inputs LIVE_LORA_SF5_890MHz,
  LIVE_PMR_860.4MHz,LIVE_ELRS_2G4_2440MHz`: identical (SF5 packet decoded by both).
- SF5 stage-1 threshold `kEtaSf5` = 40; `SliceCache` (per sub-band, `detect_lora` refines sub-band groups in
  parallel). Parity after both (with `real_434MHz_sf9`): 4/4 identical; C++ on `LIVE_PMR_860.4MHz` 13.1 -> 5.7 s.
- `tests/unit/test_rx_rc_link.cpp`: "SF5 implicit-header decode" on the live packet's symbols, an uncorrectable
  block and the ambiguous zero-tail case, against Python's output.

## 2026-12-16 (ported with Python)
- Radio-chip FSK rate classes (`tables.hpp` `fsk_classes`, `chip_class_name`; the 1.04 Mb/s exception to the
  Bluetooth window in `fsk_classify`).
- `si_tests` 211/211, including `test_fsk_rate_classes.cpp`, which checks the same 20 cases as Python.
- The `fsk_frame` vector was regenerated: its 250 kb/s link is now `gfsk_250k_like` (was `elrs_gfsk_like`).

## 2026-12-15 (ported with Python)
- Semtech FLRC 1.3 Mb/s links (`flrc.cpp`; FSK class `flrc_1m3_like`; plugin `flrc_link` summary with role hints;
  model blocks). `tools/parity.py --receivers rc_link --inputs LIVE_FLRC_1M3_2440MHz`: 13/13 signals identical (4 FLRC
  signals, 20/20 CRC-valid packets); C++ 4.3 s vs Python 9.7 s on that block. `si_tests` 210/210 (rc_link and
  signal_gaps vectors regenerated: they also carried the uncommitted BR/EDR / LoRa changes).

## 2026-10-17 (ported with Python)
- ESB-like 2 Mb/s links (`esb.cpp`, `esb_try` in fsk.cpp) and the `fsk_refine` level of a short packet in a long
  box (98th percentile when the 75th is at the floor). `tools/parity.py --inputs LIVE_ESB2M_2440MHz`: 15/15 signals
  identical, every decoded field (CRC span / init, frame hex, frame period) included.

## 2026-10-10 (ported with Python)
- LoRa sync symbols must be a sync word's nibbles x 8 (+-1).
- A preamble-only LoRa report needs the SFD search window past the end of the capture, or a seen SFD (z_sfd >= 4).

## 2026-10-23 (PLAN G10 / G12, ported with Python; research)
- `hott.{hpp,cpp}`: Graupner HoTT (CC2500 MSK, FEC: `fec_encode` / `fec_decode` hard-decision Viterbi, DN504 vector),
  `hitec.{hpp,cpp}`: Hitec Optima / Minima (sync = TX ID) and Futaba S-FHSS (`crc16_cc2400`, both inits),
  `adsl.{hpp,cpp}`: ADS-L SRD-860 M-band (`crc24`, XXTEA zero key) and the OGN tracker (`ogn::tea_key0`, Manchester-clean
  check), `lora_phy::fanet_parse` (FANET in `identify`). `fsk.cpp`: `FskMeas::cc2500_rc` / `adsl`, the new gates
  (FLARM-PHY pieces >= 40 chips), labels hott / hitec / sfhss / adsl / ogn_like, carry and covered pieces; plugin fields
  `cc2500_rc`, `adsl`, `ogn`, `fanet` and the model blocks. == python on `tests/vectors/g10_g14` (`test_g10_g14.cpp`).

## Signal gaps S7 (research)
- `core/ble_trackers.{hpp,cpp}`: the BLE tracker / device recognizers (python `core/ble_trackers.py`), called from
  `core/remote_id` `parse_ble_ad` (`ad.device`); the plugin adds `ble_devices` and the "Bluetooth LE tracker (...)"
  label.
- `bredr.{hpp,cpp}`: Bluetooth BR/EDR access codes (python `bredr.py`): `syncword(lap)`, `find(bits)`,
  `try_decode(y, ofs)` on 1 Mb/s hops that are not BLE / XN297 / nRF24 → "Bluetooth BR/EDR (LAP …)" and `bredr`
  fields. complex128 filter and discriminator as numpy (temporary-elision operand order). Vectors:
  `tests/vectors/signal_gaps/bredr*`, `ble_trackers*`.

## 2026-12-08 (ported with Python): ExpressLRS link-level CRC check
- `tables.hpp`: `dual_150hz` air mode. `elrs.cpp`: `crc_init` (GF(2) inverse, cached per length), `link_check` (≥ 3 distinct slots; same-slot copies count once),
  `ota4_fields`, `build_packet`. `lora.cpp`: FEC-clean non-SYNC decodes become `features.elrs_ota_candidates` (an
  array: not serialised per burst). `detector.cpp`: `elrs_link` after `elrs_hops`. `models.cpp`: the dual-band
  model block. `plugin.cpp`: `fields.elrs_link`.
- `tests/unit/test_elrs_link.cpp` == python on `vectors/elrs_link` (seeds, link checks, fields, and the rc_link
  pipeline on three dual-band 150 Hz packets; carrier ppm compared to 1e-3). Parity on testdata pending.
- Control vs telemetry per packet (research/drone_transmitters/23_control_vs_telemetry.md Part A): `elrs.cpp`
  `tlm_denom`, `slot_roles`, `sync_match`; `detector.cpp` `osc_groups` + `elrs_link` (SYNC path verifies single
  packets; else link check + slot roles); `role`, `role_certainty`, `nonce`, `link.tlm_ratio`, `link.role_basis`,
  `link.verified_by`. `test_elrs_link.cpp` == python on `vectors/elrs_link` (roles cases, both captures);
  `LIVE_ELRS_DUAL150_915MHz` identical (telemetry / control / telemetry at TLM 1:2).
- Control vs telemetry for every protocol (PLAN CT2–CT6, research file 23; python README "Control vs telemetry"):
  `elrs.cpp` `ota4_chunk` / `reassemble` / `crsf_frames` / `crsf_role` + `detector.cpp` `link["streams"]` (CRSF in the
  ELRS data stream); `crossfire.cpp` `length_cue` / `packet_role` + `au_overlap`; `core/mavlink.cpp` `frame_role` /
  `packet_role` (scan, summary, `sik.cpp`); `cc2500.cpp` (D16 telemetry 0x0E, D8 unknown), `hott.cpp` (22 bytes under
  D391 too), `hitec.cpp`, `radiolink.cpp`, `afhds2a.cpp` (`afhds2a_role`), `hubsan.cpp`, `xn297.cpp` (Bayang 0x85),
  `mlrs.cpp` (frame_type); `plugin.cpp` `add_roles`. Tests == python: `test_elrs_link.cpp` (streams, CRSF),
  `test_crossfire.cpp`, `test_sik_mavlink.cpp`, `test_drone_links.cpp`, `test_rc_roles.cpp` (`vectors/rc_roles`:
  one burst per case; demod diagnostics `id_bit_errors` / `fec_corrections` may differ on a near-tie timing phase).

2026-12-16 (OLEE live captures, == python on `LIVE_AFHDS2A_2440MHz`): `afhds2a.cpp` verified convention first
(layout "a7105", CRC 0x1021 / 0x1D0F, `convention_verified`, `channels_us`); `xn297.cpp` measured CRC constant
(19 bytes -> 0x3917, 4-byte address) -> label `xn297` "XN297 link (CRC ok)"; `fsk.cpp` `fsk_verified` (a CRC /
checksum-verified decode, BLE excluded, outranks the non-constant-envelope gate) and `bredr_try` (an ESB-sliced burst
with a BR/EDR access code is Bluetooth EDR, `edr_like`, never ESB).

2026-12-17: `fsk_scan` flank guard (python `detector.fsk_scan`): a busy flank rejects only when the 0.4 MHz guard
between it and the burst is busy too. `vectors/rc_link/ref.json` regenerated (Phantom 4 fsk candidates 80 -> 98).
Parity identical on the 2440 MHz live captures.

2026-12-19 catch-all for unknown FSK links (python README, "Catch-all"): `symbol_rate` tone-midpoint retry, `fsk_refine`
= `fsk_refine_at` + the 2.4 GHz narrow-piece retry, noise floor p20 for dense trains, `fsk_frame` on `demod_bits_mid`
with the A7105 ID codes and `known_sync32_any`, the weak AFHDS 2A ID-only gate, 250k class deviation 260 kHz, the
`afhds2a_like` chip-class name, 11 A7105 catalog rows, plugin `packet_interval_ms` + ", sync word" suffix == python on
`vectors/fsk_catchall` (new: Height / WFLY2 bind / Hype bind captures), `vectors/rc_link`, `rc_more`, `rc_protocols`,
`g10_g14`, `pelikan` (regenerated); si_tests 215/215.

2026-12-19 (external 2420 MHz capture): Pelikan RC `pelikan.cpp` (python `pelikan.py`: A7105 ID code 0x06230623,
15 / 14 / 10-byte packets with sum checks, gate on length / width / deviation, nominal 250 kb/s symbol rate in the
features, plugin label / fields / model block) == python on `vectors/pelikan/cases.json` (parse cases, a capture
through rc_link, fields); parity identical on `LIVE_PELIKAN_2417MHz`.

2026-12-17 (OLEE2 2440 MHz captures): BLE connection packets `ble_conn.cpp` (python `ble_conn.py`: CRCInit recovered
per packet, joint verification, label `ble_connection`, plugin label / fields / one signal per data channel) ==
python on `vectors/signal_gaps/ble_conn.json` (CRCInit cases, try_decode, verify_links, a capture through rc_link);
`fsk_scan` threshold 10000 x k_sigma added (a 40 dB ESB link stayed > 3 MHz wide up to 1000x).

## 2026-12-23 low SNR (ported with Python)
- `lora.cpp` `refine_walk` (local symbol peaks), confident sync check (`sync_r`), 8-symbol payload end; guards
  `kGhostLeakBw` / `kGhostLeakRatio` (slice-leak ghost), `nonlinear_copy` (squared chirp), `Walk::twin_ratio` /
  `kTwinMax` (SF alias).
- `afhds2a.cpp`, `fsk.cpp` `afhds2a_soft` (soft ID correlation + soft Hamming + CRC-16 on a ±300 kHz slice) and
  `pelikan_narrow`; `fsk_scan` shares the box-filter time pass between widths (same values).
- Tests: `tests/unit/test_rc_link_lowsnr.cpp` on `tests/vectors/rc_link_lowsnr/` (`gen_rc_link_lowsnr.py`): weak
  LoRa packets, AFHDS 2A soft slices, AFHDS 2A and Pelikan captures, ghost / copy dedup == python; 65/65
  rc_link-related cases. Parity `--receivers rc_link --refresh`: 12/12 inputs identical (93/93 signals, energy
  98/98). C++ 0.9–3.8 s per block with rc_link alone (Python 3–20 s).

## 2026-12-23 ExpressLRS (ported with Python, bench/elrs_20261223)
2.4 GHz FSK modes (`elrs::fsk2g4_decode`, `fec_encode`, `fec_decode_soft`, `lr11xx_whitening`, fsk.cpp hook),
guided raster search and FSK roles (`detail::elrs_fsk_guided`, `elrs_fsk_link`), receiver-timing roles inside
`elrs_link` (`kElrsGridTolUs` 10 / `kElrsRxOffsetUs` 40), fixed-length read (`elrs_fixed_length`), soft-decision LI
decoding (`lora_phy::decode_li_soft`, `Walk::pay_soft`, soft candidates verified only by a link). == python on
`tests/vectors/elrs_fsk2g4` (`test_elrs_fsk2g4.cpp`, gen_elrs_fsk2g4.py); parity `--receivers rc_link` on the 7 new
2026-12-23 testdata crops + 6 existing ELRS inputs: 13 / 13 identical (rc_link 90 / 90 signals).

## Symbol-rate clock needs 16 symbols (2026-12-28)

`symbol_rate` (`fsk.cpp`) keeps the tone-midpoint estimate only when the burst holds at least 16 of its symbols (python
`MIN_CLOCK_SYMBOLS`): an 81 us BLE empty PDU measured 21 kHz and lost the `LIVE_BLE_CONN_2440MHz` connection decode.
Parity rc_link 11 / 11 identical (2026-12-28).
