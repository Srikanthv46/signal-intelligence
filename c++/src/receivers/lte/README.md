# lte (C++) — LTE downlink cell search

Port of `python/spectrum_intel/receivers/lte` (plugin `lte`, capture level, owns its band).

**What:** every LTE cell on the 100 kHz EARFCN raster inside an always-on energy signal of an LTE band
(B28/B5/B8/B3/B1/B40/B41): PSS N_ID2, SSS N_ID1 (FDD/TDD x normal/extended CP) -> PCI, duplex, CP,
subframe-0 time, carrier frequency error, channel bandwidth from energy; then (2026-11-27, as Python) the **MIB**
(`pbch.cpp`) and **SIB1** (`sib1.cpp`) of every SSS-resolved cell, the operator from the PLMN and the network
integrity checks (`network.cpp`, flag `lte_network_anomaly`).

**How (`cellsearch.hpp`):** `Slice` = a 3.84 MSps channel slice (core `Channelizer::slice`) with its FFT; a
frequency offset is an integer-bin rotation; the PSS correlation (`|ifft(Y*conj(T))|^2 / energy`) is folded
over 5 ms and scored as a robust z (median/MAD) and isolation. `search_cells` probes the rasters in parallel
(`si::pmap`, ordered), NMS per (carrier, N_ID2), refines CFO +-3 kHz, `sss_decode` accumulates the 168 x
{SF0, SF5} SSS bank over half-frames; ZC-ambiguity suppression as Python. `wide_ppm_search` (+-500 kHz,
offsets in parallel) measures the receiver ppm when the caller gives none; `bandwidth_from_energy` reads the
coarse spectrogram.

**Cache contract:** publishes `ctx.cache["ppm"]` (Json `{"ppm", "z", "carrier_hz", "raster_hz", "source"}`, or the
caller's `sweep_ppm`, or null) for `nr` and `gsm` (their `after()` names `lte`).

**C++ API:** `si::rx::lte::{Slice, search_cells, sss_decode, sss_decisive, instances, wide_ppm_search,
bandwidth_from_energy, template_bank}`; `si::rx::lte::pbch::{front_end, front_end_raw, Grid, decode_mib, ...}`,
`si::rx::lte::sib1::{decode_sib1, turbo_decode, parse_sib1, ...}`, `si::rx::lte::network::{operator_of, checks}`.

## MIB / SIB1 (2026-11-27, port of python pbch.py / sib1.py / network.py)
From 3GPP TS 36.211 / 212 / 213 / 331 only (py3gpp is a test oracle of the Python side, nothing is taken from it).
- `pbch.cpp`: `slice_carrier` (Channelizer slice + residual-bin rotation), `acquire` (fine PSS timing per
  half-frame, least-squares clock fit), `Grid` (subframes 0 / 5 only, single-precision FFT per symbol as
  scipy, fractional-timing phase, optional mixing for the raw-IQ grid), CP / CRS CFO + 2 kHz alias, CRS channel
  estimate, SFBC / SFBC+FSTD combining (`td_combine`, in the dtype numpy uses: complex64, or complex128 for the
  padded PDSCH), PBCH -> tail-biting Viterbi -> CRC-16 with antenna mask -> MIB (single frames, then soft
  combining in the 40 ms BCH period).
- `sib1.cpp`: PCFICH / CFI, PHICH and PDCCH REG maps, DCI 1A / 1C search (common search space, SI-RNTI), RIV,
  VRB -> PRB, TBS, PDSCH REs, turbo rate matching, window-parallel max-log-MAP turbo decoder (same windows and
  operation order as numpy: bit-identical on the vectors), CRC-24A, estimator variants, soft combining across
  occasions, UPER SIB1 parser (ordered Json, keys as Python).
- `network.cpp`: operator table (MCC 404 / 405) and the per-block checks (foreign MCC, unallocated PLMN, band
  indicator, reserved TAC, barred, reserved for operator).
- Plugin: fields `mib`, `mcc`, `mnc`, `operator`, `plmns`, `tac`, `cell_identity`, ..., `network_checks`, steps,
  label, evidence, status / reason / method and confidence exactly as python `_signal`; the old placeholder field
  `mib: "not decoded ..."` is gone (as in Python). Timings stay out of the report.
- Python edge cases mirrored (they raise, so the pipeline records an `lte` error and the block loses its LTE
  signals, in both implementations): an extended-CP cell (`decode_mib` reshapes 432 bits to (4, 120)), a
  CRC-valid MIB with a reserved dl-Bandwidth code, no complete subframe 0 / 5 in the block (`Grid`), no PSS
  instance refined (NaN timing).

**Unit test** `tests/unit/test_rx_lte_sib1.cpp` against `tests/vectors/lte/gen_sib1.py` (sib1.json + three ci16
blocks, 3.7 MB): stage checks on fixed inputs (CRC 24A/24B/16/8, Viterbi, sub-block interleaver, rate recovery,
BCH, max-log-MAP and turbo decoder bit-exact, turbo rate matching, VRB -> PRB, DCI sizes / parsing, PCFICH /
PHICH / PDCCH REGs, UPER, network checks) and three synthetic downlinks end to end (FDD 5 MHz 1 port raw IQ, FDD
10 MHz 2 ports Channelizer slice, TDD 10 MHz 4 ports DCI 1C raw IQ): cell, grid timing / CFO / energy, MIB, CRS
channel, CFI scores, PDCCH LLRs, every occasion field and the parsed SIB1 equal Python.

**Parity, MIB / SIB1 (2026-11-27):** `parity.py --receivers lte --refresh` on LIVE_LTE_B40_2344MHz, LIVE_868MHz,
LIVE_760MHz, LIVE_1840MHz, LIVE_940MHz, LIVE_GSM_940MHz_night, LIVE_GSM_958MHz_fsk and cellular (3 sweep blocks):
10/10 inputs identical, 17/17 LTE signals (13 with SIB1: Jio 405-854 / 405-872, Airtel 404-10 / 404-49, Vi 404-07 /
404-11, BSNL 404-34, and B28 PCI 351 with 404-999 flagged `lte_network_anomaly`; LIVE_1840MHz B3 MIB only, as
Python). **Run time** (C++, Release, one thread, best of 5, Apple laptop): MIB 1.6–1.9 ms per cell (slice + PSS
timing + grid + CFO 1.3–1.5 ms, PBCH 0.2–0.5 ms); SIB1 2.9–9.2 ms per cell with 2 transmissions (raw-IQ grid most
of it; PDCCH + PDSCH + turbo 0.2–4 ms), 5–7 ms when the CRC fails (LIVE_1840MHz). Python: MIB 15–25 ms, SIB1
17–36 ms.

**Parity (cell search, earlier):** `c++/tools/parity.py --receivers lte,nr,gsm`: 16/16 inputs identical. No testdata input holds an LTE
cell, so the decode path is checked by `tests/unit/test_rx_lte.cpp` (synthetic FDD cell from
`tests/vectors/lte/gen_lte.py`: cells, SSS z, instances, wide ppm search, bandwidth) and by a synthetic
15.36 MSps B8 capture compared end to end with and without a caller ppm (identical reports, PCI 172).

**Deviations:** sliding-window energies use a running float64 sum (re-anchored every 1024 samples) instead of
numpy's dot-product convolution, and the SSS bank product is summed sequentially (numpy einsum order): both
agree to ~1e-15 relative; no decision moved on the vectors or testdata.

## 2026-10-10 (ported with Python)
- Candidates: LTE-band energy >= 3 dB, continuous or bursty; continuous >= 6 dB searched as before, the others
  (widest first, rasters already searched skipped) report only SSS-resolved cells; cells only on an LTE band raster.
- SSS: maximum-ratio combining with the PSS channel estimate smoothed over 15 subcarriers per side of DC.
- PSS offsets 0 Hz when the receiver error is known and 2.5 ppm of the carrier is < 3 kHz, else +-5 kHz.
- Slice FFT length `next_fast_len(L + N)` in complex128, window energy by cumulative sum (as numpy).
- `subframe0_time_s` is null when no subframe-0 PSS instance is in the block (Python raised and lost every cell).

## 2026-12-08 (ported with Python)
`decode/plugin.hpp` `searchable()` (edge-flagged carriers that still end inside the sampled band) in the lte, nr
and gsm plugins.

## 2026-12-23 low SNR (ported with Python)
`weak_regions` (mean-power trigger, 40 rasters) and weak energy signals (0–3 dB, 24 rasters), SSS-resolved cells only;
batched PSS roots with the fine search on the detected root. si_tests lte pass. Parity `--receivers gsm,lte,nr`: 9/9
inputs identical (lte 12 signals, 0 diffs). C++ 0.9–1.0 s (`LIVE_760MHz`), 4.9–5.3 s (`LIVE_LTE_B40_2344MHz`).
