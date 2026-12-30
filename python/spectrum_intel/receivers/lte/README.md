# lte — LTE (E-UTRA) downlink cell search

**Detects** LTE downlink carriers and **decodes** the physical cell identity:
- PSS N_ID2 and SSS N_ID1, giving the **PCI**;
- duplex (FDD/TDD) and cyclic prefix;
- EARFCN and band;
- channel bandwidth from the occupied energy: the largest 3GPP bandwidth whose band around the carrier is
  always-on (>= 85 % of bins > 3 dB) and flat (10–90th percentile spread <= 8 dB), so adjacent always-on carriers
  (GSM beside a 5 MHz LTE) do not widen it;
- the receiver's frequency error in ppm.

Since 2026-11-27 it also decodes the **MIB** (`pbch.py`) and **SIB1** (`sib1.py`), so the cell names its
**operator**: status `success` when SIB1 passes CRC-24A, `partial` with only the PCI or MIB.

## MIB and SIB1 (2026-11-27; 3GPP TS 36.211 / 212 / 213 / 331, numpy only)
- **Front end** (`pbch.front_end`): Channelizer slice at 1.92 MSps x nfft/128; fine PSS timing per half-frame and a
  linear fit (one offset per subframe 0 / 5: some sites send the two PSS from different antennas, up to +-350 ns
  apart); a grid of the needed subframes; CFO from the CP, then the CRS slot-to-slot phase, then an alias check
  (the residual after cell search reaches +-1 kHz).
- **MIB:** CRS channel estimate per port (averaged over the subframe: better than symbol-wise interpolation on
  every capture), SFBC combining, QPSK LLRs, descrambling (c_init = PCI, 4 frame offsets), rate recovery to 120
  bits, tail-biting Viterbi, CRC-16 with the antenna mask -> 1 / 2 / 4 ports, bandwidth, PHICH, SFN.
- **SIB1** (`sib1.decode_sib1`, subframe 5 of even SFNs): the full-band grid straight from the IQ when fs is a
  multiple of 15 kHz (`front_end_raw`); PCFICH -> CFI; PDCCH common search space, DCI 1A / 1C with the SI-RNTI CRC;
  VRB -> PRB (localized / distributed); TBS; PDSCH REs; descrambling; turbo rate dematching with the RV
  (ceil(3/2 k) mod 4); QPP max-log-MAP turbo decoder, 8 iterations, CRC-24A; on a CRC failure two more channel
  estimators, then soft combining of the block's transmissions. The turbo sub-block interleaver pattern
  differs from the convolutional one (36.212 Table 5.1.4-1 vs 5.1.4-2).
- **SIB1 fields:** PLMN list (MCC-MNC -> operator, `network.OPERATORS`), TAC, cell identity (eNB ID + cell),
  cellBarred, intraFreqReselection, CSG, q-RxLevMin, freqBandIndicator, SIB scheduling, TDD configuration,
  si-WindowLength, systemInfoValueTag (hand UPER parser).
- **Network checks** (`network.checks`, `fields.network_checks`, flag `lte_network_anomaly` on an anomaly):
  - a foreign MCC (a cell in India broadcasting another country's code);
  - a PLMN that is not a public Indian operator code;
  - SIB1's band indicator disagreeing with the band of the EARFCN;
  - a reserved TAC.
  Across blocks, `spectrum_intel.api.EmitterTracker` reports when a known EARFCN + PCI comes back with another
  PLMN, TAC or cell identity (`changes`).
- **Run time** (bench, while a regression ran): MIB 15–25 ms per cell; SIB1 17–36 ms per cell for 2 transmissions
  (PDSCH + turbo 3–5 ms, DCI search 2 ms); a failed decode about 70 ms. The PSS/SSS raster search before them, at
  7–80 s per block, is what still limits the run time.
- **Validation:** `tests/receivers/test_lte_sib1.py`:
  - synthetic FDD with 1 and 2 ports, TDD with 4 ports, DCI 1C, and 0 dB SNR, end to end;
  - CRC and Gold sequences checked against py3gpp (oracle only).
- **Real captures, 2026-11-27:** MIB on 9 / 9 cells, SIB1 on 7 / 9:

  | Capture | Cell | Operator (PLMN) | TAC |
  |---|---|---|---|
  | LIVE_868MHz | B5 PCI 169 | Jio 405-854 | 111 |
  | LIVE_LTE_B40_2344MHz | B40 PCI 152 | Jio 405-872 | 163 |
  | LIVE_LTE_B40_2344MHz | B40 PCI 440 (two carriers) | Airtel 404-10 | 2361 |
  | cellular SWEEP 928 MHz | B8 PCI 278 | Vi 404-11 | 52558 |
  | cellular SWEEP 928 MHz | B8 PCI 350 | Airtel 404-10 | 2216 |
  | LIVE_760MHz | B28 PCI 351 | **404-999**, not a public code: flagged | 30900 |

  On LIVE_1840MHz (B3, clipped, one transmission) the DCI is found but the CRC fails.
- **Not done:** code-block segmentation (SIB1 TBS < 6144), extended CP, extended PHICH duration. DCI 1C is
  validated only on synthetic signals.

## How
1. Candidates: every energy detection ≥ 1 MHz wide and ≥ 3 dB in an LTE downlink band. Continuous ones ≥ 6 dB are
   searched as before; bursty or weaker ones too (a lightly loaded or TDD downlink is bursty in energy, and the PSS
   correlates over many symbols: B28 PCI 351 has 3.6 dB energy SNR and PSS z 77), widest first, skipping rasters
   already searched, and **only an SSS-resolved cell counts** from them. A cell must sit on an LTE band raster
   (Herelink's LTE PHY at 2.41 GHz is left to `digital_vtx`).
2. Carrier hypotheses on the 100 kHz EARFCN raster, corrected by the receiver ppm (caller / sweep, or
   `wide_ppm_search` from the strongest PSS).
3. PSS: a 3.84 MSps slice, 3 roots; offsets 0 Hz when the receiver error is known and its residual (2.5 ppm) is
   < 3 kHz, else ±5 kHz; normalised correlation folded over 5 ms; a hit needs z ≥ 15. A PSS-only hit (old
   candidates only) needs z ≥ 40 and isolation ≥ 3. ZC time-frequency ambiguity at integer-subcarrier offsets is
   removed by NMS.
4. SSS: 168 N_ID1 × {SF0, SF5} hypotheses at FDD/TDD × normal/extended CP, accumulated over half-frames with
   half-frame parity. Each half-frame is **maximum-ratio combined** with the PSS channel estimate smoothed over 15
   subcarriers (225 kHz) on each side of DC (a per-subcarrier zero-forcing equaliser amplified the noise: B5 PCI
   169 went from SSS z 4.1 / ratio 1.43 to 6.9 / 1.42, B28 PCI 351 from undecided to 10.0 / 2.02). It is decisive
   at z ≥ 4.5 and z/z₂ ≥ 1.35.

**Speed** (results identical): the correlation FFT is `next_fast_len(L + N)` long (was the next power of two), the
template spectra are cached per length, the window energy is a cumulative sum, and `core.dsp.Channelizer.slice`
finds its bins by index arithmetic. On LIVE_868 the LTE stage went from 15 s (bursty candidates, before these) to
1.6 s.

## Validation (2026-10-10)
`testdata/live`: LIVE_868 B5 PCI 169 (EARFCN 2450), LIVE_760 B28 PCI 351 (EARFCN 9235) — both missed before;
`testdata/cellular` 770.88 MHz: B28 PCI 415 now found from the single block (before only with the sweep's noise
template); D_20260211-161016 (2381 MHz): B40 TDD PCI 342 (SSS 6.9 vs 3.6). No new PSS-only cells anywhere.

## API (depends on `spectrum_intel.core` only)
```python
from spectrum_intel.core.dsp import Channelizer, IQContext
from spectrum_intel.receivers.lte import wide_ppm_search, search_cells
cal = wide_ppm_search(Channelizer(x, fs, fc), centres_hz)
cells = search_cells(IQContext(x, fs, fc), region, cal["ppm"])   # region: object with f0, f1, fc (Hz)
```
The sequences come from `core.seq3gpp`, which is shared with Herelink.

## Pipeline plugin
Capture-level and owns its band: energy detections that are at least 80% inside the cell's band belong to it.

## Edge-flagged carriers (2026-12-08)
The plugin searches energy signals through `decode.base.searchable`: unflagged, or flagged only
`truncated_at_capture_edge` while ending ≥ 60 kHz inside fc ± fs/2. Bench 2026-12-08 (fc 915 MHz, 61.44 MSps): LTE
B8 PCI 1 at 935–944.7 MHz reached the 95 % edge guard and was skipped; now decoded (MIB, SIB1: Vi 404-11, TAC 40191).
`nr` uses the same gate.

## Low SNR (2026-12-23, `research/lowsnr/notes_cellular.md`)
SNR is in-band (signal power over its on-windows / noise floor in its band, `bench/lowsnr/sweep.py`); a threshold is the lowest level passing in ≥ 2 of 3 noise seeds.
- **Weak-region trigger** (`weak_regions`): when no energy signal covers an LTE carrier, bands whose 34 ms mean power
  rises ≥ 0.8 dB over the coarse floor (smoothed over 1.08 MHz, gaps ≤ half that bridged) are searched as pseudo
  signals, padded ±0.55 MHz; at most 40 rasters per block; SSS-resolved cells only (`require_sss`). Step 0 states the
  trigger.
- **Weak energy signals:** energy signals in LTE bands with 0 ≤ SNR < 3 dB and ≥ 1 MHz are searched after the
  regions, strongest first, with their own 24-raster budget, SSS-resolved cells only.
- **Batched PSS roots** (`_Slice.scores`): three roots in one batched inverse FFT; the fine ±3 kHz search on the
  detected root only. Results identical.
- **Results.** The receiver core, pointed at the carrier: PCI to about −9…−12 dB, MIB to about −6…−9 dB. Through the
  pipeline (weak trigger): PCI + MIB + SIB1 to about −3 dB (synthetic). Live + noise: FDD `LIVE_760MHz` 10 → 3 dB
  (detect and decode); TDD `LIVE_LTE_B40_2344MHz` not found at 10 dB → 10 dB. TDD and lightly loaded carriers are much
  stronger in their loaded symbols than in the PSS, so the sweep's figure overstates their reference-signal SNR.
- **Limits:** the pipeline needs ≥ 0.8 dB of mean excess to trigger; speed is not milliseconds (C++ ~1 s per 5 MHz
  carrier, ~5 s for the 60 MHz B40 block): every raster gets its own slice and ~11 FFTs.
- **Tests:** `tests/receivers/test_cellular_lowsnr.py`.
