# Low-SNR + speed work: `gsm`, `lte`, `nr` receivers (2026-12-23)

Scope: `receivers/gsm`, `receivers/lte`, `receivers/nr` (Python + C++).
Cases (bench/lowsnr/cases.json): gsm_bcch, gsm_sch (new), gsm_uplink (input fixed), lte_fdd, lte_tdd, nr_ssb.
All numbers are in-band SNR of the reference signal (bench/lowsnr/sweep.py), single 34 ms block.

## What changed

### GSM (`gsm/sch.py`, `gsm/plugin.py`; C++ `gsm/sch.{hpp,cpp}`, `gsm/plugin.cpp`)
1. **Coherent SCH receiver (`demod_sch_mlse`).** The old SCH demodulator (differential GMSK, hard TS match) failed
   even at 40 dB on band-limited GMSK. New chain, from the standard (TS 45.002 / 45.003), no external code:
   - GMSK derotated by j^-n, treated as linear modulation of a = 1 - 2b through a short complex channel;
   - SCH timing: normalised coherent correlation with the 64-bit extended training sequence over +-20 symbols and
     all 4 sample phases (`sch_sync`); the burst counts at correlation >= `SCH_CORR_MIN` = 0.40;
   - least-squares 5-tap channel from the training sequence (+ tail bits), noise variance from the residual;
   - 16-state max-log BCJR -> 78 coded-bit LLRs -> existing Viterbi (r 1/2, K 5) -> CRC-10.
2. **Weaker FCCH accepted with confirmation.** `find_fcch` / `find_fcch_cfo` take `min_pur`. A tone with purity
   >= 0.5 is accepted alone (as before). A tone of purity 0.2-0.5 counts only when the SCH one TDMA frame later
   passes its CRC or its training sequence reaches 0.40. Noise / FCCH-less GMSK never reached purity 0.15 in
   600 synthetic blocks; a wrongly located FCCH on a real carrier reached TS 0.30 at most (60 trials per level).
   Steps say which test confirmed a weak FCCH.
3. **FCCH timing and CFO.** The burst start is now the 148-symbol window with the largest coherent tone sum
   (the sliding-purity plateau drifted 100+ samples late at low SNR, which broke the SCH position). The CFO is
   refined on 560 samples of the burst with a 16384-point spectrum (+-600 Hz).
4. **Weak-carrier trigger (`weak_carriers`).** Energy candidates now start at 2 dB (was 8 dB) and, when no energy
   signal covers a C0, a mean-power trigger (34 ms mean of the detector's coarse spectrogram >= 1 dB over the
   floor across >= 180 kHz, in a GSM band) supplies pseudo signals. Their new ARFCNs are ranked by their own
   200 kHz mean power (`carrier_snr_db`) and the 40 strongest are searched (a raised region can span a whole
   band). Weak or triggered ARFCNs are reported only with a confirmed FCCH, with the channel's own SNR. Provenance
   step 0: "trigger: no energy signal; the 34 ms mean power rises >= 1 dB over the floor across ... (weak carrier)".
   On the live captures this found real extra cells, e.g. ARFCN 1 BSIC 55 (CRC OK) in LIVE_GSM_958MHz_fsk.
5. Speed: `sch_sync` uses an element-wise sum instead of a complex @ float matmul (6 ms -> 0.26 ms).
   C++ GSM receiver on a 8.67 MSps synthetic block: <= 10 ms.

### LTE (`lte/cellsearch.py`, `lte/plugin.py`; C++ same)
1. **Weak-region trigger (`weak_regions`).** When no energy signal covers an LTE carrier, bands whose 34 ms mean
   power rises >= 0.8 dB over the coarse floor (smoothed over 1.08 MHz, gaps <= half that bridged: DC patch and
   floor ripple) are searched as pseudo signals, padded +-0.55 MHz so the PSS can sit anywhere in them. At most
   40 rasters per block (narrowed around the region centre when wider). Only SSS-resolved cells count there
   (`require_sss`). Step 0: "trigger: ...".
2. **Weak energy signals.** Energy signals in LTE bands with 0 dB <= SNR < 3 dB and >= 1 MHz (below the candidate
   gate; a lightly loaded carrier near the floor breaks into fragments of 1-3 dB) are searched after the
   mean-power regions, strongest first, with their own budget of 24 rasters, SSS-resolved cells only (sharing
   the regions' 40-raster budget cost the regions their rasters and lost cells, sweep tag cell_v4). Step 0: "trigger: weak energy
   signal ... (x dB, below the 3 dB candidate gate)". The mean-power regions now also carry their trigger step.
   Found from the live lte_fdd case: at "10 dB" seed 0 the 5 MHz carrier split into 1-2.5 dB fragments and the
   mean-power region covered only its upper half, so its centre raster was never searched.
3. Batched PSS roots: the three roots' correlations in one batched inverse FFT (`_Slice.scores`); the fine
   +-3 kHz search runs on the detected root only (was all three). Results identical (checked on synthetic and by
   parity).

### NR (`nr/ssb.py`, `nr/plugin.py`; C++ same)
1. **Cyclic-prefix trigger (`cp_trigger`).** The coarse noise floor rises under a carrier that fills most of the
   capture, so a mean-power trigger fails for wide NR carriers. Instead, when no energy candidate exists, each
   30 kHz NR band portion (>= 240 x SCS) is tested with the lag-N autocorrelation of the CP-OFDM symbols
   (N = fs / SCS) minus its maximum at lags N +- 37 / +- 53, normalised (z >= 6). Synthetic: z 11.7 at -6 dB,
   3.7 at -10 dB, spur -0.6. Restricted to 30 kHz bands so LTE (15 kHz) does not fire it. Step 0:
   "trigger: no energy signal; 30 kHz CP-OFDM cyclic-prefix autocorrelation over ... z ... >= 6 (weak carrier)".
2. Coarse SSB scan on a 6 kHz grid over +-12 kHz, then fine +-3 kHz in 500 Hz steps.
3. **Noise-level SSB instances dropped** (`INST_Z_MIN` = 25). `decode_ssb_multi` combined every PSS peak above
   0.2 x the top (up to 24). With one beam there are only 1-2 real SSBs per block, so 20+ noise peaks diluted the
   SSS and PBCH sums. Peaks below robust z 25 (noise-only GSCN maxima are 19-24) are now dropped; the top peak is
   always kept. A strong cell is unchanged (its 0.2 x top is far above 25). This was the main single-beam loss.
4. **Weak PSS tier.** Below the scan gate max(40, 2.5 x median z), the 3 strongest hypotheses with
   z >= max(30, 1.6 x median) are still decoded, and count only when the PBCH CRC-24C passes. Step:
   "PSS ... (below the scan gate ...: counted only because the PBCH CRC-24C passed)".
5. **Coherent SSS fallback** (`_sss_coherent`): when the differential SSS is not decisive, SSS against the PSS
   channel of the same SSB (smoothed over 15 subcarriers), on the PSS's N_ID2. The differential metric stays
   first: it is robust to synchronised co-channel cells. Step text says which metric decided.
6. Speed (exact): the frequency-shifted slice is computed once per CFO, not once per SSB instance; removed an
   unused full-length shift in `decode_ssb_multi`.

Synthetic NR n78 (30 kHz, 51 RB loaded, CFO 1.5 kHz, SNR per subcarrier), success = PCI + MIB (CRC):

| SNR | 1 beam before | 1 beam after | 8 beams after |
|---|---|---|---|
| -5 dB | 3/4 | 4/4 | |
| -6 dB | 1/4 | 4/4 | 3/3 |
| -7 dB | 1/4 | 4/4 | 3/3 |
| -8 dB | 0/4 | 3/4 | 3/3 |
| -9 dB | 0/4 | 0/4 (CP trigger z 5-7 < 6) | 1/2 |
Noise only: nothing. C++ gives identical steps and labels on these blocks.

## Results
### Live captures + AWGN (bench/lowsnr/sweep.py, levels 10/6/3/0/-3/-6/-10/-13 dB, 3 seeds, pass = 2/3)
Tags: `cell_base` = code before this work, `cell_v1` = GSM coherent SCH + LTE/NR triggers, final code:
`cell_v3` (gsm_bcch), `cell_v4` (gsm_sch), `cell_v5` (lte_fdd, lte_tdd), `cell_v2` (nr_ssb; NR unchanged since).
gsm_uplink: `cell_v1` (uplink code unchanged since). Detect = the reference label (same carrier)
found; decode = its decode succeeds (BSIC / MIB+SIB1 / MIB).

| case | ref (clean SNR) | detect before -> after | decode before -> after |
|---|---|---|---|
| gsm_bcch (LIVE_940MHz, ARFCN 44) | 37.8 dB | 10 dB (flaky) -> **-3 dB** | none (clean ref only partial) -> **3 dB** (0 dB 1/3) |
| gsm_sch (LIVE_GSM_958MHz_fsk, ARFCN 97) | 25.8 dB | none at 10 dB -> **6 dB** (3 dB 1/3) | none -> **6 dB** |
| gsm_uplink (LIVE_ELRS_DUAL150_915MHz, UL ARFCN 79) | 31.9 dB | 6 dB -> 6 dB (unchanged) | n/a (TSC only) |
| lte_fdd (LIVE_760MHz, PCI 351) | 14.3 dB | 10 dB -> **3 dB** (0 dB 1/3) | 10 dB -> **3 dB** |
| lte_tdd (LIVE_LTE_B40_2344MHz, PCI 440) | 19.9 dB | none at 10 dB -> **10 dB** | none -> **10 dB** |
| nr_ssb (LIVE_NR_n78_3488MHz, PCI 445) | 9.4 dB | 0 dB -> **-3 dB** (-6 dB 1/3) | 0 dB -> **-3 dB** |

Python wall time per block for the receiver (clean capture, `clean_rx_s`; the machine was shared and loaded,
load average 7-28, so these are indicative only):
gsm 2.32 -> 1.43 s (LIVE_940MHz; now ~40 more ARFCNs tried), gsm 0.65 -> 1.12 s (958 MHz), gsm uplink 0.06 s,
lte 4.11 -> 2.39 s (760 MHz), lte 22.75 -> 14.13 s (B40), nr 9.59 -> 4.64 s (n78).

C++ receiver time per block (si_analyze --enable <rx>, final code, 2 runs, same loaded machine):
lte 0.92-0.98 s (LIVE_760MHz), 4.9-5.3 s (LIVE_LTE_B40_2344MHz, 3 carriers); nr 2.6-3.1 s (LIVE_NR_n78);
gsm 0.18 s (LIVE_940MHz, LIVE_GSM_958MHz_fsk), 0.06 s (uplink, LIVE_ELRS_DUAL150_915MHz); synthetic: gsm <= 10 ms
(one weak C0 in 8.67 MSps), nr 1.3 s (30.72 MSps, CP trigger + GSCN scan), lte 3.6 s (15 MHz FDD at 61.44 MSps).
No C++ "before" timing was taken (c++/build is shared; no old binary kept).

### Against research/lowsnr/targets.md (in-band SNR; the target flags in brackets)
| signal | target | now (synthetic / live) | gap |
|---|---|---|---|
| GSM FCCH detect | -8...-10 dB (S/E) | FCCH found 24/30 at -5, 16/30 at -6, 7/30 at -8; *confirmed* (reported) 55 % at -5, 25 % at -6; pipeline -3 dB (3/4), live -3 dB | ~5 dB: the report needs SCH training-sequence confirmation; a lone FCCH (purity 0.2-0.5) is not trusted |
| GSM SCH sync | -4 dB (E) | TS confirmation 0.40: 56/60 at -3, 33/60 at -5 | met (~-4 dB) |
| GSM SCH decode (BSIC) | +3...+5 dB with MLSE (E) | synthetic 30/30 at +3, 19/30 at 0, 2/30 at -3 dB; live 3 dB (gsm_bcch), 6 dB (gsm_sch) | met / better on synthetic; gsm_sch live 1-3 dB short (see open issues) |
| GSM normal-burst TSC (uplink) | +2 dB (E) | 6 dB live (energy-burst gate snr >= 6 dB) | ~4 dB, not worked on |
| LTE PSS detect | -10...-12 dB (S) | receiver core (known region) PCI to about -9...-12 dB; pipeline (weak trigger) -3 dB (1/2 at -6); live 10 dB (FDD seeds 1-2: 3 dB) | trigger-limited: ~6-9 dB synthetic, much more live (see open issues) |
| LTE PBCH MIB | -3...-5 dB (E) | core ~-6...-9 dB; pipeline -3 dB with SIB1 | met in the core |
| LTE SIB1 | 0...+3 dB (E) | -3 dB synthetic (pipeline) | met |
| NR SSB detect | -8...-10 dB (S/C) | 8 beams -9 dB (1/2); 1 beam -8 dB (3/4); CP trigger z 5-7 at -9 dB | ~1-2 dB, trigger-limited at -9 |
| NR PBCH | -2...0 dB single SSB (S/C) | 1 beam: MIB 3/4 at -8, 4/4 at -7 (34 ms holds 1-2 SSBs of the beam) | met (better: CRC-gated combining) |
Synthetic numbers are confirmed sweeps (scratch scripts gsm_chain.py, nr_scan.py, lte_pipe.py; seeds as listed).

## Tests and vectors
- `python/tests/receivers/test_cellular_lowsnr.py` (new, 8 tests): GSM SCH decode at 12 / 3 dB, weak FCCH at
  -3 dB, no FCCH on noise / FCCH-less GMSK, GSM weak-carrier trigger through the pipeline (-3 dB) and noise;
  LTE weak cell at -3 dB with MIB, noise-only no cell; NR CP trigger + weak cell at -6 dB, spur does not fire.
  `python/tests/receivers/nr_synth.py`: NR SSB synthesiser used by the test.
- C++: `c++/tests/vectors/gsm/gen_gsm_lowsnr.py` -> `gsm_lowsnr.json` (FCCH + coherent SCH at 12/3/0/-3/-8 dB);
  `gsm.json` regenerated (FCCH start changed); `test_rx_gsm.cpp` new case. `si_tests` gsm/lte/nr all pass.

## Limitations / open issues
- **Speed is not at milliseconds for LTE / NR.** GSM is (C++ 0.06-0.2 s per block for 40+ ARFCNs; ~10 ms for one).
  LTE C++ ~1 s per 5 MHz carrier, ~5 s for a 60 MHz B40 block; NR C++ 2.6-3 s. The cost is the per-raster PSS
  search: every 100 kHz raster of an energy signal gets its own 3.84 MSps slice, an FFT and 3 roots x 1-3 CFO
  offsets of 131k-point inverse FFTs (~11 FFTs per raster, ~200 rasters for 20 MHz). Proposed, not done:
  (a) take each raster's spectrum straight from the block FFT (no slice iFFT + FFT), (b) correlate at
  1.92 MSps (the PSS is 0.93 MHz wide: half the FFT length, needs re-tuned z thresholds), (c) search carrier-centre
  hypotheses first (an LTE PSS sits at its carrier centre) and stop when a decisive cell explains the energy.
  NR: the same per-GSCN structure. Each needs a regression run on testdata before it can go in.
- **Sweep SNR for TDD / lightly loaded LTE.** The harness measures in-band SNR over on-windows; a lightly loaded or
  TDD carrier is far stronger in its loaded symbols than on average, so "10 dB" there is a mean in-band SNR near
  0-3 dB (the energy detector reports 1-2.5 dB). The LTE live thresholds read pessimistic against targets.md.
- **LTE pipeline vs core.** The receiver core resolves a PCI to about -9...-12 dB when it is pointed at the carrier;
  the pipeline reaches about -3...-6 dB synthetic because the weak-region trigger needs >= 0.8 dB mean excess.
  Below that only a blind raster scan of whole LTE bands would work (budget: see the speed item).
- **GSM uplink** not improved (energy-burst gate snr >= 6 dB; TSC needs 2 bursts or 0.9). A frame-periodic search
  (bursts every 4.615 ms on one TSC) below the energy detector is the next step.
- **gsm_sch live** case still decodes at 6 dB (3 dB 1/3, unchanged by the ARFCN ranking, cell_v4): at 3 dB the
  ARFCN 97 energy is 1.8 dB (its C0 is bursty: ~10 dB below the sweep's on-window SNR) and it is not among the
  ranked weak ARFCNs that confirm an FCCH. Not diagnosed further.
- **Weak-ARFCN budget (40).** Ranking by channel power changed which weak ARFCNs are searched: on
  LIVE_GSM_958MHz_fsk the trigger first found ARFCN 1 BSIC 55 (CRC OK) when it searched the raised region in raster
  order; with the ranking it is outside the 40. C++ costs ~3.5 ms per ARFCN, so a larger budget (e.g. 80-120, the
  whole band) is affordable in C++ (+0.15-0.4 s) but slower in Python; left at 40 for now.
- Weak FCCH (purity 0.2-0.5) confirmed only by the SCH training sequence (>= 0.40, CRC failed) can in principle be a
  mis-located tone on a real carrier; the capture-wide ppm agreement (+-1.5 ppm) is the second guard. Several such
  "partial" ARFCNs appear on the live 958 MHz capture (82, 105, 111-113); their CFOs agree with the cell ppm.
- NR single beam at -9 dB: the CP trigger (z 5-7 < 6) is the limit.

## Needed outside my scope (core / pipeline)
- The coarse noise-floor estimator follows a carrier that fills most of the capture (wide NR / LTE), so the
  carrier is invisible to energy and to mean-power triggers. A floor from band edges / quietest sub-bands would
  help every receiver; the NR receiver works around it with the CP trigger.
