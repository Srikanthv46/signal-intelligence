# gsm — GSM BCCH carriers (FCCH / SCH)

**Detects** BCCH carriers by their FCCH tone (+67.708 kHz) on the ARFCN raster inside GSM-band energy regions.
**Decodes** the SCH (BSIC and TDMA frame number) when CRC-10 passes (`success`); otherwise it reports the
FCCH-confirmed carrier, ARFCN, CFO and the receiver error measured from the FCCH (`partial`).

## How
1. Each ARFCN is resampled to 4 samples/symbol with the receiver ppm applied (caller / sweep, or the one the `lte`
   receiver measured). The FCCH tone is searched over the carrier offset (`find_fcch_cfo`): 0.4 ms STFT frames
   (2048-point FFT), the largest fraction of frame power in one bin within +67.708 kHz ± 5 ppm (± 30 ppm when no ppm
   is known); `find_fcch` at that tone gives the burst start (95%-plateau) and purity (>= 0.5); the CFO is the
   interpolated FFT peak of the 0.4 ms window from the burst start. (`find_fcch`'s own lag-1 phase CFO is biased by
   kHz by residual adjacent-carrier power in the 220 kHz channel.)
2. A GSM BTS clock is within 0.05 ppm, so every FCCH of one block shows the same receiver error: the median of the
   clean ones (purity >= 0.8, else all) is the reference and a tone more than 1.5 ppm off it is not an FCCH
   (`receiver_ppm_fcch` per carrier). Live (LIVE_940MHz): 13–14 BCCH carriers within 9.56–9.72 ppm, with or without
   the caller's ppm; noise-only channels peak at purity 0.32–0.39.
3. One TDMA frame later the SCH is demodulated **coherently** (`demod_sch_mlse`, 2026-12-23; the old differential
   demodulator failed even at 40 dB on band-limited GMSK): GMSK derotated by j^-n and treated as linear modulation
   through a short channel; timing by normalised correlation with the 64-bit extended training sequence over ±20
   symbols and all 4 sample phases (`sch_sync`, burst counts at `SCH_CORR_MIN` 0.40); a least-squares 5-tap channel
   from the training sequence; a 16-state max-log BCJR gives 78 coded-bit LLRs; then Viterbi (K=5), CRC-10, and the
   fields (LSB-first octets: BSIC, T1, T2, T3'). From TS 45.002 / 45.003, no external code.
4. Weak SCHs below about 0 dB still fail the CRC (see "Low SNR" below).

## Uplink normal bursts (bench 2026-12-08, `uplink.py`)
Handsets send one 577 µs normal burst per 4.615 ms TDMA frame; its middle holds one of the 8 training sequences
(TS 45.002 §5.2.3, set 1), equal to the serving cell's BCC on the BCCH-related channels.
1. Candidates: searchable energy signals 60 kHz–1.5 MHz wide, SNR ≥ 6 dB, in `b8_ul` / `b3_ul`, with bursts of
   0.3–2.5 ms. Every uplink ARFCN within 50 kHz of the box (plus the one at its centre) is tried; ≤ 12 bursts each.
2. `tsc_match`: the ARFCN at 4 samples/symbol, ±(burst/2 + 20 symbols) of lags, coherent correlation (float64)
   with each GMSK-modulated TSC (bits 1–25), normalised by the window energy, over a carrier grid of 1.5 kHz steps
   (±3 kHz with a known receiver ppm, else ±30 ppm). A burst counts at ≥ 0.80 and ≥ 0.06 above the other seven.
   (A differential 1-sample/symbol detector failed on strong bursts: 21/26 bits at 37 dB.)
3. From the best burst, the frame-predicted times (every 4.615 ms) are tested too (bursts merged with other energy).
   The majority TSC wins; the ARFCN is reported with ≥ 2 agreeing bursts or one ≥ 0.9.
4. A strong burst leaks into the neighbouring slice: per burst only the ARFCN with the best mean correlation stays.
Output: label `GSM-900 uplink ARFCN n (TSC k)`, `partial`, fields `arfcn`, `carrier_hz`, `downlink_hz`, `tsc`,
`bursts` (time, correlation, runner-up, CFO), `bursts_tested`, `tdma_frame_spacing_ok`. Bench: ARFCN 104 TSC 7
(7 bursts, 0.86–0.93, runner-up ≤ 0.76) and ARFCN 79 TSC 4 (0.98); noise / ELRS / clipping splatter ≤ 0.69.
0.6 ms per burst with a known ppm, 2.9 ms without. Tests: `tests/test_gsm_uplink.py`.

Downlink and uplink candidates use `decode.base.searchable`: an energy box flagged only `truncated_at_capture_edge`
that still ends inside the sampled band is searched.

## API (depends on `spectrum_intel.core` only)
```python
from spectrum_intel.receivers.gsm import find_fcch, find_fcch_cfo, demod_sch, viterbi, crc10_ok, sch_fields, OFS
from spectrum_intel.receivers.gsm import TSC, tsc_match, ul_arfcn
```

## Validation
`tests/test_core.py`: the SCH coding round trip (conv. code + CRC-10 + Viterbi with 4 channel errors); an FCCH at
+9.15 kHz (+9.7 ppm) that `find_fcch` misses and `find_fcch_cfo` finds within 30 Hz, and nothing on noise.
Live: `testdata/live/LIVE_940MHz` (GSM-900, 13–14 carriers, BSIC 47 on ARFCN 102 when the SCH passes) and
`testdata/cellular/SWEEP_..._928.08MHz`.

## Low SNR (2026-12-23, `research/lowsnr/notes_cellular.md`)
SNR is in-band (signal power over its on-windows / noise floor in its band, `bench/lowsnr/sweep.py`); a threshold is the lowest level passing in ≥ 2 of 3 noise seeds.
- **Weak FCCH with confirmation:** `find_fcch` / `find_fcch_cfo` take `min_pur`. Purity ≥ 0.5 is accepted alone; a
  tone of purity 0.2–0.5 counts only when the SCH one frame later passes its CRC or its training sequence reaches
  0.40 (noise and FCCH-less GMSK never reached purity 0.15 in 600 blocks). The steps say which test confirmed it.
- **FCCH timing and CFO:** the burst start is the 148-symbol window with the largest coherent tone sum; the CFO is
  refined on 560 samples with a 16384-point spectrum (±600 Hz).
- **Weak-carrier trigger** (`weak_carriers`): energy candidates from 2 dB (was 8); when no energy signal covers a C0,
  a 34 ms mean-power trigger (≥ 1 dB over the floor across ≥ 180 kHz in a GSM band) supplies pseudo signals. New
  ARFCNs are ranked by their own 200 kHz power (`carrier_snr_db`) and the 40 strongest searched; such ARFCNs are
  reported only with a confirmed FCCH. Step 0 states the trigger.
- **Speed:** `sch_sync` uses an element-wise sum (6 → 0.26 ms); C++ ~3.5 ms per ARFCN.
- **Results.** Synthetic: FCCH found 24/30 at −5 dB, 16/30 at −6; SCH training sequence 56/60 at −3 dB; BSIC
  30/30 at +3 dB, 19/30 at 0 dB, 2/30 at −3 dB. Live + noise, detect / decode before → after: `LIVE_940MHz` ARFCN 44
  10 → −3 dB / none → 3 dB; `LIVE_GSM_958MHz_fsk` ARFCN 97 none at 10 → 6 dB / none → 6 dB; uplink 6 dB unchanged.
- **Limits:** a weak FCCH confirmed only by the training sequence (CRC failed) can in principle be a mis-located tone
  (the block-wide ppm agreement is the second guard); the 40-ARFCN budget can leave a real weak cell out (ARFCN 1,
  BSIC 55 on `LIVE_GSM_958MHz_fsk`); uplink bursts still need ≥ 6 dB (energy-burst gate).
- **Tests:** `tests/receivers/test_cellular_lowsnr.py`.
