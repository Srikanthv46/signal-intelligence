# nr — 5G NR SS/PBCH block and MIB

**Detects** NR SSBs on the GSCN raster:
- n78 at 30 kHz SCS;
- n28/n3/n1/n5/n8 at 15 kHz;
- n40/n41 at 30 kHz.

**Decodes**
- the **PCI**, from PSS + differential SSS;
- the **SSB index**, from the PBCH DMRS;
- the **MIB**, via PBCH polar decode with CRC-24C: SFN, SCS common, k_SSB, CORESET#0 / SearchSpace#0, cell barred.

Status is `success` when the CRC passes.

## How
- Band-wide GSCN search within ±0.49·fs, with offsets of ±12 kHz refined to ±2 kHz. A hit needs
  z ≥ max(40, 2.5 × median).
- SSS is differential (channel-free) because synchronised co-channel cells make PSS-based channel estimates
  useless. Scores are summed over the SSB instances of a beam sweep.
- PBCH:
  - per-SSB DMRS gives i_SSB and a channel estimate;
  - MRC LLRs, descrambled per i_SSB with `nrPBCHPRBS` and summed per half-frame;
  - `py3gpp.nrBCHDecode`.

## API (depends on `spectrum_intel.core` + py3gpp)
`ssb._SSBSlice(ch, f_ss, scs)` and `decode_ssb_multi(slice, peaks)`; see `plugin.py` for the search loop.

## Pipeline plugin
Capture-level and owns its band. The signal span is the union of the host energy and the SSB.

## Low SNR (2026-12-23, `research/lowsnr/notes_cellular.md`)
SNR is in-band (signal power over its on-windows / noise floor in its band, `bench/lowsnr/sweep.py`); a threshold is the lowest level passing in ≥ 2 of 3 noise seeds.
- **CP trigger** (`cp_trigger`): with no energy candidate, each 30 kHz NR band portion (≥ 240 × SCS) is tested with
  the lag-N autocorrelation of the CP-OFDM symbols (N = fs / SCS) minus its maximum at lags N ± 37 / ± 53, normalised
  (z ≥ 6). 30 kHz bands only, so LTE does not fire it. Step 0 states the trigger.
- **Coarse SSB scan** on a 6 kHz grid over ±12 kHz, then fine ±3 kHz in 500 Hz steps.
- **Noise-level SSB instances dropped** (`INST_Z_MIN` 25): `decode_ssb_multi` combined up to 24 PSS peaks above
  0.2 × the top, so noise peaks diluted the SSS and PBCH sums of a single-beam cell. The top peak is always kept.
- **Weak PSS tier:** below the scan gate max(40, 2.5 × median z), the 3 strongest hypotheses with z ≥ max(30, 1.6 ×
  median) are decoded and count only when the PBCH CRC-24C passes.
- **Coherent SSS fallback** (`_sss_coherent`) when the differential SSS is not decisive; the step says which decided.
- **Speed (exact):** the shifted slice is computed once per CFO, not per SSB instance.
- **Results.** Synthetic n78 (PCI + MIB): one beam 3/4 at −5 dB → 4/4 at −7, 3/4 at −8 dB (before 0/4 at −8); 8
  beams 3/3 at −8, 1/2 at −9 dB; nothing on noise. Live `LIVE_NR_n78_3488MHz` + noise: 0 → −3 dB. Python 9.6 → 4.6 s,
  C++ 2.6–3.1 s per block.
- **Limits:** single beam at −9 dB is limited by the CP trigger (z 5–7); a wide carrier raises the core's coarse
  floor, which hides it from energy triggers.
