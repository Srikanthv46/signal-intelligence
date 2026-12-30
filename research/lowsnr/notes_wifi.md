# Low-SNR + speed work: `wifi` receiver (2026-12-23)

Scope: `receivers/wifi` (plugins `wifi_ofdm`, `wifi_ofdm_scaled`, `wifi_dsss`), Python + C++.
Cases (bench/lowsnr/cases.json): wifi_dsss, wifi_ofdm, wifi_5mhz_clock, wifi_mimosa_weak.

## What changed

### 802.11 OFDM (`ofdm_rx.py`, `payload.py`, `plugin_ofdm.py`, `ofdm_scaled.py`; C++ same files)
1. **Fine CFO sign bug fixed.** The fine CFO from the two LTF symbols was subtracted with the wrong sign. That doubled
   the coarse STF error instead of removing it, and was the main loss at low SNR. Real `real_ht_mcs1_5240`
   CFOs are now consistent (~0.4 kHz).
2. **Lower trigger:** the L-STF plateau threshold went from 0.75 to 0.4 and the power margin from 4 to 1.5 dB.
   Every plateau must still pass the L-SIG checks: Viterbi, parity, rate, tail and bit agreement.
   - Weak plateaus (mean M < 0.75) try the 10 MHz half-band rescue first, which still uses threshold 0.75.
   - A weak plateau that decodes nothing is not counted as a reject.
   - Noise: no PPDU on 3 blocks × 11 channels at 0.3 or 0.4, and no plugin signal on 4 noise blocks
     (2412, 2437, 5180 and 5765 MHz).
3. **Adaptive channel smoothing (`smooth_h`).** H is averaged over 1–8 neighbouring subcarriers with the linear
   phase removed. The width is the widest one whose residual stays within 1.3 × the LTF-pair noise. A selective
   channel at high SNR keeps width 1.
4. **L-SIG CPE from BPSK-squared pilots and data**, plus **pilot CPE smoothing across non-HT payload symbols**
   (±K symbols, K from SNR, phase ramp kept).
5. **FCS vouch.** A NON_HT L-SIG that fails the bit-agreement gate is still accepted when its payload passes
   the FCS (length ≥ 14). Evidence: `lsig+fcs`.
6. **Speed:** the block FFT is reused (`ctx.ch.X`). Each channel is cut out of the block FFT, inverse-FFT'd at
   20 MSps·d/u (`_fast_plan`; 2^21 at 61.44 MSps → M1 768000, 8/9), then `resample_poly(u,d)`. The residual
   bin-offset rotation is removed. Correlation with the direct path is 0.99999. The STF metric uses cumsum.
   Python baseband for 11 channels: 0.53 s fast vs 1.21 s direct (loaded machine).
7. **CFO gate on weak plateaus (`WEAK_MAX_CFO_PPM` = 60).** On a standard channel, a plateau with mean
   metric < 0.75 needs |CFO| ≤ 60 ppm of the channel frequency (802.11 allows ±20 ppm per station, plus the
   receiver's own error). A coarse pre-gate skips the LTF search when even the ±156 kHz fine correction cannot
   bring the CFO into range.
   - Why: 802.11b bursts raise many weak lag-16 plateaus at ±300 kHz. One decoded as "54 Mb/s, 1.9 dB, CFO 261 kHz"
     on D_20251119-183758 2g8.
   - Off-grid and time-scaled channels are not gated.
8. `ofdm_scaled`: the default trigger is used (min_plateau 40), and links whose clocks are within 1.5 % are
   merged (no more 5.0 / 5.002 MHz duplicates).

### 802.11b DSSS (`dsss.py`, `plugin_dsss.py`, `dsss_report`)
**Weak-preamble detection below the header decode threshold.**
- Barker energy over 64 symbols per sample phase (peak / mean > 1.8) marks Barker runs. Runs with gaps of
  ≤ 64 symbols are merged.
- At the start of each run only, the differential Barker symbols are correlated with all 127 shifts of the
  802.11 scrambler m-sequence (x^7+x^4+1). A scrambled all-ones (long) or all-zeros (short) SYNC is a ±m-sequence.
- Metric: |corr|² / (W · mean|D|²), which is exponential(1) on noise.
  - long preamble: W 120, threshold 22 (noise max 21.8 in 2000 trials);
  - short preamble: W 52, threshold 30 (zero-byte payload runs mimic the short SYNC).
- Weak preambles that no PPDU explains go to `ctx.cache["wifi_dsss_preambles"]`. The plugin reports them as
  "Wi-Fi 802.11b DSSS-like (preamble only, below the header decode threshold)": partial, confidence 0.7,
  with fields, evidence and steps.

## Results (synthetic; ch 6, 61.44 MSps unless stated)
- **OFDM**, mixed 6/6/12/24 Mb/s mix, 48 PPDUs:

  | in-band SNR | L-SIG found, before | L-SIG found, after | 6 Mb/s FCS, before | 6 Mb/s FCS, after |
  |---|---|---|---|---|
  | 6 dB | 15–16/16 | 48/48 | | |
  | 3 dB | 2/16 | 48/48 | | 24/24 |
  | 1 dB | | 44/48 | 0 | 20/24 |
  | 0 dB | 0/16 | 35/48 | | 16/24 |
  | −1 dB | | 21/48 | | 10/24 |
  | −2 dB | | 10/48 | | |

- **DSSS** 1 Mb/s, long preamble:
  - FCS to −3 dB (7/8) and header to −6 dB, unchanged;
  - new preamble-only detection: 6/6 at −12, 4/6 at −13, 3/6 at −14 dB;
  - short preamble: about −8 to −10 dB;
  - noise: none.
- **Real `real_ht_mcs1_5240`:** PPDUs 102 → 155, FCS-ok 31 → 33, HT FCS 8 → 9. `test_det_wifi_ht` now allows
  12 HT PPDUs: the extra one is weak, FCS-valid and from the same TA.
- **Scaled 5 MHz links:** found to −3 dB (carried by the stronger ACKs), not at −6 dB. Unchanged.

## Real-capture sweep (bench/lowsnr, tags wifi_base → wifi_after; in-band SNR thresholds, receiver s/block on a loaded machine)

| case | clean SNR | detect ≥ before → after | decode ≥ before → after | Python s (clean) before → after |
|---|---|---|---|---|
| wifi_ofdm (Skydio 2, 5765) | 13.8 dB | −3 → **−6 dB** | −3 → **−6 dB** | 19.2 → 8.9 |
| wifi_mimosa_weak (4880) | 14.1 dB | 3 → **0 dB** | 6 → **0 dB** | 7.9 → 6.9 |
| wifi_5mhz_clock (Mavic Air, 5 MHz) | 17.0 dB | 0 → 0 dB | 0 → 0 dB | 10.5 → 8.3 |
| wifi_dsss (ch1) | 21.0 dB | 3 → **−6 dB** (preamble only) | 6 → 6 dB | 18.5 → 19.8 |

The sweep's DSSS decode is gated on its whole-capture regex/status and stays at 6 dB. On synthetic signals the PPDU FCS holds to −3 dB, and that did not change.

## Text for README.md (signal table / limitations) — to be merged by the coordinator
- In the Wi-Fi OFDM row, add to the detection column: "L-STF plateau ≥ 0.4 (was 0.75) with the L-SIG checks;
  fine CFO from the LTF pair; adaptive channel smoothing and BPSK-squared CPE for L-SIG; pilot CPE smoothed
  across the non-HT payload; an L-SIG that misses bit agreement is kept when its MPDU passes the FCS. Synthetic
  6 Mb/s: L-SIG 100 % at 3 dB, 92 % at 1 dB, 73 % at 0 dB, 44 % at −1 dB in-band; FCS 83 % at 1 dB, 67 % at 0 dB.
  Channels are cut from the block FFT (no per-channel mixing / filtering)."
- In the 802.11b row, add to the detection column: "**preamble only below the header threshold:** Barker energy,
  then the scrambled-SYNC m-sequence correlation (127 shifts) at the start of each Barker run. Long preamble
  found to −12…−13 dB in-band, short to about −9 dB. Reported as 'Wi-Fi 802.11b DSSS-like (preamble only)',
  partial, 0.7."
- Limitations:
  - OFDM PPDUs below about −2 dB in-band are not reported. Preamble-only STF+LTF cross-correlation (target
    −8…−10 dB) is not implemented.
  - `wifi_ofdm_scaled` band finding (find_bands) still needs about ≥ 10 dB per frame.
  - DSSS 11 Mb/s CCK low-SNR was not measured.

## receivers/wifi/README.md (Python + C++)
- Add a "Low SNR (2026-12-23)" section with the points above.
- Add the new constants: STF_THRESH, POWER_MARGIN_DB, HALF_FULL_M, SMOOTH_WIDTHS / SMOOTH_TOL, LSIG_BPSK_CPE,
  CPE_SMOOTH_MAX / CPE_SMOOTH_SNR, PRE_K / PRE_RATIO / PRE_SYNC_W / PRE_SYNC_W_SHORT / PRE_SYNC_METRIC /
  PRE_SYNC_METRIC_SHORT.

## c++/README.md row
wifi: low-SNR work 2026-12-23 ported (smooth_h, smooth_cpe, fast_plan FFT-domain baseband, CFO sign fix, FCS vouch,
DSSS weak preambles, weak-plateau CFO gate). Unit vectors in `tests/vectors/wifi_lowsnr` (`test_rx_wifi_lowsnr.cpp`, incl. a real-capture regression on D_20251119-183758 2g8), and the wifi /
wifi_field vectors were regenerated. si_tests *ifi*: 35/35.

## ROADMAP change-log line
2026-12-23 wifi low-SNR:
- OFDM CFO-sign fix, STF trigger 0.4, channel smoothing + CPE smoothing, FCS vouch: 6 Mb/s L-SIG from +6 to
  about −1 dB, FCS to 0 dB;
- block-FFT channelisation;
- 802.11b preamble-only detection to −12 dB (m-sequence SYNC correlation);
- Py + C++.

## Core change requests
None required.

## Parity (2026-12-23, `--receivers wifi`, Python cache refreshed)
4/4 inputs are identical: D_20251119-183758, CDRF_SKYDIO2_5765MHz_a, CDRF_MAVICAIR_5745MHz_a, LIVE_MIMOSA_4880MHz.
C++ / Python s: 9.3 / 22.8, 6.5 / 12.4, 3.1 / 9.0, 2.9 / 7.0 (whole wifi run, loaded machine).
