# microwave_oven (C++) — microwave ovens (2400–2500 MHz)

Port of `python/spectrum_intel/receivers/microwave_oven` (detector.py, plugin.py). Same method; see the Python
README for the reasoning and the validation.

## What it does
- **Detects** a half-wave magnetron: per mains half-cycle one carrier whose frequency rises and falls a few MHz (an
  arch), on 3.5–11 ms. It reads the energy detector's coarse STFT (`DetectResult::coarse`, reused) inside
  2400–2500 MHz and the inner 90 % of the capture, fs ≥ 20 MHz.
- Every narrow peak per frame, not only the strongest: local maxima of the smoothed excess ≥ 12 dB standing ≥ 8 dB
  over the mean of 0.5–1.5 MHz either side (up to 8, ≥ 1.5 MHz apart), linked into tracks (several at once) moving
  < 1 MHz per frame for 2.5–12 ms, the track (running median, 15 peaks) spanning 1–15 MHz, extended over the noisy
  start / end (≥ 9 dB within 4 MHz of the track's first / last frequency, ≤ 2.5 ms each side); pieces ≤ 1 ms apart
  are one burst; bursts overlapping in time keep the stronger.
- Mains gating: every spacing of the carrier starts within 3 ms of a whole number of 20 ms (50 Hz) or 16.7 ms (60 Hz) periods;
  the mains frequency is named only when one of the two fits every spacing.
- Plugin: "Microwave oven-like" (technology `microwave_oven`, family `other`), `partial`, confidence 0.8 when
  mains-gated, else 0.6. One signal per block.

## dtypes (as numpy)
Log power, per-bin median (every 4th frame) and excess in float32; the 4-frame cumulative sum and everything after
it in float64; the reported numbers rounded as Python's `round()` (`py_round`). The side means come from a sequential row
cumulative sum (as `np.cumsum`); peaks are ordered by (-contrast, bin) and tracks chosen nearest-first, older on ties.

## Tests
`tests/unit/test_rx_microwave_oven.cpp`: synthetic 50 / 60 Hz ovens (gated, right mains frequency), a weak oven beside
and next to a busy, much stronger Wi-Fi channel (50 Hz named), busy Wi-Fi + FSK bursts (nothing), fixed-channel
FSK bursts and an out-of-band capture (nothing), the bench capture `testdata/live/LIVE_MICROWAVE_OVEN_2469MHz`
(2 bursts, 50 Hz). Report parity with Python: `tools/parity.py`.
