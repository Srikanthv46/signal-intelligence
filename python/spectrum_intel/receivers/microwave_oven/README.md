# microwave_oven — microwave ovens (2400–2500 MHz)

**Detects** household microwave ovens. A half-wave magnetron emits during one half of every mains cycle (about
7 ms on in each 20 ms at 50 Hz). Its frequency follows the anode voltage, so in each burst one strong, noisy
carrier rises a few MHz and falls back: an arch ("reverse U") in time-frequency. The start and end of each
half-cycle are wideband noise. It runs whenever the capture overlaps 2400–2500 MHz with fs ≥ 20 MHz.
**Measures** (there is nothing to decode): each burst's on-time, frequency track (9 points), track span, shape
(rise-fall / rising / falling) and ridge level; the burst spacing and the mains frequency.

## How
1. **Excess.** The energy detector's coarse STFT (1024-pt Hann, 60 kHz × 16.7 µs at 61.44 MSps; reused, no new
   FFT). Bins inside 2400–2500 MHz and the inner 90 % of the capture. Log power minus each bin's median over time
   (every 4th frame), smoothed over 4 frames × 3 bins.
2. **Every peak, not only the strongest.** Per frame, every local maximum of the excess that is ≥ 12 dB and stands
   ≥ 8 dB above its sides (the higher of the mean excess 0.5–1.5 MHz to the left and to the right): up to 8 peaks,
   ≥ 1.5 MHz apart. A narrow carrier stands out; the inside or the edge of a wide Wi-Fi / OFDM signal does not; a
   floor raised by a strong neighbour's spill lowers both sides alike. (Until 2026-12-06 only the strongest bin
   per frame was followed, and a busy, stronger Wi-Fi channel hid the oven.)
3. **Tracks.** The peaks are linked over time, several tracks at once: a peak continues the nearest active track
   < 1 MHz away whose last peak is ≤ 0.4 ms earlier (ties: the older track), else it starts one. A track of
   2.5–12 ms with peaks in ≥ 80 % of its frames is a candidate.
4. **It must move.** The track (running median over 15 peaks) spans 1–15 MHz. Bluetooth / GFSK packets and
   carriers stay within 0.7 MHz (bench false hits measured at 0.3–0.7 MHz); ovens moved 1.1–6.5 MHz.
5. **Extension** over the noisy start / end of the half-cycle: excess ≥ 9 dB within 4 MHz of where the track starts
   (ends), at most 2.5 ms each side, ending after 3 frames without it. Pieces ≤ 1 ms apart whose tracks are within
   4 MHz are one burst (a dropout). Bursts overlapping in time keep the stronger.
6. **On-time** 3.5–11 ms (2.5–11 ms for a burst cut by the block edge), with the noisy edges.
7. **Mains gating.** Spacing from where the carrier track starts (or ends, when a burst start is cut by the edge):
   the noisy edges cannot be told from a strong neighbour's spill. Every spacing must be within 3 ms of a whole
   number of mains periods (20 ms at 50 Hz, 16.7 ms at 60 Hz). The mains frequency is named only when one of the two
   fits every spacing (17–19.7 ms fits both).

About 45–50 ms per 2M-sample block in Python (most of it the log and median over the band's part of the STFT; the
single-peak version took ~31 ms), ~10 ms in C++.

## Labels
- **"Microwave oven-like"**, status `partial` (no payload), confidence 0.8 when the bursts are mains-gated, 0.6 for
  one burst or a spacing off the mains period. Always "-like": the label is inferred from the behaviour.
  Technology `microwave_oven`, family `other`. One signal per block, spanning every burst's track ± 1 MHz.

## Validation
- `tests/receivers/test_det_microwave_oven.py` (pytest): synthetic 50 / 60 Hz ovens (3–6 MHz arches, 15–25 dB, over
  Bluetooth hops; a weak oven, ~22 dB per bin, beside and 3 MHz from a busy Wi-Fi channel at ~41 dB per bin) found and
  gated with the right mains frequency. Busy Wi-Fi with Bluetooth hops, noise, a CW tone, fixed-channel GFSK bursts on a
  20 ms schedule, a Bluetooth-like hopper, Wi-Fi-like OFDM bursts on a 20 ms schedule, a continuous 50 Hz 40 MHz
  sweep, and an oven tuned outside the band: nothing.
- `testdata/live/LIVE_MICROWAVE_OVEN_2469MHz` (2026-12-06): two arches at 2460–2462.4 MHz, on 7.30 / 6.47 ms, carrier
  starts 19.98 ms apart → 50 Hz.
- 40 live blocks (2026-12-06 14:09, 2450 / 2462 / 2431 MHz, gain 40 and 65), oven state not known: no detection. Every
  track ≥ 1.5 ms was listed: 2.1 ms bursts on a fixed frequency (0.3–0.7 MHz span) hopping every ~3.7 ms, and Wi-Fi;
  no track ≥ 2.6 ms moving ≥ 1 MHz.
- The whole 2026-12-06 sweep (29 blocks, 2400–2500 MHz, gain 65), with the single-peak version (re-run with
  multi-peak tracking pending): found in 24 blocks, mains-gated in 14 (50 Hz named
  in 9; the rest fit 50 or 60 Hz, or show one burst). No detection on the 20 non-oven 2.4 GHz captures of `testdata/`
  (DJI O2 / O4, ELRS, ESB, ISM Wi-Fi / Bluetooth, the two jammer sweeps, Herelink, analog, drones_data blocks).

## Limitations
- The oven was not confirmed by switching it off (research level in `schema/capabilities.json`).
- Inverter ovens (no mains gating, steadier frequency) are untested; they would at best get confidence 0.6.
- An oven inside the band of a much stronger signal at the same moment (on the same frequencies) cannot be seen; one
  beside it can. Two ovens at once: the stronger burst is kept where they overlap in time.
- The reported on-time includes the noisy edges, which a strong neighbour's spill can lengthen (up to +1.3 ms in the
  busy Wi-Fi synthetics); the spacings use the carrier and are not affected.
- The detector sees the band only inside the capture: an arch outside the inner 90 % is not seen.
