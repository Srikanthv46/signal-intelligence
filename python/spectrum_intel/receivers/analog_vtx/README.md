# analog_vtx — analog FPV video (FM PAL / NTSC)

**Detects** FM-modulated composite video transmitters (FPV cameras) anywhere in a wideband capture, far
below the FM threshold (Pd >= 0.9 from about -12.5 dB in-band SNR on synthetic VTXs).
**Decodes** the video to a picture; there is no CRC for analog video, so line and field timing locks are the
verification.

## How
1. Time-frequency power at about 1 µs × 1 MHz. Each frequency column is folded on the PAL (15625 Hz) and NTSC
   (15734.26 Hz) line periods over a ±500 ppm grid. The sync tip parks the carrier at one frequency for 4.7 µs
   every line, which gives a line-locked z-score. A score of 10 or more is an emitter.
2. Line rate is refined (fold sharpness + drift fit), along with the sync-tip frequency, the occupied band, the
   field timing (lines per field from the vertical sync) and a match to the standard FPV channel tables
   (A/B/E/F/R/L/U/O/H, 1.2 and 2.4 GHz).
3. An FM discriminator on the occupied band gives deviation, polarity and the audio subcarrier.
4. `video_frame()`: the discriminator output is sampled on the measured line clock and the active lines are
   stacked into a picture.

- **Colour standard** (`detector.chroma_standard`; **research**: `research/drone_transmitters/01_analog_video.md`,
  synthetic validation only, tagged `research_fields` in reports):
  - **Gate:** per line, the burst gate (5.7–7.5 µs after the sync leading edge), with a straight line removed (the
    porch level and the tail of the sync edge: in a 1.8 µs gate their leakage swamps every frequency; the real PAL
    VTX `LIVE_ANALOG_VTX_PAL_5740MHz` read −0.7 dB / colour false before, 6.7 dB / PAL after), is demodulated at each
    subcarrier of the measured line family, a fixed multiple of the measured line rate:
    - 525 lines: NTSC 227.5·fH, PAL-M 227.25·fH;
    - 625 lines: PAL 283.75·fH + 25 Hz, PAL-N 229.25·fH + 25 Hz.
  - **Coherence:** the line-to-line phasors, constant (NTSC) or ±45° alternating (PAL family), give a coherence
    (FFT over lines, ±0.06 cycles/line for the line-rate error) and a burst swing.
  - **PAL vs PAL-N:** decided by the burst energy at 4.43 vs 3.58 MHz. The phasor test only sees fsc mod fH.
  - **Energy reference:** the median over a 0.25 MHz grid from 1.5 MHz to 0.45 × the slice rate, ≥ 1 MHz from every
    candidate subcarrier (the old fixed set included 5.4 MHz, above Nyquist at ~10 MSps, and 4.0 MHz, inside the
    burst's main lobe). Gate: coherence ≥ 0.35, energy ≥ 6 dB, swing (PAL family > 25°, NTSC < 20°).
  - **Edges:** both H-sync edges are tried (the sync time can lock on the trailing edge at low SNR).
  - **Outputs:** `color` (true / false; null below 10 dB SNR: not measurable), `color_standard`, `chroma_fsc_hz`
    (the camera crystal: 227.25 × the line rate, ppm and all), `burst_swing_deg`, `chroma_coherence`,
    `chroma_candidates`; label `pal_m` / `pal_n` ("Analog FPV video (PAL-M)").
  - **Synthetic results** (`python/tests/test_analog_color_standard.py`): all 4 standards and monochrome NTSC / PAL correct;
    colour standard correct down to 7 dB in-band SNR (PAL-N 4 dB); 2.3 ms per gate in Python.
  - **Real transmitters:** NTSC (Analog_20260804, coherence 0.958, 9.0 dB, swing 0.3°) and PAL (user-confirmed colour
    camera, LIVE_ANALOG_VTX_PAL_5740MHz: coherence 0.875, 6.7 dB, swing 45.5°, fsc 4,433,716 Hz).
- **SECAM** (`detector.secam_test`; **research** (ITU-R BT.470), synthetic only, 2026-10-21): no burst. The back porch
  carries the FM subcarrier at its rest frequency, Db 4.250 MHz and Dr 4.40625 MHz on alternate lines.
  - Run only on 625-line video where no PAL-family burst passes.
  - Per line, the energies at the two rest frequencies over a 4.2 µs gate (5.8–10 µs) give
    r = (e_Db − e_Dr)/(e_Db + e_Dr). SECAM alternates it line by line (|mean((−1)^n r)| ~0.6–0.7, t ≥ 6); PAL and
    noise give ~0.
  - The rest frequencies are then measured per line parity on a 5 kHz grid (`secam_db_hz`, `secam_dr_hz`: the
    camera's subcarrier generators).
  - Label `secam` ("Analog FPV video (SECAM)").
  - Synthetic results: detected at 20 and 10 dB in-band SNR, rest frequencies within 5 kHz; PAL / PAL-N never read
    as SECAM. ~10 ms in Python.
- **Audio** (`detector.audio_features`; **research**, synthetic only, 2026-10-21, PLAN A5): when the audio FM subcarrier
  (5.5 / 6.0 / 6.5 / 7.0 MHz) stands ≥ 15 dB above its surroundings, it is sliced ±100 kHz and FM-discriminated.
  Outputs:
  - `audio_subcarrier_hz`: the exact subcarrier;
  - `audio_dev_rms_khz`: the audio level;
  - `audio_peak_hz` / `audio_peak_db`: the dominant tone between 50 Hz and 8 kHz, to ~2 Hz from a zero-padded Hann
    periodogram. On a drone microphone this is typically the propeller blade-pass frequency.
  - `audio_flatness`: tone ~0, noise ~1.

  Synthetic results: tones of 180, 440 and 1250 Hz within 5 Hz at 20 and 12 dB.
- **Channel table:** + `LB` (Lowband, 5333–5613 MHz, 40 MHz step; research), lowest priority; `channel_note` when matched.

## API (depends on `spectrum_intel.core` only)
```python
from spectrum_intel.core.emission import load_capture
from spectrum_intel.receivers.analog_vtx import detect, video_frame
x, fs, fc, meta = load_capture("cap.sigmf-meta")
for e in detect(x, fs, fc):           # Emission(family="analog_vtx", label="pal"|"ntsc"|"analog_fm_video")
    print(e.label, e.center_mhz, e.features["line_rate_hz"], e.features.get("channel"))
    img = video_frame(x, fs, fc, e)   # uint8 [lines, 720]
```
Streaming video (`video.py`), one full-height frame per block (both fields, 576 / 480 rows), locked on the
vertical sync and the field parity, with TV levels (from the sync depth). Built for weak VTXs (below the FM
threshold, where FM "clicks" turn into black/white dots) and for interference on the video:
- **band:** the slice is the VTX's occupied band + 1.5 MHz (the chroma's lower FM sideband reaches −6.2 MHz at
  blanking; wider adds noise streaks, tested ±8.5 / ±10 MHz on 2026-12-01), its rate rounded up to a length with
  small prime factors (`_fast_fs`: a slice of 410,938 = 2·11·18,679 or the prime 1,467,187 samples cost as much as
  the block's own FFT); likewise the block itself is trimmed to the longest such length (≤ 1 % shorter,
  `_fast_len_below`) when no channelizer is passed (a 1,999,871-sample block cost 1.5× a 2,000,000 one). A strong neighbour at an edge (the 5.8 GHz intermod ghost of a dual-band ELRS controller, hopping
  1 MHz above a PAL VTX, captured the discriminator and wrecked whole fields) narrows that side: in 4.6 µs frames
  where the VTX sits at its other extreme (its strongest bin within its own band: a neighbour captures the
  discriminator exactly where it is, so that cannot tell), a mean PSD within 4 dB of the VTX's core median beyond
  its own edge is a neighbour (meta `band_mhz`). A wide-deviation VTX's own spectrum beyond its 99 % band is absent
  there, so it never narrows itself (synthetic colour bars);
- **discriminator:** the lag-1 product y[n]·y*[n−1] is low-passed (7-tap, 6 MHz) before the angle, so each phase
  step counts by its power and the low-amplitude samples where noise spins the phase (the clicks) count little;
- **interference tones (`_cancel_tones`):** a drone's DC-DC ripple on the VTX (2026-12-01 PAL VTX at 5740 MHz:
  411.8 kHz, ±580 kHz deviation = 14 % of the black–white span, harmonics to the chroma band) draws diagonal
  stripes and passed for noise (sync-tip noise 0.10 → the 3×3 median on 70 % of fields). Candidates: block-spectrum
  peaks 15 dB over the local median, ≥ 1.5 kHz from every multiple of fl/2 (picture content) and not a line-rate
  sideband or harmonic of a chosen one; confirmed on the sync tips and back porches (no picture there) when the
  blanking amplitude is ≥ 0.5× the spectrum's; tracked per 2 ms on the blanking, then corrected per 0.25 ms from
  all samples (the VTX's video clamp makes the blanking ripple ~13 % off the picture's); harmonics by synchronous
  averaging on the tracked phase (64 bins over the block's ~13,000 ripple cycles, one FFT), the strong ones tracked
  per 0.25 ms too; subtracted from the luma and both colour discriminators (meta `tones_hz`). Fundamental −20 to
  −23 dB, 2nd harmonic −9 dB; the stripe contrast drops to the noise (0.071 → 0.007 on a bright sky);
- **line clock (an H-PLL over the block):** the sync phase from the fold at the detector's rate, then every
  line's sync leading edge, placed by the 4.7 µs sync box (the sync is the lowest level, so a bright picture
  cannot pull it) and timed by a short step filter within ±0.6 µs; a robust straight-line fit over all ~500
  lines gives the line period and phase (meta `sync_jitter_us`). A weak block is weighted against the
  detector's rate (±2 ppm prior) unless they disagree by more than 4σ. The old per-block fold-sharpness refit
  (±40 ppm) was driven by the picture: 14–39 ppm off even at 14 dB SNR (a sheared picture), −31.9 ppm for
  +2.1 on the weak 1.2 GHz VTX;
- **picture width:** PAL 10.2–63.2 µs after the sync edge (the real camera fills 10.0–63.3 µs; was 12–64 µs: the
  left 2 µs cut, the next sync at the right edge), NTSC 10.9–63.5 µs;
- **vertical sync and field parity:** each line's halves (6–32, 33–62 µs) below mid sync are broad pulses; a field
  sync is 5 (PAL) / 6 (NTSC) broad half-lines starting at a line start (field 1) or mid-line (field 2), placed from
  its end when the block start cuts it. Every field instance in the block follows ((L∓1)/2 lines apart; a
  progressive camera repeats one parity). The frame: the field with the most active lines in the block on its rows
  (field 1 even rows, PAL line 23 / NTSC 22 first), the adjacent field on the others where it agrees with the
  primary's line average (weave; |Δ| 0.04–0.12 of the span blends to the average, so motion does not comb), lines
  outside the block interpolated (meta `field`, `progressive`). The line average is edge-directed (`_ela`, 2026-12-01):
  per pixel the direction within ±2 pixels whose upper and lower luma agree best (summed over 3 pixels, a slant
  must win by 0.02 of the span per pixel), kept between the two vertical neighbours: diagonals in moving parts
  stay smooth instead of stair-stepped; single missing rows use it too. Was: one field from fixed offsets after the VBI, or
  `np.arange(288)` when the VBI fell 203–290 lines into the block (a third of the blocks: the picture wrapped and
  jumped up and down);
- **levels:** as a TV, black = blanking (+ NTSC setup), white from the sync depth (PAL 7/3, NTSC 2.5 × the depth),
  steady from block to block; was the field's own 99.5th percentile (a contrast stretch that changed with the
  scene). A luma whiter than 1.45× (luma + chroma) / 1.3× (colour luma) that white is a compressed sync: the
  picture's white then (meta `sync_compressed`);
- **field sync, robustness** (2026-12-01): when the strict run test finds no field sync, a loose one looks for
  5 / 6 half-lines whose low fraction averages ≥ 0.45 (none < 0.25) with quiet half-lines (< 0.35) on each side
  (`_vbi_loose`; a noisy field sync where one half-line dips under 0.5); low runs far longer than a field sync are
  signal dropouts, counted over the displayed lines (meta `dropout_lines`; viewers hold the last good frame on
  them). Without any field sync the rolling picture starts at line 1 (line 0 has no line before it for the colour:
  Python wrapped to the block's last line there, C++ read outside its table). 5740 MHz PAL capture through one
  demodulator: field sync 108 → 109 of 114 (the 5 left are dropouts of 25–156 lines);
- **blind equaliser against multipath** (2026-12-02, `_cma`, `EQ_*`): an FM VTX has a constant envelope; a
  frequency-selective channel (multipath; a moving drone fades at a few hundred Hz; the front end's own tilt) makes
  the envelope follow the instantaneous frequency, puts the chroma sidebands (±4.43 MHz from the carrier) on another
  phase than the burst (taken at the blanking level) and raises FM clicks. A constant-modulus (Godard p=2) block-LMS
  equaliser, 9 taps at the slice rate, μ 0.1 normalised by the block power, 128-sample blocks, 2 passes, |y|² clipped
  at 4 in the error, blocks over 3× / under 1/3 of the median power not adapted on, restores the constant envelope.
  - **zero phase**: CMA cannot see phase; a free equaliser settled on ±100° phase responses that turned the blue tray
    orange. The taps are kept conjugate-symmetric (a real response) and the response at the slice centre positive.
  - **gate** (`_env_spread_db`, `EQ_GATE_DB` 0.8 dB): the mean envelope power per bin of the (16-sample averaged)
    instantaneous frequency, 24 bins over its mean ± 2.5 std, max/min. Synthetic AWGN at any SNR ≤ 0.5 dB (left alone:
    the H-PLL tests), the NTSC Analog_20260804 0.4, the weak 1.2 GHz VTX 1.1, PAL bench and flight 3–9 dB.
  - **NTSC chroma** from the slice as received (the equaliser's residual, time-varying response puts phase errors on
    the subcarrier: a yellow wall turned magenta); colour killed on that slice's own sync-tip noise. PAL's delay line
    cancels them, and there the equalised chroma loses its multipath bands.
  - **field sync**: the broad-pulse threshold is `VBI_DEPTH` (0.35) of the sync depth below black (was halfway): the
    weak 1.2 GHz VTX's broad pulses sag above the line-sync tip (an AC-coupled VTX), and the equalised levels showed it.
  - results: a 45 s night flight (126 blocks): colour 125 → 126, median filter 1 → 0, worst hue bands 24.8 → 13.2
    (a garish red/green block natural, `LIVE_ANALOG_VTX_PAL_5740MHz_flight_multipath`); the weak 1.2 GHz VTX's
    sync-tip noise 0.81 → 0.11 (a readable picture, grey); the NTSC 5945 VTXs cleaner, colours unchanged; the blue
    trays bluer. Meta `eq_db` (the spread), `equalized`. C++ ~+25 ms per block (141 ms at 61.44 MSps / 2 M, 99 ms at
    12.29 MSps / 2^19 on an M1).
- **Far VTX, below the FM threshold** (2026-12-05; a 1362-block flight of a 5740 MHz PAL camera,
  `signal-vault-data/captures/2026-12-05/pluto/5740MHz_ANALOG_...`; benchmark: three strong blocks (#0, #681, #1340)
  with white noise added at 4 … −8 dB of the block power, scored against their clean decode):
  - **field sync from the whole pattern** (`_vbi_match`, `VBI_MATCH*`): the half-line levels are matched against the
    field-sync template (broad pulses minus the equalising ones, plus the same one frame away), median/MAD z-test;
    `_vbi_refine` moves a run by ±1 half-line to the best broad-minus-equalising contrast. Levels clipped at −0.25
    (bright picture beside the blanking pulled the match). A threshold run counts only on the pattern's own half-line
    (`VBI_AGREE` 0; ±1 kept the threshold's parity, one half-line off is the other field: strong blocks with noise
    added, field right 46 / wrong 11 of 60 → 47 / 10);
  - **levels from medians** over every line's samples (`LEVEL_MEDIAN`): FM clicks pull a mean toward the band centre;
  - **line clock phase from the folded sync trailing edge** (`_sync_rise`, `SYNC_W_US`, `RISE_GATE`): below the
    threshold each line's leading-edge estimate has a heavy late tail (clicks pull the 4.7 µs box and the step through
    this camera's 0.8 µs front porch); the robust fit ran +0.16 / +0.53 / +0.24 µs late at 4 / 1 / −2 dB, the porch
    window read picture and the frame went dark. The trailing edge of the line folded over the block (per-sample
    median, the step into the long back porch) stays within 0.04 µs down to −2 dB. A clean block (folded sync-tip
    noise / sync depth < 0.35) learns line start → trailing edge (5.06–5.16 µs on this camera) and keeps its
    leading-edge phase (unchanged output); a weak block takes trailing edge − that width (5.1 µs until a clean block
    measured it). Clock error now ≤ 0.09 µs; 1.8 ms per block (2.2 ms with the picture step below);
  - **a sync pulled up to the porch** (`_blank_fit`, `BLANK_*`, `PIC_W_US`, `PIC_STEP`; the dark weak frames): far
    below the threshold clicks pull the sync tip up to the back porch level, or above it, so sync and porch read as
    one ~10 µs low. The per-line edges land anywhere in it, and the "sync trailing edge" found is the porch → picture
    step: the clock ran 1.4–5 µs late, black was read on the picture (a dark frame, mean luma 0.1) and the next line's
    sync showed as a black right edge. The equaliser makes it worse: on a weak slice its noise-shaped response
    (centred on where the carrier dwells) helps the picture but crushes the sync tip (snapshot 398: sync depth
    0.7 MHz → 0.1). Now:
    - an equalised block whose sync is weak (folded gate ≥ `RISE_GATE`) is timed on the slice before the equaliser
      (one more discriminator, ~15 ms in Python, only then); the picture stays equalised (it matches the strong
      neighbours better); its field sync too if the equalised one finds none;
    - the blanking template: the folded line (per-sample median over the lines, ±7 µs) fitted as
      a − b·box(τ, τ + sync width) − c·box(τ, τ + picture start), b, c ≥ 0 (b = 0 when the sync reads above the
      porch), least squares at every shift from running sums (the normal equations do not change with τ), sub-sample
      peak. The sync width and the picture start (the porch → picture step, measured with the trailing edge when
      clear, `PIC_STEP` of the sync depth; testdata PAL 9.9–10.2 µs, NTSC 9.0–9.6) are learnt on clean blocks;
    - the sync trailing edge sets the phase when it agrees with the template within 1 µs (the old phase, unchanged
      where it was right; the template alone was 0.1 µs off on the benchmark), else the template, then the trailing
      edge measured from there if within 0.5 µs. 4.4 ms per weak block;
  - **contrast below the threshold** (`NOISY_WHITE`, `NOISY_WHITE_PCT`): the sync tip is pulled toward the band centre
    more than the picture (681 at 4 dB: sync ×0.74, black ×0.88), so the sync-depth span came out small and the picture
    burnt out (mean 179 against 131 clean). Denoised blocks take the wider of the sync-depth span and the picture's own
    (white − black); with a compressed sync, the 95th percentile (residual clicks inflate the 99.5th) is set at
    `NOISY_WHITE_Q` 0.76 of the span, where it sits on a clean frame of the flight (0.73–0.78), not at white: at 1.0
    the weak frames came out over-bright (mid-grey 0.67 against 0.48 clean, the sky and the OSD over it clipped white);
  - **interlaced or progressive learnt on clean blocks only** (`_frame_map(learn)`): below the threshold two noisy
    field syncs of one parity switched the flight's interlaced camera to progressive, and once progressive the runs
    are searched without the interlaced pattern, so it never came back: every other clean frame for the rest of the
    flight was woven with the wrong field (field-to-field detail correlation 0.2 instead of 0.8, half the vertical
    detail). Now learnt only where the folded sync gate is below `RISE_GATE`;
  - **no picture** (`_field_detail`, `NO_PICTURE`, `HOLD_MAX`, `NO_PICTURE_DIM`): a denoised frame's two fields are
    compared (each line minus its mean, smoothed over 8 samples, the best of the pairing and ±1 line; meta
    `picture_score`). A picture's adjacent lines agree, noise 20 ms apart does not: flight noise-only frames
    0.03–0.11, weak pictures 0.22 and up. Below 0.15 the last frame is shown (up to 5 blocks, meta `held_frame`
    true), else the noise at 0.35 of its contrast about its mean (`held_frame` false: grey, not a dark frame, not
    glaring snow);
  - **noisy luma**: above `NOISY` the luma is low-passed to 3.5 MHz along the line (15 taps; FM noise rises with
    frequency) before the 3×3 median, 5×5 above `NOISY_HARD` (0.3: dense clicks merge into blobs a 3×3 keeps);
  - **soft colour killer** (`COLOR_GAIN_K`): U, V × (r² − 1) / (r² − 1 + 2) from the burst ratio r, so weak colour
    fades to grey instead of confetti; meta `color_gain`;
  - **rows held** (`HOLD_GAP`): rows a long burst took from both fields (runs over 8 rows) come from the last frame
    (meta `held_rows`);
  - **band guard over the noise floor** (`GUARD_FLOOR_DB`): an edge counts as a neighbour only 3 dB over the slice's
    M2M4 noise floor (an FM VTX is constant-envelope) or over the core: below the threshold noise alone read within
    `GUARD_DB` of a weak VTX's core and the slice was cut into its swing;
  - results (benchmark, luma PSNR raw / level-aligned): original decoder 14.87 / –, after the field-sync and median
    work 15.88 / 19.35, now **16.48 / 19.42**; the clean blocks bit-identical. Flight (1362 blocks, interim C++ build):
    field sync 1346 → 1353 blocks; 8 of 17 rolled frames now lock (the rest: a Wi-Fi burst wiped the block's only
    field sync). `LIVE_ANALOG_VTX_PAL_5740MHz_flight_weak` (snapshot 398): field 1, OSD readable, mean luma
    0.10 → 0.71, no dark right edge (the sync pulled up to the porch, above). Flight, every 4th block (341): dark
    frames 5 → 0, black right edges 6 → 0, field sync 340 both, Python 715 → 719 ms per block; the strong testdata
    and flight blocks bit-identical; `LIVE_ANALOG_VTX_PAL_5740MHz_weak_level_vsync` 0.13 → 0.58 (it had the same
    fault); benchmark 14.15 / 18.20 → 14.26 / 18.22 (that set of levels, 1 … −9 dB). Then the weak white level, the
    interlace memory and no picture: benchmark 14.26 → **14.63** / 18.22 (the white level alone 14.39; noise-only
    cases calmed to grey); flight blocks 386–459 streamed: weak frames mean 100–140 (was 165–183, clean ~128), the
    top OSD readable again, the fields alternate after the weak stretch, 405–408 (noise only) held;
  - tried and dropped: click removal and an offline tracking demodulator (the weighted discriminator is already
    better), a Hann-weighted line average (softer picture), a dropout veto on the pattern match, midpoint timing from
    both per-line edges (the trailing-edge search inherits the leading edge's bias), the folded leading edge (the
    picture → porch step of the short front porch wins), a noisy-AGC that only raised the gain (burnt out once the
    black level was right), a lower white percentile everywhere (darker where the sync is not compressed); for a weak
    equalised block: the equaliser off (the picture worse than the equalised one), choosing the slice by the cleaner
    sync (the sync-tip noise does not tell which slice is right), the template alone (0.1 µs off: the porch window
    ends 0.1 µs before this camera's picture), a sync-only fallback in the template (it picked the sync box on blocks
    whose porch is there).
- **Wi-Fi on the VTX channel, weak VTX** (2026-12-02; 31 snapshots of a 5740 MHz PAL camera on the ground,
  `signal-vault-data/captures/2026-12-01/.../5740MHz_ANAOG_...`, SNR 3–17 dB, Wi-Fi channel 149 on top):
  - **interference bursts** (`_hits`, `HIT_*`): slice power averaged over 2 µs more than 10 dB over its median (an FM
    VTX is constant-envelope; fading on both recordings stays under 7.5 dB) captures the discriminator; those samples
    (± 2 µs) are refilled from `CONCEAL_LINES` earlier (PAL 4, NTSC 2: the subcarrier repeats there; `_conceal`, in
    steps shorter than the shift), the hit lines are left out of the frame (the other field's lines fill their rows),
    and the bursts stay out of the equaliser's gate (its spread read 30 dB on one) and the band guard. Meta
    `interference_lines`. 4 snapshots with 0.3–0.6 ms bursts 30–40 dB strong: dotted streaks gone
    (`LIVE_ANALOG_VTX_PAL_5740MHz_wifi_burst`);
  - **line clock on a weak VTX** (`CLOCK_JIT_US` 0.65): sync edges jittering that much (robust) give no usable slope
    (their errors are correlated: −18…+73 ppm fitted against the camera's +24): the prior's (detector's) rate is used,
    the phase held at mid-block; no more sheared pictures;
  - **field sync by level** (`_vbi_level`, `VBI_LEVEL`): when the strict run test finds none, 5 half-lines whose median
    level is ≥ 0.6 of the sync depth below black and ≥ 0.45 above the quieter side (4 half-lines before or after;
    one side is enough: a weak VTX's blanking lines can sit near sync level after the field sync, which the strict
    test called a dropout, and noisy equalising pulses read half a sync depth); the best one only (a second one is
    placed to ± 1 half-line, too coarse for the field order). Field placed in 25 → 31 of 31 snapshots (several of the
    25 were placed wrong); `LIVE_ANALOG_VTX_PAL_5740MHz_weak_level_vsync`;
  - tried and dropped: an equaliser gate on the slice's kurtosis (the sync tip got quieter without the equaliser, the
    picture's bright parts turned to speckle: the sync-tip noise is no picture-quality measure), a line clamp (per
    line sync tip / blanking, offset and gain: stripes from noisy estimates), a slower equaliser (μ 0.03: the weak
    1.2 GHz VTX went dark), a short warm-up instead of the first pass (the 1.2 GHz VTX: noise 0.11 → 0.30);
- **strong ripple accepted** (2026-12-01): a strong DC-DC ripple (411 kHz, ~0.6 MHz, its amplitude following the
  load) that also moves the camera's own sync (sync edges ±1 µs in a sawtooth) was rejected by the canceller: its
  peak-bin amplitude read 0.55–0.8× low, the blanking fit ~2× high, and the old test needed the window maximum ≤ 3×
  the peak bin; spurious "tones" at the 2nd harmonic's line-rate sidebands (791 / 838 kHz) were fitted with it. The
  ripple then stayed on the sync tip: noise 0.11–0.18 at 39 dB SNR, and the 3×3 median blurred a clean picture
  (6 of 23 live blocks). Now: spectrum amplitude from the energy within ±`TONE_AMP_HZ` (1 kHz), the block-mean
  blanking amplitude within [`TONE_BLANK_MIN`, `TONE_BLANK_MAX`] = [0.5, 3]× it, and a harmonic's line-rate
  sidebands are not separate tones. All 6 blocks cancelled, noise 0.05–0.075, no median
  (`LIVE_ANALOG_VTX_PAL_5741MHz_ripple_sync`); the testdata keep their tone decisions.
- **PAL swing colour test** (2026-12-01): colour also stays on when the burst's line-to-line PAL swing
  (`|mean (−1)^l unit(zb[l] zb*[l−1])|`, meta `burst_swing`) is ≥ 0.35 (0.25 once on). The field-burst ratio compares
  the burst with the gate 1 MHz below; a camera with a half-amplitude burst behind a ringing sync edge (live bench,
  `LIVE_ANALOG_VTX_PAL_5741MHz_weak_burst`, SNR 39 dB) gave 1.6–2.7 there, like a monochrome VTX (≤ 1.6), and went grey
  in 8 of 12 blocks although its colour decodes correctly. The swing is ~1 for a ±45° PAL burst and ~0 for anything
  identical on every line (ringing, edges): 0.77–0.88 on that camera, 0.86–0.98 on all colour captures and synthetic
  colour down to 6 dB, ≤ 0.07 on synthetic monochrome PAL (clean, 14 dB, 6 dB). 12/12 blocks in colour now.
- **colour killer hysteresis** (2026-12-01): colour switches on at a field burst of 4 and, once on, stays on down
  to 3 (`BURST_HOLD`, as a TV): blocks at 3–4 have correct, if noisier, colour; below 3 it is noise. Colour
  100 → 106 of 114, the grey ones all dropout or noise-killed blocks (no more grey flicker between colour frames);
- **edge-preserving noise reduction** (2026-12-01, `_guided`, a guided filter): U and V guided by the luma over
  7 × 13 boxes (eps 0.03²): FM colour noise (FM noise rises with frequency, so the 4.4 MHz chroma is far noisier
  than the luma) is not luma-shaped and averages out, colour edges at luma edges stay (colour noise in flat areas
  ÷ 5 on the 5740 MHz PAL VTX; the confetti on grass and around OSD digits gone); the luma by itself over 5 × 5
  boxes with eps = (2 × the sync-tip noise)²: grain smoothed in proportion to the measured noise, edges and
  texture kept, a clean VTX barely touched. Tried and dropped: a per-line clamp on the back porch / sync tip
  (the porch wanders 3 % line to line, 3× the noise, but the VTX clamps its own input, so the picture does not
  follow: the streaks got worse);
- **noise:** the robust spread of the flat sync tip over white − black (meta `noise`); above 0.09 (about 5 dB
  in-band SNR) FM clicks dominate and the lines are 3×3-median filtered (meta `denoise`), white is taken after it;
  above 0.25 colour is killed (`color_killer: "noise"`): on synthetic scenes grey is then closer to the truth.

When the VTX sends a colour burst, the frame also comes in colour (`rgb`):
- the discriminator output, low-passed to 5.8 MHz (95 taps: the chroma band kept, the 6.5 MHz audio subcarrier
  dropped), is sampled on 1024 points per line and mixed with the line-locked subcarrier (NTSC 227.5 × fl, PAL
  283.7516 × fl); a 95-tap 1 MHz filter gives the chroma;
- **comb Y/C separation** (2026-12-01): in that line-locked demodulated chroma, luma detail near the subcarrier
  flips sign every 2 lines (PAL, 2 × 283.7516 = 567.5 cycles) / every line (NTSC) while the colour does not (the
  PAL V switch is the same 2 lines apart), so the chroma is averaged with those lines ((C[n−s] + 2C[n] + C[n+s]) / 4)
  where their luma agrees (|Δ| smoothed over 9 grid samples within 0.05–0.12 of the span counts fully .. not at
  all). The luma is the line minus this combed chroma, so its 3.5–5 MHz detail is kept instead of notched out.
  Synthetic PAL with 3.6 MHz grey stripes: the leaked chroma drops 22×, the stripes come through (were lost to a
  faint pink/green moiré);
- the phase reference is each line's burst (the mean over the burst gate) averaged over the ±3 nearest lines of
  the same parity, like a TV's burst PLL; a weak VTX's burst is noisy on every single line. PAL: the reference is
  the mean of two lines' (the ±45° swing cancels), the swing gives the V switch (+V on the lines whose burst is
  at +135°, ITU-R BT.470; fixed 2026-12-01: it was inverted in the decoder and in `synth.py` alike, so a blue tray
  came out pink and orange came out green; `LIVE_ANALOG_VTX_PAL_5741MHz_blue_tray` is the real-camera check), and a two-line delay line
  averages U/V;
- the burst gate is tried at 0, +0.2 and +0.4 µs after the standard's (cameras put the burst up to ~0.4 µs late
  relative to the 50 % sync edge; all three real VTXs pick +0.4) and the strongest field burst is kept
  (meta `burst_gate_us`); the off-subcarrier reference is floored at its noise expectation, so a reference small by
  chance cannot make a gate look like a burst;
- the chroma comes from the plain discriminator (the weighted one's short filter attenuates the subcarrier), the
  luma from the weighted one (fewer clicks) minus its own re-modulated chroma;
- FM noise rises with frequency, so the chroma (4.4 MHz) is far noisier than the luma: its clicks made colour
  confetti. U and V get a 3×3 median at half width (same-field lines, ~3×6 pixels), invisible on ~1 MHz chroma;
- levels come from the sync depth, as in a TV (NTSC 100 IRE white, 7.5 IRE setup; PAL 700 / 300 mV). Saturation
  comes from the burst (ACC: 20 IRE / 150 mV). A luma (chroma removed) whiter than 1.3× the white the sync depth
  allows means a compressed sync (the weak 1.2 GHz VTX: 3.9× the depth instead of 2.5×; a washed-out picture):
  the depth is then scaled to the picture (meta `sync_compressed`);
- colour killer: `rgb` is None unless the field's burst, averaged coherently over its lines (lag-2 products, so
  slow phase drift and the PAL swing do not cancel it), is ≥ 4× the same measure 1 MHz below the subcarrier
  (the audio subcarrier is above). Without a burst it stays ≤ 1.64 (60 synthetic noise draws); the user's live VTX
  gives 28 (17 dB) and 15 (weak, 10.7 dB).
  A per-line test (the first version) turned that VTX grey. `color=False` turns it off; `image` (luma) is unchanged either way.
```python
from spectrum_intel.receivers.analog_vtx import FieldDemodulator
demod = FieldDemodulator.from_fields(report_signal["decoded"]["fields"])   # or .from_emission(e)
frame = demod.process(iq_block, fs, fc)       # VideoFrame(image uint8 [480|576, 720], meta, rgb) or None
frame.rgb                                     # uint8 [480|576, 720, 3], or None (no colour burst)
```
signal-vault's Signal Intelligence tab uses this for its live **▶ View feed** window.

`synth.py` generates synthetic VTXs (standard, deviation, clock error, audio) for testing.

## Pipeline plugin (`plugin.py`)
- Runs when the capture overlaps 1.06–1.38, 2.33–2.53 or 4.9–6.0 GHz and has at least 20 MHz of band
  (min(sample rate, analog bandwidth); `schema/requirements.json`): a narrower block cannot hold the FM video (the
  response carries SAMPLE_RATE_TOO_LOW), and a long narrow dwell would cost minutes in the line fold.
- Rejects a capture-chain artifact (`detector._capture_locked`): a "line clock" within 2 ppm of fs / N, with its
  "sync tip" within 100 kHz of the LO and no measured field sync — LO leakage modulated by a periodic process of the
  capture (live Pluto at 8 MSps: exactly fs / 512 = 15625 Hz, sync tip 31–43 kHz from the LO, reported as a PAL
  picture at −13 to −18 dB). A real VTX meets all three only if its crystal error cancels the fs / N offset.
- Produces one signal per VTX with status `success`, and saves the picture as `<name>_vtx<MHz>_video.png`.
- Owns its band, and via its `arbitrate` hook it absorbs weak receiver detections inside its FM spectrum. Those
  are the VTX's own sidebands; the margin is max(6 MHz, 0.2 × bandwidth).

## Validation
`tests/receivers/test_det_analog_vtx.py`:
- **Pd vs SNR** on noise, Wi-Fi and DJI backgrounds; PAL/NTSC classification 152/152.
- **Accuracy:** line rate 0.9 ppm rms; centre frequency 0.28 MHz rms.
- **False alarms:** none on 6 real captures with no VTX.
- **Real capture:** the NTSC VTX at 5015.68 MHz in `testdata/Analog_20260804-161815`.
- **Live null:** `testdata/live/LIVE_ADSB_1090MHz` (the capture-locked line above): no VTX.
- **Colour** (`tests/receivers/test_analog_color.py`): synthetic 75 % colour bars, NTSC and PAL, −60 / +80 ppm,
  clean and at 12 dB in-band SNR, with an audio subcarrier (PAL: 5.5 MHz, 1.07 MHz above the colour subcarrier):
  every bar within 24/255 per RGB channel (typically ≤ 15). No burst → grey (colour killer). The real NTSC VTX:
  burst 23× the reference, a natural-colour picture (a hand: skin tones, a red-orange part, blue stripes), luma
  unchanged. The user's NTSC VTX live at 5945 MHz (`testdata/live/LIVE_ANALOG_VTX_5945MHz`, 17 dB, and `_weak`,
  10.7 dB with FM clicks): both in colour. Cost: about +90 ms per field in Python (the luma field takes about 300 ms).
- **Low SNR** (`tests/receivers/test_analog_video.py`): synthetic NTSC VTX, the demodulator 25 ppm off the true
  rate: line rate within 0.5 ppm clean / 14 dB, 1 ppm at 6 dB, 3 ppm at 3 dB; noise estimate monotonic; median on at
  3 dB, off at 14 dB; colour killed at 0 dB. Field PSNR against the clean picture (3 scenes, shift-tolerant), old →
  new: 0 dB 13.8 → 14.3, 2 dB 14.1 → 16.4, 4 dB 15.6 → 17.6, 6 dB 18.7 → 20.0, 10 dB 19.2 → 25.4, 14 dB
  20.9 → 28.1 dB. Real weak VTX `testdata/live/LIVE_ANALOG_VTX_1200MHz_weak` (1199.84 MHz, sync-tip noise 0.29):
  line rate +4.2 ppm (detector +2.1; old −31.9), straight picture edges, median filtered, grey.
- **Real PAL VTX with DC-DC ripple and an intermod neighbour** (2026-12-01, 5740 MHz F1, 114 blocks of
  `signal-vault-data/captures/2026-12-01/pluto/5750MHz_ANALOG_*`, frame by frame, old → new): picture locked to the
  field sync 0 → 108 (6 blocks are fades or a neighbour at the edge), colour 96 → 100, 3×3 median 70 → 8 (the
  ripple read as noise: sync-tip noise median 0.10 → 0.04), ripple stripes gone (contrast 0.071 → 0.007 on a bright
  sky), the left 2 µs of the picture back, three neighbour-hit blocks (28, 53, 55) from garbage to a picture.
  The 75 % colour bars, the real NTSC VTX and the 5945 MHz live VTX tests unchanged.
- **Speed:** a frame in 0.4 s per 2 M-sample block standalone in Python (with its own channelizer; was 0.19 s for
  one field without the tone canceller or the second field); the C++ port (`libsi_video`, which the signal-vault
  viewer uses when built) 0.11 s, and 77 ms for a 32.5 ms block captured at 12.29 MSps on the VTX (the picture is
  as good there; resampled from the 61.44 MSps capture).
  Was: a field in 86 ms (strong live VTX) / 136 ms (weak 1.2 GHz) with the pipeline's channelizer.
- **Known misses:** peak deviation error up to 3.7 MHz (limit 1.5); audio subcarrier on a busy Wi-Fi background
  9/15. Below about 2 dB in-band SNR one field is still grainy (FM clicks); a static scene would gain from averaging
  fields across blocks (not done yet).
- **Low SNR and speed (2026-12-23, `bench/lowsnr`):** the line-rate grid search (`grid_line_rate`) now uses the
  line-rate harmonics: per 0.25 ms block the sync energy is folded once (2048 bins) and its harmonics taken by an
  rfft; each ppm hypothesis is the phase-rotated sum of the block harmonics (weights sinc² × the box's Dirichlet²).
  Same answer as the old fold per hypothesis (12 synthetic cases 3 to −13 dB: 1.26 vs 1.24 ppm rms), ~20× less
  time (grid 3.1 s vs 25 s over the 12 cases on a loaded machine). The detector scan folds every (standard, ppm)
  hypothesis once (`Scanner`) and reuses it for the repeated masked scans; `tf_power` uses strided frames and
  returns its per-bin median for the characterisation. A second "emitter" 3–12 µs after a VTX's own sync phase with
  its sync tip inside the VTX's band (a −10 dB case reported twice) is now absorbed as a duplicate. AWGN sweep on the
  live captures (in-band SNR of the reference band, ≥ 2/3 seeds): PAL 5740 MHz detected + line/standard locked to
  −13 dB (was tested only to −10), NTSC 5945 MHz to −16 dB. Python ~1.4–1.6 s per 2 M block on a loaded machine
  (was 2.1–3.0 s); C++ unchanged at 0.6–0.9 s per block including the picture.

## 3.3 GHz analog band (2026-10-23, PLAN G9; research)
The plugin searches `core.bands_india.ANALOG_VTX_RANGES` (adds 3150–3490 MHz) and the channel table names the two
8-channel 3.3 GHz groups (3G3A 3330–3470, 3G3B 3170–3310 MHz, 20 MHz steps; one vendor's VRX specification). The wide
4.9–6.0 GHz 80 / 96-channel groups are only published as images: those VTXs are detected but get no channel name.
