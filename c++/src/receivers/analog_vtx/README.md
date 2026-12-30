# analog_vtx (C++) — analog FPV video (FM PAL / NTSC)

Port of `python/spectrum_intel/receivers/analog_vtx` (detector.py, video.py, plugin.py). Same method; see the
Python README for the physics.

## What it does
- **Detects** FM composite-video transmitters anywhere in the capture, far below the FM threshold: a ~1 µs × ~1 MHz
  STFT is folded on the PAL / NTSC line period over ±500 ppm; the sync tip gives a line-locked z-score (≥ 10 →
  emitter).
- **Characterises** each VTX: line rate (fold sharpness + drift regression), sync-tip frequency, line-locked
  spectrum (centre, band, SNR, peak white → deviation), field timing (lines per field from the vertical sync),
  FM-discriminator features (levels, colour burst, audio subcarrier), FPV channel table.
- **Decodes** the video to a picture (`Signal::video_frame`, uint8 values 0–255 stored as `Image` floats).
- Plugin: runs on 1.06–1.38 / 2.33–2.53 / 4.9–6.0 GHz, owns its band, and `arbitrate` absorbs weak rc_link /
  digital_vtx detections inside the VTX's FM spectrum (margin max(6 MHz, 0.2 × bandwidth)).

## C++ API (`namespace si::rx::analog_vtx`, depends on core/ and io/ only)
```cpp
#include "receivers/analog_vtx/detector.hpp"
#include "receivers/analog_vtx/video.hpp"
#include "receivers/analog_vtx/png.hpp"
std::vector<si::Emission> em = detect(iq, fs, fc);            // label pal | ntsc | analog_fm_video
std::shared_ptr<si::Image> img = video_frame(iq, fs, fc, em[0]);   // [lines, 720], or nullptr
write_png("vtx.png", *img);                                   // 8-bit grayscale PNG

// streaming, one frame (both fields, [576 | 480, 720]) per block (GUI / edge viewer; python FieldDemodulator): luma, plus colour
// when the VTX sends a colour burst (fr->rgb, [rows, cols, 3], empty otherwise; set_color(false) turns it off)
FieldDemodulator demod = FieldDemodulator::from_fields(report_signal["decoded"]["fields"]);  // or from_emission(e)
if (auto fr = demod.process(block, fs, fc)) show(fr->image, fr->rows, fr->cols);   // fr->meta as Python
```
Building blocks (`tf_power`, `fold`, `zscore`, `Scanner`, `refine_timing`, `field_timing`,
`line_locked_spectrum`, `spectrum_features`, `fm_discriminate`, `demod_features`, `match_channel`) are public for
tests.

## Implementation notes
- dtypes as numpy: STFT power float32 (np.fft on complex64 → `fft::np_fft`), folds float32-accumulated in time
  order (scipy sparse product) then float64; NEP 50 promotions reproduced (e.g. float32 arrays divided by numpy
  int64/float64 scalars become float64).
- Round-trip of numpy vs Python floats in the features: `round(np.float64, n)` → `np::round`, Python floats →
  `py_round`.
- numpy temporary elision: `y[1:] * np.conj(y[:-1])` on ≥ 256 KiB is computed by numpy as `conj(prev) * cur`;
  the fma complex multiply is not symmetric, so the discriminators mirror the operand order.
- Speed: every (standard, ppm) scan hypothesis is folded once in parallel and its z-score map kept, so the
  repeated scans with growing column masks only redo the argmax; grid line-rate search, drift blocks, the
  FieldDemodulator rate fit and rasters run on `si::pmap` / `parallel_for` (ordered results). `np.mod(x, 1.0)`
  is computed as `x - floor(x)` (bit-identical, much faster than fmod).
- Grid line-rate search (2026-12-23, as Python): harmonic method (per 0.25 ms block fold of 2048 bins → rfft
  harmonics, each ppm hypothesis a phase-rotated harmonic sum, explicit complex recurrence); duplicate emitters 3–12
  µs after a VTX's sync phase with the sync tip in its band are absorbed (`kBlankUs`).
- Pictures: `png.hpp` writes stored-deflate PNG (no zlib). The bytes differ from PIL's compressed file; the
  decoded pixels are identical (checked: PIL reads it back equal to Python's `video_frame`).
- **C API for viewers:** `include/spectrum_intel/c_video.h` (`si_video_create / process / destroy`), built as
  `libsi_video` with `-DSI_VIDEO_LIB=ON` from `c_video.cpp` (excluded from the receiver's static library); the
  signal-vault viewer loads it with ctypes (`signal_vault/intel/cpp_video.py`) when it is not older than these
  sources or `video.py`, else it uses Python.
- FieldDemodulator (2026-12-01 port of the streaming frame): the 31-tap low-pass is a direct float64 convolution,
  the 95-tap ones `sig::oaconvolve` (scipy: oaconvolve float32 × float64); the power-weighted discriminator's 7-tap
  FIR runs in complex64 as Python's; band guard (64-point frame FFTs, the frames where the VTX sits at its other
  extreme); the line clock (per-line sync edge, robust `np::polyfit` line fit, detector-rate prior); ripple tones
  (float32 rfft candidates as scipy, per-window blanking fit by `np::lstsq` (SVD), all-sample refinement, harmonics by
  synchronous averaging, strong ones tracked, Horner synthesis); field-sync runs in half-lines, frame map and the
  motion-adaptive weave; sync-depth levels; sync-tip noise, 3×3 median (`ndi::median_filter`, nearest); the three
  burst gates with the floored reference, compressed-sync levels, half-width chroma median and the noise colour
  killer, comb Y/C separation and edge-directed line average (`ela`) follow `video.py`. Speed (2026-12-01, PAL
  block, 8 cores): 0.11 s (was 0.21 s): the per-line chroma filter in float, real/imag apart, tap-major (vectorised);
  the long low-passes direct and tap-major in parallel; an exact parallel 3×3 median (`median3x3`, nth_element)
  instead of `ndi::median_filter`; the guard's 16,000 64-point FFTs batched (`fft::c2c_rows`); the line-locked
  subcarrier by phasor recurrence (re-anchored every 64 samples); tone tracking / refinement / harmonics in parallel
  with the complex products written out (std::complex's `*` checks inf/nan); fast slice lengths (`_fast_fs`). What
  remains is mostly the block's own 2 M-point FFT and the slice IFFT (~25 ms). Guided filters (python `_guided`) in
  float with running-sum box means (`box_mean`, parallel; scipy: float64 `uniform_filter`), the guide's statistics
  shared by U and V; chroma()'s line-grid buffers kept per thread between frames (allocating and zeroing ~75 MB a
  frame cost more than the arithmetic). 0.11 s per 61.44 MSps block, 77 ms per 12.29 MSps one. Colour hysteresis,
  the loose field-sync search, `dropout_lines` and the line-1 start of a rolling picture as Python (the old
  line-0 start read before the colour table: a no-sync block could come out black or different run to run); the
  weave treats lines outside its table as missing. All 114 blocks of the 5740 MHz PAL capture in sequence: the same
  colour / field-sync / field / dropout decisions as Python. Frames agree with Python within
  1 grey level on at most 6 of 414,720 luma and 24 of 1,244,160 colour values, identical frame map and meta.
  Speed: 0.13–0.19 s per PAL block (Python 0.27–0.35 s), 0.24–0.29 s per NTSC block (45 MSps slice), incl. ~25 ms
  for the block's Channelizer when none is passed.

## Colour standard (research, 2026-10-21)
`chroma_standard()` ports python `chroma_standard` (NTSC / PAL-M / PAL / PAL-N from line-locked burst phasors,
both H-sync edges tried, colour null below 10 dB; 2026-10-22: per-line detrend of the burst gate and the in-band
reference grid, as Python; vectors `gen_chroma.py` and `gen_analog_vtx.py` regenerated, all identical). The `LB` Lowband table and the plugin fields (color,
color_standard, chroma_*, channel_note) and the PAL-M / PAL-N labels are ported too.
`test_rx_analog_vtx.cpp` "colour standard on synthetic composite" checks it against
`tests/vectors/analog_vtx/gen_chroma.py` (synthetic only, no capture): 5 cases, 60 assertions identical.
The capture-based analog vectors (gen_analog_vtx.py on testdata) were regenerated on 2026-12-01 for the streaming-frame
port (also covering this).

## Parity / tests
- `tools/parity.py --receivers analog_vtx,voice_fm`: 16/16 inputs identical; the NTSC VTX in
  `Analog_20260804-161815` matches in every field; no false VTX on the D_* drone captures or sweep snapshots.
- `tests/unit/test_rx_analog_vtx.cpp` (vectors: `tests/vectors/analog_vtx/gen_analog_vtx.py`): STFT power,
  normalised power and best fold bit-identical; scan profile (all 216 hypotheses) to 1e-9; every Emission
  feature (incl. ones not in the report: burst_db, vbi_us, levels) within the last printed decimal; the picture
  pixel-identical; FieldDemodulator on two blocks each of the NTSC capture, `LIVE_ANALOG_VTX_PAL_5740MHz` (PAL,
  ~411 kHz DC-DC ripple: tone canceller) and `LIVE_ANALOG_VTX_PAL_5740MHz_elrs_ghost` (PAL, ripple, ELRS
  intermod ghost at the upper band edge: band guard cuts it to +5.61 MHz).
- Timing (receiver_s, Analog capture, loaded machine): C++ 1.3–1.6 s vs Python 2.8 s; no-VTX capture 0.2–0.3 s
  vs 0.5 s. What remains is pocketfft on the slice lengths numpy uses (some have large prime factors), which the
  bit-identity requires.

- 2026-12-01: PAL V switch sign fixed with Python (+V on the lines whose burst is at +135°, ITU-R BT.470; it was
  inverted: blue showed pink, orange green). Colour ground truth `LIVE_ANALOG_VTX_PAL_5741MHz_blue_tray` (tag `tray`):
  matches Python and the tray decodes blue.
- 2026-12-01: PAL swing colour test with Python (`burst_swing` ≥ 0.35, 0.25 once on, beside the field burst): a camera
  with a half-amplitude burst stays in colour. Testdata `LIVE_ANALOG_VTX_PAL_5741MHz_weak_burst` (tag `wburst`) matches.
- 2026-12-01: tone canceller with Python (spectrum amplitude from ±1 kHz energy, mean blanking amplitude in [0.5, 3]×,
  harmonic line-rate sidebands skipped): `LIVE_ANALOG_VTX_PAL_5741MHz_ripple_sync` (tag `ripple`) matches; luma parity
  tolerance 1 pixel per 100 k off by more than 1 level (ELA near-tie, as for colour).
- 2026-12-02: blind zero-phase CMA equaliser with Python (`cma_eq`, `env_spread_db` gate 0.8 dB, NTSC chroma from the raw
  slice + its own noise killer, field-sync threshold 0.35 of the sync depth below black); SIMD-friendly loops (split
  re/im, 4 partial sums), the gate's atan2 in parallel: +~25 ms per block. Testdata `LIVE_ANALOG_VTX_PAL_5740MHz_flight_multipath`
  (tag `flight`) matches; the NTSC 5945 / weak 1.2 GHz captures match Python (meta identical, pixels ±1).
- 2026-12-02: interference bursts (`find_hits`, `conceal`, `hit_lines`; left out of the equaliser gate and the band
  guard), the line clock's prior on jittering edges (`kClockJitUs`) and the field sync by level (`vbi_runs` level
  fallback) with Python. Testdata `LIVE_ANALOG_VTX_PAL_5740MHz_wifi_burst` (tag `wifi`) and
  `LIVE_ANALOG_VTX_PAL_5740MHz_weak_level_vsync` (tag `wlevel`) match; 31 snapshots + 13 flight blocks: meta identical.
  Latency: the block's own slices from 4 polyphase FFTs in parallel and only the slice's bins combined (`PolySlicer`;
  a Channelizer passed in is still used), the 3×3 median as med3(max lo, med3 md, min hi) of column-sorted triples
  (exact), colour's discriminator and 95-tap low-passes on another thread during `raster()` (no burst to refill):
  61.44 MSps / 2 M 126 → 101 ms, 12.29 MSps / 2^19 98 → 84 ms per block (M1, interleaved runs). Tried: a persistent
  thread pool in `parallel_for` (no gain: thread creation is cheap here).
- 2026-12-05: far VTX below the FM threshold, with Python: field sync matched by the whole pattern (`vbi_match`, ±1
  half-line refinement `vbi_refine`, level grid 256), median levels, noisy luma (3.5 MHz 15-tap FIR along the line,
  then `median3x3` / `median5x5`), soft colour killer, rows held from the last frame (`long_gaps`), the line clock's
  phase from the folded sync trailing edge on a weak block (`sync_rise`: per-column `nth_element` medians in parallel;
  clean blocks learn the width and keep their phase), the noisy contrast from the picture's own white
  (`kNoisyWhite`, 95th percentile with a compressed sync), the band guard over the M2M4 noise floor (`kGuardFloorDb`).
  Testdata `LIVE_ANALOG_VTX_PAL_5740MHz_flight_weak` (tag `fweak`). Meta identical to Python on all analog tags;
  luma within 1 level except ≤ 4 pixels; the ±1 count on the weak Wi-Fi capture is 0.1–0.2 % (levels agree to
  ~1e-5, float32 medians), so that tolerance is now 1/250.
  Then the dark weak frames: a sync pulled up to the porch (`blank_fit`: the blanking template from running sums, the
  3×3 normal equations solved once; `sync_rise` also measures the picture start, `pic_w_`), a weak equalised block
  timed on the slice before the equaliser (`raster(d, ofs, dw, yk)`, `clock()`; the slice is now kept for PAL too),
  its field sync from there if the equalised one finds none, a threshold field-sync run kept only on the pattern's
  half-line (`kVbiAgree`). Below the threshold (meta `denoise`) the pixel check is looser: the slice before the
  equaliser has phase steps at ±π whose sign float rounding flips (Wi-Fi tag: 29 of 493 k samples), the robust line
  clock moves ~0.7 ns and 15 % of a noisy picture's pixels round a level off (meta identical).
  Then, with Python: the weak white level (`kNoisyWhiteQ`), interlaced / progressive learnt on clean blocks only
  (`frame_map(..., learn)`), no picture (`field_detail`, `no_picture()`: the last frame held up to `kHoldMax` blocks,
  meta `held_frame`, else the noise calmed about its mean; meta `picture_score`). Meta identical to Python on all
  analog tags; a unit test drives `no_picture()`.
