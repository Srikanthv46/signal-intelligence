# HDZero video: own decoder (bench)

Goal: HDZero picture from IQ, best possible at low SNR, then live in signal-vault (like analog video).
Decisions (user, 2026-12-09): our own decoder (Python → C++), Kepyur (GPL-2.0) only as an output oracle;
every constant re-measured from our own captures (no tables taken from Kepyur).

Data: `signal-vault-data/captures/2026-12-09/pluto/SWEEP_2bands_5150-5850MHz_HDZERO_…` (56 × 2^21 at 61.44 MSps,
LO 5652.32 MHz, VTX on R1 5658 → offset +5.68 MHz). Kepyur `hdz_replay` (oracle) gives a frame on 53 of 56.

## Front end (`frontend.py`), measured 2026-12-09 on `152438_561`
- 61.44 → 27 MSps (`resample_poly` 225/512) after mixing the offset out.
- Timing + clock: CP metric folded per 32 symbols, sub-sample peak, line fit → VTX clock −4.8 ppm against the
  Pluto; fractional CFO +828 Hz, integer +1 carrier (continual-pilot coherence).
- Per symbol: FFT 8 samples inside the CP, fractional start removed (`k·(8 + frac)/N` ramp).
- **Pilots (our measurement):** 25 continual (the library's list wrongly has −211: coherence 0.03), scattered
  at k ≡ 4, 28, 20, 12 (mod 32) on symbol phases 0..3 (−8 per symbol). All pilot values are **real ±1, fixed per
  carrier, random sign** (pilot²: neighbour coherence 0.98; after equalising p = 1.003 + 0.019j median).
- Channel: static over the 32 ms block → pilots averaged over the whole block (after per-symbol common phase +
  gain from all pilots); h² fitted in the delay domain (echoes ≤ CP), square-rooted carrier by carrier, then h
  fitted with the pilot signs (`pilot_channel`).
- Empty: centre carriers −8..−1, 1..3 (0 = pilot). Deep notch at −85..−69 in this capture (to check: VTX or
  multipath; Kepyur notes one at 64–80 on its adapter).
- **Constellation: hierarchical 16-QAM.** Levels ±0.33, ±0.72 of the pilot amplitude: four well separated
  quadrants (sign bits, half-spacing 0.33) each with a 2×2 sub-grid (fine bits, half-spacing 0.20).
  The sign bits have ~6 dB more margin than the fine bits.
- Noise: per-carrier σ (per dimension) 10/50/90 % = 0.072 / 0.096 / 0.135 → fine-bit error ~2 % per dimension
  on a typical carrier (~4 % of cells), sign bits ~3e-4. Band edges (±430–444) and the notch are much worse.
  This, not the decoder, is what the speckle is: +3 dB → ~0.2 %, +6 dB → ~2e-5 (clean).

## Frame structure (measured 2026-12-09, all 56 snapshots)
- Frame = 426 symbols. Preamble/training symbols are copies of one QPSK symbol: correlation with the frame's
  preamble template 0.88–0.98, picture symbols ≤ 0.09 (robust at low SNR; the QPSK-ness test fails on weak frames).
- Frame symbol 0 and 3..15/16 = preamble; 1 and 2 are different (header?); the picture starts at the first
  non-template symbol after the run. 2–3 training copies sit at varying positions inside the frame (e.g.
  20/129/320, 38/197/356, 75/234) and at 425; they are skipped.
- Picture cells: per picture symbol, data carriers from the highest down, without pilots, the empty centre and
  −9..−11 (data link). Bits per cell: Isign, Qsign, Iouter, Qouter, then a fixed XOR per (pilot phase, carrier).
- Channel: pilot signs are fixed per carrier (`pilot_signs.npy`, measured from `152428_268`); the channel is taken
  per pilot with that sign, interpolated locally (follows the notch), refined per carrier from ~800 decided cells.

## Oracle preview (scratchpad only)
Our cells + bit order + an XOR table learned from Kepyur's own output → Kepyur's picture stage. Agreement with
Kepyur's cells 0.60–0.93 (all 53 frames aligned); fewer damaged blocks than Kepyur in 52 of 53 frames
(heuristic 23 % vs 28 %). The XOR table and the DCT stage must still be re-measured by us (user decision).
Temporal repair from snapshots 0.3 s apart ghosts motion: only for consecutive 60 fps frames.

## Second capture (2026-12-09 16:05, `signal-vault-data/captures/2026-12-09/pluto/5652MHz_HDZERO_…`)
69 × 2^21, LO 5652.00 MHz (offset +6.0 MHz), one static desk scene with OSD on (not the scene list).
Kepyur EVM −15.7…−20.6 dB. Status packets `99 41 52 44 55 …` (0x99 = 720p60; "ARDU" = ArduPilot FC); OSD in 44
snapshots: STAB, 0:00, "…ORS: CHECK FRAME CLASS AND" (ArduPilot pre-arm). Fixes made on it:
- residual sample-clock error tilts the carriers' phase linearly in time (±5°/100 carriers at the block ends):
  tracked per symbol from the continual pilots, line fit over time (`cells.demod_block`) → ±0.7°;
- frame start from the preamble copies (corr pattern 0 high, 1–2 low, 3..12 high), not a QPSK test (picture
  symbols reach QPSK-ness 0.6 at good SNR).
Oracle preview: all 62 frames aligned (≥ 0.81 agreement with Kepyur); cell errors on consensus-stable cells
ours 9.0 % mean vs Kepyur 10.9 %, ours better in ~35 of 61 frames (modest gain at good SNR).

### Why speckle remains at good SNR (measured on `160519_399`)
- The raw signal is ~29–31 dB over the noise in the lower band half, but the band has a ~20 dB fade around
  carriers 250–420 (spectrum 64–70 dB against 85–87 dB): per-carrier EVM −11…−16 dB there, −18.5 dB elsewhere.
  Most fine-bit errors sit on those carriers. Errors are white (|corr| < 0.1 across carriers and symbols), radial ≈
  tangential: no residual phase/timing structure left to track (per-symbol phase polynomials, time-smoothed
  channel: < 0.6 dB). The −18.5 dB floor elsewhere has no out-of-band regrowth → not receiver overload.
- Each 16 × 8 unit (62 cells; 60 per row, raster order) decodes independently (one flipped cell changes only its
  own 16 × 8 pixels), and its cells are variable-length coded: two consecutive frames of a still scene agree on only
  30–40 % of cells, and the fade hits the same units in every frame (frame N+1 starts at the same cell offset), so
  per-cell or per-unit voting across frames helps little.

### Soft-decision unit repair (scratchpad `run2/fix.py`, preview on the oracle back end)
Per unit, candidates = the decided cells; each of its 40 likeliest single-cell corrections and pairs/triples of
the 8 likeliest (each cell's distance to its decision boundary over that carrier's noise → error probability);
the same unit from the neighbouring frames of the block (previous frame's tail aligned by agreement). Choose the
candidate minimising  edge mismatch with the neighbours / T + Σ log((1−p)/p) of the flips (T = 3), 3 rounds.
Scored against the still scene's per-pixel median of all 62 frames (independent of the repair):
blocks off by > 25: 6.1 % → 3.1 %, PSNR 22.7 → 24.8 dB, better in every frame. Bilinear concealment of what
remains adds nothing (it hides real texture at loose thresholds). Repair needs only unit decodes, so it fits the
live path.

### OSD
Icons come from the goggles' font for the FC the status names (`ARDU_000.bmp`, github.com/hd-zero/hdzero-goggle
`mkapp/app/resource/OSD/FC/`, MIT; 16 × 32 glyphs of 24 × 36, grey 7f7f7f transparent; code + 256 = second page).
The snapshot capture (32.5 ms every ~0.32 s, ~10 % of the time) holds 0–5 data-link packets each (24 of 69 none),
so the screen fills only as packets happen to be caught; the goggles see them all. A continuous recording, or
the live view keeping the screen over time, fills it.

### Time-varying channel + TX mirror image (study 2026-12-09, scratchpad `fe_study/demod_tv2.py`)
- The fade moves within a 2^21 block (160523_901: fade pilots turn up to 157° and change 9 dB early→late; a good
  block 5°): per-carrier channel tracked in time (pilots, triangular ±4 symbols, interpolated per symbol; DD
  refinement over ±24 symbols, leave-one-out, guarded to within 45° of the pilot grid against 16-QAM 90° slips).
- The VTX leaks carrier −k into k (TX IQ image), −36 dB at the centre rising to −20 dB at ±440, the same in every
  block: fitted per block as a cubic in k from decided cells and subtracted (+1.0–1.9 dB outside the fade).
- `pilot_signs.npy` has 180° steps between pilots −356/−348 and 428/436; the static interpolation crosses zero there,
  so carrier −352 was wrong in every frame (20 % agreement with the oracle against a 96 % median) and 432/433 at
  ~60 %. Fix: each carrier's quadrant = majority of its ±4 neighbours (the XOR table, relearned, absorbs the 180°).
- Per-cell error probability uses σ_k / (|H(n,k)| / rms_n |H(n,k)|) (deep momentary nulls are not confident).
- Fade carriers are now at the receiver's thermal noise (out-of-band noise × 1/|h|² predicts the error); the rest is
  ~4 dB above it (TX distortion floor). Not helping (held out): polynomial-in-time channel, pooling neighbour
  carriers, RX IQ image, own-carrier nonlinearity, neighbour leakage.
- Result (61 frames, against the still scene's median): damaged blocks one copy 5.6 → 4.2 %, after unit repair
  3.0 → 2.3 %, PSNR 24.9 → 25.4 dB; worst frame 475 → ~270 blocks. One block (160527_113) loses its frame start
  with the new front end (fallback to the old one in the preview). Per-carrier agreement with the oracle, median
  0.966; lowest now the fade carriers (0.74–0.77), i.e. noise.
- What remains is noise on the faded carriers with one antenna: needs a second RX channel (MRC) or a better antenna
  position, not more channel estimation.

### Time-guided repair (2026-12-18, `../ext/hdz_scratch/run2/fix3.py`, offline preview only)
Every frame copy of a block (the whole frame and the parts of its 60 fps neighbours) is repaired with an extra cost:
distance to the per-unit median of the neighbouring snapshots (±2), used only where those agree (still scene; motion
→ weight 0); per unit the best repaired copy; a unit still far from an agreeing reference with poor radio
reliability is filled from it (0.6 % of blocks). Scored against a leave-out reference (median of the frames more than
2 snapshots away): damaged blocks 2.38 → 1.90 %, worst frame 349 → 259, PSNR unchanged (25.3 dB). Needs neighbouring
snapshots, so not in the live path yet. The worst snapshots (moving fade, 16:05:21–24) improve least.

### Low-SNR captures (2026-12-18 17:00 and 17:31, `signal-vault-data/captures/2026-12-18/pluto/5630…5690MHz_HDZERO_…`)
382 blocks, LO 5630–5690 MHz, gain 40/60/65 dB, VTX on R1 (~5658 MHz), the drone **flying** (aerial city view, a
new scene every block). The link is weak: in-band SNR 0–10 dB, pilots ~8 dB over the noise, oracle EVM −7…−10 dB
(12-09: −16…−20). 337 blocks hold the whole link (LO 5640–5670); the oracle locks on 35. Working files:
`../ext/hdz_scratch/d18`.
- **What limits the picture is the radio, not the channel estimate:** the channel is static over a block (pilot
  coherence flat to 256 symbols), the estimate adds < 1 dB (pilot-only W=64 vs current: −0.6 % sign errors).
- **The picture is layered (renderer as a black box, clean 12-09 frame):** the sign bits carry the units' structure
  (one flipped sign bit: up to 57 % of units damaged, 5 % sign flips: 47 %); the outer/inner bits only refine
  values (one flip: |dpx| 1–2, never a damaged unit; 20 % flips: 6 %). At 6 dB SNR the fine bits are wrong ~25 %,
  the sign bits ~6 % per bit.
- Synthetic test (`d18/synth.py`): clean 12-09 blocks + white noise at 27 MSps, damaged units against the clean
  decode. Noise −6 dB (relative to the block) ≈ these captures.
- Fixes (all in `live.py` and `cpp/`, each behind an environment switch, default on):
  1. `HDZ_TRAINW`: preamble / training-copy test weighted by each carrier's channel power, threshold 0.3 (unweighted,
     the noise of faded carriers pulled training copies below 0.5 at ~6 dB and every later cell shifted: the
     picture turned to noise); the preamble end is one test on frame symbol 16 (the run is symbols 3..15 or 3..16,
     406 picture symbols in every frame), so a dip inside the run cannot start the picture early. A preamble cut by
     the block start: the next one; a frame missing only preamble symbols is used when no frame is whole.
  2. `HDZ_SIGNREP`: per-cell soft information on the sign bits (alternative = nearest point across zero); repair
     options = sign flips + fine-bit flips ranked after a penalty `HDZ_FINEPEN` = 1.5 (tuned: 0 / 1.5 / 3 / 6).
  3. `HDZ_ALIGNREL`: a neighbouring frame copy is also accepted when its best shift stands out (>= 1.6 x the median
     agreement, >= 0.12): the right shift is found even at 6 dB, but its agreement fell below the fixed 0.17.
  4. `HDZ_PEMAX` = 0.21: no picture when the frame's mean sign-bit error probability per cell is higher (12-18: up
     to 0.17 the scene shows, 0.17–0.21 snowy but often recognisable, above 0.21 noise only); the viewer keeps the
     last picture. The value is in the picture's meta (`sign_err`), and signal-vault shows it as the radio link
     rating.
  Tried, not kept: pilot-based noise level for the flip likelihoods (`HDZ_SIGFIX`, off: x1.6 at 6 dB but no gain,
  slightly worse); full repair (40 singles, 8-pair pool, 3 rounds): −3 points at 6 dB for 2x the time.
- Results, synthetic (3 blocks, damaged units): noise −12 dB 2.30 → 2.35 %, −9 dB 55 % (2 of 3 blocks lost) →
  7.6 %, −7 dB lost → 16.3 %, −6 dB 99.9 % (all lost) → 23.6 %.
- 12-09 (good SNR, 61 pictures in order): 1.81 → **1.72 %** damaged blocks, PSNR 25.33 → 25.42 dB, worst frame
  347 → 240 blocks; 65 of 69 captures give a picture (61 before).
- 12-18 (337 blocks): pictures 79 → **109** (oracle 35), none lost; the shared blocks visibly cleaner (one that
  was pure noise from a training-copy slip now shows the scene).
- C++ = Python: 0 differing blocks on 32 pictures (12-09 and 12-18, with every new path); ~335 ms per picture on
  12-09 (was 313), ~450 ms on the weak 12-18 blocks (more copies repaired).

## Live view in signal-vault (interim, 2026-12-18)
User decision: until our own pixel stage exists, the viewer shows HDZero with **our bits + Kepyur's pixels**.
- `live.py` `HdzeroDecoder.process(iq, fs, fc)`: link mixed to 0 Hz, resampled to 27 MSps → `tracking.demod_iq`
  (the time-varying channel front end, from the 2026-12-09 study) → frame start → cells with soft information →
  descramble (`xor_table.npy`) → unit repair (`HDZ_REPAIR` = off | fast | full) → pixels by `hdz_replay --from-bits`
  (Kepyur, GPL-2.0, run as a **separate program**, never imported or linked; `HDZ_REPLAY` = its path, default
  `../ext/hdz_scratch/kbuild/hdz_replay` beside this repo, Kepyur pinned at bd401c4 + the OSD-code print patch).
- signal-vault: `intel/hdzero_video.py` loads `live.py`; an "HDZero digital FPV video link" row enables
  "▶ View feed" (same window as analog). Live blocks and capture folders both play.
- Repair v5 (time-guided, causal: the last 4 pictures) runs live: bench score **1.81 % damaged blocks, 25.33 dB**
  on the 61 pictures of 2026-12-09 16:05 (the offline v5 preview gives 1.90 %, v4 2.38 %).
- Low-SNR fixes (2026-12-18, see "Low-SNR captures" above): 1.72 % / 25.42 dB on the 61 pictures, ~335 ms.
- **C++ backend (`cpp/`, 2026-12-18): ~310 ms per picture** (mean 313, median 310, max 395 ms over 61 pictures;
  Python 2.6–4.5 s, the first live version ~7 s), **the same pictures**: 0 differing blocks against the Python
  decoder on 6 pictures in order, 1.81 % / 25.33 dB on all 61. `live.py` `from_fields` uses it when
  `cpp/build/libhdz_live.dylib` is built and newer than its sources (`HDZ_BACKEND` = auto | cpp | python).
  - build: `cmake -S bench/hdzero_video/cpp -B bench/hdzero_video/cpp/build -G Ninja -DCMAKE_BUILD_TYPE=Release &&
    nice -n 19 ninja -C bench/hdzero_video/cpp/build -j2`; `HDZ_PROF=1` prints the time of every stage.
  - front end (`front*.cpp`): to 27 MSps + `tracking.demod_iq`, the same 16-QAM decisions as Python in all 51 M
    cells of 69 captures (`front_parity.py`), ~76 ms per block.
  - the rest (`cells`, `repair`, `render`, `api`): frame copies, alignment, time guide, repair, choice, concealment.
    Exact speed-ups, all checked to give identical pictures: in round 2 only units at or beside a round-1 change are
    tried again (the others cannot change); each distinct unit is drawn once (repeats and recently drawn units are
    copied: a unit's pixels depend only on its 62 cells); 2 `hdz_replay --serve` processes draw at once; candidate
    scores in integer arithmetic (exact) on 2 threads; copies, alignment and per-copy preparation on threads.
  - per picture now: front end ~85 ms, copies ~30, alignment ~23, time guide 13–38, flip likelihoods ~30, drawing
    + scoring ~100–130.
- `xor_table.npy` was learned from our cells against the oracle's bits (60 snapshots, purity 0.94): to be
  re-measured from our own data with the pixel stage. Nothing of this goes into python/ or c++/.
- Bench working files (captures converted, oracle build, preview scripts) live in `../ext/hdz_scratch` (durable;
  the session scratchpad was wiped twice). `replay.py` there rebuilds the preview scripts from the session logs.
- To watch live: the Pluto at 61.44 MSps with the HDZero channel within ±19 MHz of the LO (e.g. LO 5652 MHz for
  R1 5658), `sv gui`, Signal Intelligence tab, live analysis, select the HDZero row, "▶ View feed".
- **OSD in the live view (2026-12-18, `osd.py`):** the characters come in the data link, not the picture. A worker
  thread hands the newest block (40 MSps ci16 x16) to `hdz_replay --osd` (Kepyur, separate program) and keeps the
  50 x 18 screen (a cell holds its character until a new one arrives); the picture is shown on the goggles' 1280 x 720
  screen with the characters on top. Blocks are skipped while the worker is busy (~56 ms per read), so the picture
  never waits; ~50 ms more per picture from the shared CPU. Live check 2026-12-18 (LO 5660, gain 62 dB): 20 blocks
  filled the screen (STAB, 30.6 V, 3.83 V/cell, 7 satellites, RSSI 0, "PREARM: RC NOT FOUND"). `HDZ_OSD=0` turns it
  off; `HDZ_OSD_FONT` = font (default `../ext/hdz_scratch/font/ARDU_000.bmp`).
- **Latency, exact (2026-12-27):** 406 → **318 ms** mean per picture on this Mac (66 pictures: the 69 snapshots of
  2026-12-09 16:05 from `ext/hdz_scratch/run2/cs16` in time order + `testdata/live/LIVE_HDZERO_5658MHz`), every
  picture byte-identical to the version before. All splits leave each value computed by the same expression (no
  floating-point sum crosses a split; the alignment histogram is integer counts):
  - renderer: cache lookups on 4 threads, cached units' pixels copied while the oracle draws, the new units'
    copies and cache stores on threads (renderer 120 → 95 ms; drawing itself ~54 ms in the oracle processes);
  - 3 `hdz_replay --serve` processes by default (2 and 4 were slower here; `HDZ_SERVERS` overrides);
  - front end: symbol FFTs on 4 threads (own plan each), track setup / sweeps / image step row-parallel with the
    running column sums built afterwards per column (86 → 66 ms);
  - frame copies: cell positions first, then every cell on 2 threads per copy (36 → 25 ms inside `frame_copies`);
  - time guide (medians, levels, per-unit spread) on 4 threads (35 → 18 ms); alignment histogram on 2 threads
    (24 → 18 ms); per-unit cost on 4 threads (18 → 15 ms).
  - per picture now: front end ~66, copies ~36, drawing + scoring ~52 x 2 rounds, guide ~18, alignment ~18, cost
    ~15 x 2, pick ~10, to 27 MSps ~9. Bench: `latency_bench.py OUTDIR` (HDZ_PROF=1 for stage times) + `latency_cmp.py A B` (pictures as .npy).
- Not yet: our own data-link (OSD) decoder; the front end of the next block while the current one is repaired
  (more pictures per second, not lower latency per picture); drawing is bound by the oracle processes until our own
  pixel stage exists.

## Own pixel stage (black-box, started 2026-12-27)
**Parked 2026-12-27 (user): keep Kepyur `hdz_replay` for the pixels for now; resume from "Next" below.**
Method: Kepyur's `hdz_replay --serve` only as an output oracle through `oracle.py` (units in, pixels out; its source
is not read). Probes and their outputs: `ext/hdz_scratch/pix/` (`p1_bits.py`, `p2_vals.py`, `p3_real.py` + `.npy`).
- A unit (62 cells, 16 x 8 pixels): cells 0-21 = left luma block Y0, 22-43 = right luma Y1, 44-52 = Cb, 53-61 = Cr
  (one 8 x 8 chroma block per unit, chroma at half horizontal resolution). Colour conversion close to JPEG /
  BT.601 YCbCr -> RGB (to be measured exactly).
- The all-zero unit is mid grey (127-129); from zero, 40 of 62 cells change nothing for any value, sign-bit flips
  change nothing anywhere: zero is not a neutral context (a scale / mode field or a variable-length stream).
- Flips in 300 real units (`kbits/160519_399`): the fine bits (cell bits 0-1) at fixed places map to the same
  coefficient in every unit (Y0: cell 10 bit 1 = DC, cell 11 bits 0/1 = (0,1)/(1,0), cell 12 bits 0/1 = (2,0)/DC;
  same pattern for Y1 at 32-34, Cb at 49-51, Cr at 58-60). The sign bits (2-3) map to different coefficients in
  different units (10-30 % agreement): a variable-length stream, most likely in the sign bits (the robust layer).
- Next: the sign-bit stream structure (bit order across cells, code tables), the fine-bit fields, quantisation per
  coefficient, IDCT rounding, colour conversion; Python decoder pixel-identical to the oracle on all real units of
  `run2/kbits`; then C++ in place of `render.cpp`'s oracle calls, latency benchmark with identical pictures.

## Probes
`probe1..11.py`: the measurements above, in order (timing, pilots map, pilot statistics, constellation, levels).

## Next
1. Frame sync from the preamble (17 symbols / 426), cell order per frame.
2. Scrambler: per (pilot phase, carrier), measured from the cell statistics over many frames.
3. Picture format (DCT units, bit order, quantisation): needs controlled-scene captures (see the request in the
   session; black, white, grey levels, colour bars, gratings), each a few seconds, VTX close, attenuated.
4. Soft decisions + concealment (confidence per cell; previous frame for bad blocks), then Python receiver,
   C++ + `libsi_video`, signal-vault live view.
