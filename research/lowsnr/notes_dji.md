# dji receiver: low-SNR and speed work (2026-12-23, bench/lowsnr)

Status: done (agent notes for the coordinator to merge into README.md, receiver README, c++/README.md, ROADMAP.md).

## What changed

### DroneID: ZC matched-filter trigger + two-symbol verifier (Python + C++)
- Before: a candidate needed the 9-symbol CP schedule score >= 0.2. Its noise maximum over a 34 ms slice is ~0.19-0.20,
  so the gate sat at the noise maximum and real bursts below about -5 dB in-band never became candidates.
- Now: on each 15.36 MSps slice (every 3 MHz) a matched filter on the root-600 ZC symbol body (1024 samples,
  ~30 dB processing gain), computed from the slice spectrum (no extra FFT of the slice), greatest-of CFAR over
  8192-sample blocks (noise mean 1), peaks >= 13 (at most 12 per slice). A ZC is time/frequency ambiguous: a burst k
  subcarriers off the slice centre peaks k*1024/601 samples late with (601-|k|)/601 of the amplitude, so the 3 MHz
  grid loses <= 1.6 dB.
- Verifier per peak: both ZC symbols (root 600 and root 147, 2192 samples apart) over every integer bin |k| <= 110
  and half-bin offsets 0 / 0.5; normalised correlation, max over +-6 samples of timing. Accept when the weaker root
  >= 0.15, the sum >= 0.34 and weaker >= 0.6 x stronger (noise maxima ~0.17 each, sum 0.30 over 2800 triggers; a
  structured interferer matching one root, 0.24 / 0.12 next to O2 video on LIVE_DJI_O2_MINI2SE_X4_DRONEID_2440MHz, is
  rejected). Windows are shared by groups of 19 k (one FFT per group, timing applied as a phase).
- Frame start: the verifier's ZC body - 3368 samples, refined to the CP schedule's own peak (+-8 samples) where the CP
  score >= 0.2. The whole frame must lie in the block.
- Carrier: the verifier's bin (integer + half-bin) and the CP-phase fraction nearest to it (accepted within 0.35 SCS).
  The old DC-null + re-slice estimate was 1-25 bins off below ~0 dB (synthetic) and is gone.
- Frame variant (9 vs 8 symbols): decided only when the CP schedule score >= 0.45; below that `droneid_frame` =
  "undetermined (...; 9-symbol extent reported)" (before: such bursts were often called 8-symbol legacy at low SNR).
- Decode gating: the external decoder runs for 9-symbol frames, and for undetermined frames only when the mean ZC
  correlation >= 0.3 (the burst of the X4 capture decodes at 0 dB in-band with a mean ZC of 0.46; a gate of 0.5 lost it, 2 of 3 noise seeds in the first sweep).
- New features: `sync` (`zc_pair` = the classic ZC test also passes; `zc_matched_filter` = below it), `zc_mf`
  (verifier correlations). Confidence 0.75 for `zc_matched_filter` bursts (0.85 classic, 0.99 decoded).
- Plugin: model block reason for an undetermined frame.

### Video: low-SNR segmentation from the TDD frame template (Python + C++)
- When the per-symbol CP test finds no run (below about -3 dB in-band), the per-symbol evidence is summed over the
  frames of the block (2.5 / 5 ms) and the best contiguous frame region is found (region z over the whole block,
  threshold 6.5; Gaussian noise 0/200 blocks); in every frame where the region's own z >= 2.5 it is a burst. DJI
  evidence (ZC test / O4 repeated reference) then runs on those symbols as before. Feature `segmentation` =
  "frame_template (...)" on such links.

### Video: slot-repetition evidence for O2/O3 (15 kHz) links (Python + C++)
- Below about -3 dB the per-symbol ZC test fails: one symbol has too little energy and, at low SNR, the carrier
  estimate is a few bins off (the ZC test is exact-sequence, +-2 bins).
- DJI sends the same ZC symbol at the same position in every slot. `_rep_evidence` correlates each slot position with
  the same position 1, 2, 3, 5 and 10 slots later (coherent sum over all pairs, normalised by the pair energies; noise
  z ~ N(0,1)); the strongest position (shortest lag within 0.6 x max) gives the ZC symbol and the slot-to-slot phase
  (= residual CFO). All copies of that symbol are de-rotated and averaged coherently, then the existing exact ZC test
  runs on the average over carrier shifts -5 / 0 / +5 bins (+ its own +-2). Needs >= 4 pairs.
- Used when the classic per-symbol evidence fails (and for candidates with scan fold z 6...8, below the old scan
  threshold 8: `Z_WEAK` = 6; 30 kHz candidates are not taken below 8). It only reports a link when the exact ZC test
  passes on the averaged symbol, so it adds no unstructured detections.
- Synthetic O2 20 MHz (root 1025): before, -6 dB in-band failed (carrier 3 bins off); now -6 and -9 dB detected (2/2),
  -10 dB 1/2, -11 dB 0/2. At -12 dB the scan fold itself (z ~5) is the limit.

### Video scan: coarse-to-fine (Python + C++, speed)
- Every 3rd scan centre first; the full 1 / 2 MHz grid only within 3 centres of a coarse centre whose fold z >= 0.65 x
  the scan threshold. With 0.5 the candidates were identical to the full grid on all 5 case captures + the 2 unit-test
  captures, clean and with added noise (3 levels): `scratchpad scan_cmp`. Python scan 5.2-5.9 s -> 2.2-6.3 s (busy
  bands gain little). 0.65 with the scan threshold 6 (`Z_WEAK`) keeps the same absolute trigger (~3.9 vs 4).

## Results (bench/lowsnr sweep, 3 noise seeds; threshold = lowest level passing in >= 2/3 seeds)

Tags: before `out/lowsnr/dji_base` (HEAD code), after `out/lowsnr/dji_v1` (all levels) + `dji_v2` (DroneID 3..-6 dB after
the decode-gate fix). In-band SNR as sweep.py measures it. The machine was heavily loaded (load 8-15, ~20 queued data
jobs); Python times swing 2x between runs.

| signal (case) | detect before -> after | decode before -> after | target (targets.md, E) | gap | Python s/block clean (before -> after) | C++ s/block (si_analyze --enable dji, 4 / 1 threads) |
|---|---|---|---|---|---|---|
| DroneID (dji_droneid, X4) | -3 -> **-13 dB** (-13: 2/3) | 0 -> 0 dB (3/3) | detect ~-15, decode +2...+4 | detect ~2 dB; decode 2-4 dB better than target | 32.7 -> 13.1 | 5.4 / 7.7 (payload decoder not in C++) |
| O2 video (dji_o2, Mini 3) | -3 -> -3 dB (-6: 1/3) | root id = detect | ZC -15...-18; CP-only -8...-10 | ~12 dB (real capture); synthetic O2 now -9 dB (was > -6) | 31.1 -> 13.0 | 5.1 / 7.9 |
| O4 video (dji_o4, Mini 4 Pro) | 0 -> 0 dB | root id = detect | same | ~15 dB | 19.5 -> 13.2 | 4.5 / 7.4 |
| RC uplink (dji_uplink) | 6 -> 6 dB | - | none listed | - | 22.1 -> 9.3 | 2.7 / 5.5 |
| O4+ (dji_o4plus) | not a dji-receiver signal (labelled by digital_vtx); case has no target with receivers [dji] | | | | | |

C++ times include loading the file and the whole pipeline (energy detection, spurs, channelizer) with only dji enabled.
Parity, per-block C++ (parity.py): 3.6-7.2 s vs Python 9.6-17.4 s on the 5 case inputs. Nothing is in milliseconds yet:
the dji receiver's cost is the capture-wide video scan (fold of the CP metric on every 1/2 MHz centre), the per-link
segmentation and the DroneID slices (every 3 MHz over 56 MHz).

Synthetic checks (scratchpad, not in the sweep):
- DroneID synthetic (detect_droneid only, random carrier +-20 MHz): 0 dB 6/6, -12 6/6, -13 5/6, -14 5/6, -16 0/6;
  noise-only 0 false. Carrier error < 2.2 kHz. ~0.3-0.6 s per call (Python, loaded machine).
- O2 20 MHz synthetic (root 1025): -6 and -9 dB detected (slot-repeat evidence), -10 1/2, -11 0/2.
- Frame template on Gaussian evidence: 0/200 false at 6.5.

## Tests
- Python: `tests/test_dji_lowsnr.py` (new: synthetic DroneID at -12 dB, 2 seeds, `sync = zc_matched_filter`; noise-only
  blocks, 3 seeds, no DroneID), `tests/test_droneid_frames.py` (6), `tests/test_modularity.py`: 60 passed.
- C++: `si_tests -tc="*dji*,*droneid*"`: 11/11 cases, 562 assertions (vectors regenerated: `vectors/dji/ref.json` via
  gen_dji.py, `vectors/droneid_frames/cases.json`; the .cf32 inputs are unchanged, same md5).
- Parity `--receivers dji` on the 5 case inputs: 4/5 identical; LIVE_DJI_O2_MINI2SE_X4_DRONEID_2440MHz differs only by
  the DroneID decode status (Python success, C++ partial): the DroneID payload decoder is not ported to C++ (unchanged
  from before, c++/README.md row). 17/17 dji signals and 22/22 energy signals matched.

## Open issues / not done
- **Speed: not milliseconds.** 2-3x faster in Python, but still ~10-13 s Python / 3-7 s C++ per 2^21 block with dji alone.
  Next steps: compute the video scan from the shared block FFT on a coarser decimated grid, gate DroneID slices with
  one wideband ZC matched filter, and reuse the pipeline's Channelizer spectrum.
- **Video below -3 dB on the real captures:** the synthetic O2 reaches -9 dB, but the real Mini 3 capture only -3 dB
  (-6 dB 1/3) and the O4 capture 0 dB. The capture-wide CP scan (fold z) and the per-symbol segmentation of fragmented
  real bursts set the limit. Not done: a coherent slot-repetition scan (lag 1 slot, fold over the slot) as the
  trigger, and O4 low-SNR evidence from the frame-start ZC-601 repetition. These are the way to the -15 dB target.
- **RC uplink unchanged (6 dB):** the hop detector is core/ofdm15k (scan + energy refine) with the find_peaks 0.3 and
  ZC 0.45 gates; core is outside this agent's scope. Idea: a ZC-pair repetition scan (lag 822 samples at 1.92 MSps).
- **dji_o4plus case:** O4+ is labelled by digital_vtx (sync fingerprint), not by the dji receiver; with receivers
  ["dji"] the clean run has no target. The case should list digital_vtx.
- **DroneID decode below 0 dB:** the external decoder (../droneid-decoder-reference) fails at -3 dB on the X4 capture
  even with the carrier +-6 kHz and timing +-1 sample (dec_dbg4); improving it (channel estimate over both ZC
  symbols, soft turbo input) is in that repo, not here. The C++ DroneID payload decoder is still not ported.
- **Not verified:** scan_cmp (coarse scan = full-grid candidates) was checked with SCAN_LOW 0.5 / scan threshold 8,
  not re-run with 0.65 / Z_WEAK 6 (same absolute trigger, 3.9 vs 4.0). The full regression and full parity were not
  run (as instructed).

## Doc text for the coordinator

README.md signal table, dji rows (append to the "how" column):
- DroneID: "ZC matched filter (root 600) on 15.36 MSps slices every 3 MHz + two-root verifier over every bin;
  detection to about -13 dB in-band (X4 capture, 2/3 seeds), decode (external turbo decoder) to 0 dB; frames too weak
  to tell 9 from 8 symbols are reported `droneid_frame` = undetermined; features `sync`, `zc_mf`."
- OcuSync video: "below the per-symbol CP test, burst segmentation from the TDD frame template and DJI ZC evidence
  from slot-to-slot repetition (coherent average of the repeated ZC symbol); synthetic O2 detected to -9 dB in-band;
  coarse-to-fine capture scan."
Limitations: "DJI video on real captures: -3 dB (O2) / 0 dB (O4) in-band; RC uplink +6 dB; per-block time ~10 s
Python, 3-7 s C++ (not yet milliseconds)."

receivers/dji/README.md: the DroneID section and the video-segmentation section as in "What changed" above;
new features `sync` (zc_pair | zc_matched_filter), `zc_mf`, `segmentation` (video); confidence 0.75 for
zc_matched_filter DroneID.

c++/README.md dji row: "+ low-SNR DroneID (ZC matched filter + verifier), frame-template segmentation, slot-repeat ZC
evidence, coarse-to-fine scan (2026-12-23, `vectors/dji`, `vectors/droneid_frames`); parity --receivers dji 4/5
case inputs identical, the 5th differs only by the unported DroneID payload decoder."

ROADMAP change-log line: "2026-12-23 dji low-SNR: DroneID detect -3 -> -13 dB (ZC matched filter + verifier), decode
0 dB kept; video frame-template segmentation + slot-repeat ZC evidence (synthetic O2 -9 dB; real O2 -3 dB, O4 0 dB
unchanged); scan coarse-to-fine; Python ~2.5x faster; Py + C++, si_tests 11/11, parity 4/5 (DroneID payload decoder
not in C++)."
