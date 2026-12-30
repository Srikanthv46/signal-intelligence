# analog_vtx + voice_fm low-SNR / latency work (2026-12-23) — notes for the coordinator

Scope: `analog_vtx` (FM PAL/NTSC FPV video) and `voice_fm` (NBFM voice). Bench sweep tags `analog_base` (before)
and `analog_new` (after), `bench/lowsnr/sweep.py`, cases analog_pal / analog_ntsc / voice_fm.

## Results vs targets (research/lowsnr/targets.md)
| signal | target (flag) | before | after | Python s/block | C++ s/block |
|---|---|---|---|---|---|
| analog PAL 5740 (detect + line/standard lock) | detect +2..+4 dB (E), picture 10–12 dB | ≥ −10 dB (lowest level tested) | ≥ −13 dB (2/3 at −13, 0/3 at −16) | 2.1–3.0 → 1.4–1.6 (loaded machine) | 0.60–0.98 → 0.62–0.94 (incl. picture) |
| analog NTSC 5945 | same | ≥ −10 dB (lowest tested) | ≥ −16 dB | 2.3–2.9 → 1.4–1.6 | 0.84–0.99 → 0.84–1.01 |
| NBFM voice with CTCSS (synthetic, 12.5 kHz in-band SNR, 0.8 s) | detect −3..−5 dB (E); decode CNR +4..+6 | ≥ 12 dB | ≥ −6 dB 3/3 (88.5, 203.5 Hz) | detect 1–2 ms | ported, same |
| NBFM voice with DCS (synthetic) | same | ≥ 12 dB | DCS 023 ≥ −3 dB 3/3; DCS 754I + speech 2/3 at 0–6 dB | 1–2 ms | ported |
| NBFM voice, no sub-audio code | same | ~12 dB | unchanged ~12 dB (weak path refuses without a code) | | |
| voice_fm sweep case (LIVE_868MHz 861.3456 MHz) | — | fails at every level | fails at every level | 0.4–0.7 | 0.03–0.04 |

Analog detection is far below the +2..+4 dB estimate (the target is beaten by the line-rate correlator, a
known-structure method, not energy). Decode for analog here = line rate + standard + field lock; picture quality at
those levels is noise (FM threshold ~10 dB, physics).

The voice_fm sweep case is not a valid target: 861.3456 MHz in LIVE_868MHz is NXDN (testdata/README), labelled
"Analog FM voice" by a pre-existing false positive (short 34 ms block, 4FSK passes the voice tests). Suggest the
coordinator replaces the case with a real NBFM capture (PMR446 with CTCSS) or a synthetic one.

## What changed
analog_vtx (Python + C++, parity below):
- `grid_line_rate`: harmonic method — per 0.25 ms block one fold (2048 bins) → rfft harmonics; each ppm hypothesis
  is a phase-rotated harmonic sum weighted by sinc² × box Dirichlet². Same accuracy as the per-hypothesis fold
  (12 synthetic cases 3 to −13 dB: 1.26 vs 1.24 ppm rms), ~20× faster (no BLAS in the loop).
- `Scanner` (Python; C++ already had it): every (standard, ppm) hypothesis folded once, the masked re-scans reuse it
  (bit-identical to before on 5 synthetic cases).
- `tf_power`: strided frames, returns the per-bin median reused by `_characterise` / `line_locked_spectrum`.
- Duplicate emitter: a second detection 3–12 µs after a VTX's sync phase with its sync tip in the VTX band is
  absorbed (`BLANK_US = 12`; a −10 dB PAL case was reported twice).
- Files: python/spectrum_intel/receivers/analog_vtx/detector.py, README.md; c++/src/receivers/analog_vtx/detector.cpp,
  README.md; c++/tests/vectors/analog_vtx/*.json regenerated; new python/tests/receivers/test_analog_lowsnr.py.
- No video DSP changed (libsi_video does not need a rebuild for this).

voice_fm (Python + C++):
- Weak-carrier path: candidates 4 dB above a local floor (median of 1 kHz bins 15–100 kHz either side, unbiased),
  keying by statistics (10 ms frames, 1 + 4/√BT; block 1 + 6/√BT), Rician envelope-cv gate, centroid re-centring,
  a ±1.2 kHz pre-detection discriminator for CTCSS/DCS. Reported only when a standard CTCSS tone or a DCS code is
  verified (label nbfm_voice[_svc_chN], conf 0.5–0.9, features `weak_signal`, `keying_resolved`). Without a code
  a weak carrier is not reported (no new false alarms).
- Strong path: "modulated" now needs deviation ≥ max(300 Hz, 2 × the FM-noise deviation at that SNR); CTCSS needs
  ≥ 60 Hz tone deviation (`CTCSS_MIN_DEV`).
- False-alarm stress (896 runs: noise, CW, hum FM, 2FSK, DMR, NXDN, POCSAG, AM at 20..−6 dB): HEAD 45 false voice
  reports, now 15 (all pre-existing short-block strong-path 4FSK); the weak path adds zero.
- Files: python/spectrum_intel/receivers/voice_fm/{detector.py, subaudio.py, plugin.py, README.md};
  c++/src/receivers/voice_fm/{detector.cpp, detector.hpp, subaudio.cpp, subaudio.hpp, plugin.cpp, README.md};
  python/tests/receivers/test_det_voice_fm.py (2 new tests); c++/tests/vectors/voice_fm/gen_voice_fm.py + new
  weak_ctcss / weak_dcs / cw18 vectors; c++/tests/unit/test_rx_voice_fm.cpp.
- `FieldDemodulator` / `VoiceDemodulator` APIs unchanged.

## Tests
- Python: test_det_voice_fm 10/10, test_am_voice pass; test_analog_video + test_analog_color +
  test_analog_color_standard + test_modularity 86 passed; test_analog_lowsnr 3/3.
- C++ si_tests "*analog*,*voice*": 25/25 test cases (5257 assertions).
- Python rerun after the dup fix: analog video/colour/colour-standard/lowsnr + voice_fm + am_voice + modularity:
  104 passed.
- Parity (analog_vtx,voice_fm, --refresh) on Analog_20260804-161815, LIVE_868MHz, LIVE_ADSB_1090MHz (null), and the
  6 analog live captures: 9/9 inputs identical (analog_vtx 7/7, voice_fm 2/2, energy 41/41). One VTX per analog
  capture, none on the null capture.

## Is the −13 / −16 dB real? (SNR reference check)
The harness reference band (detector's band: PAL 5.76 MHz, NTSC 9.6 MHz) holds almost all of the carrier: total
carrier power (excess over the floor in ±10/±15/±20 MHz) is only +0.40 dB (PAL) / +0.05 dB (NTSC) above the
in-band power; 99 % occupied bandwidth 8.1 / 10.8 MHz (these VTXs deviate less than the 18–27 MHz Carson figure).
So the harness does not underestimate the signal; the figures are real. Converted to CNR in a wider noise
bandwidth they are lower still: PAL −13 dB in-band = −14.1 dB CNR in 8.1 MHz = −17.5 dB in 18 MHz; NTSC −16 dB
in-band = −16.5 dB in 10.8 MHz = −18.7 dB in 18 MHz. (Script: scratchpad av/snrref.py.)

## Doc text for the coordinator to merge
README.md signal table / results:
- Analog FPV video (PAL/NTSC): "detected and line-locked to −13 dB (PAL) / −16 dB (NTSC) in-band SNR on the live
  captures with added noise (line-rate harmonic correlator); picture needs ≳ 10 dB (FM threshold)."
- NBFM voice: "weak carriers (down to −6 dB in-band with CTCSS, −3 dB with DCS, 0.8 s blocks) are reported when
  their sub-audio code verifies; without a code voice still needs ~12 dB."
Limitations:
- voice_fm: a 34 ms block is too short for CTCSS/DCS, so the weak path does not help single 2 M-sample blocks at
  61.44 MSps; short-block 4FSK (NXDN in LIVE_868MHz) can still pass as voice (pre-existing).
- analog_vtx: ~1.4 s Python / 0.6–0.9 s C++ per block, not yet milliseconds (see Open issues).
ROADMAP change-log line:
- 2026-12-23 lowsnr: analog_vtx harmonic line-rate grid (20× faster, detect to −13/−16 dB) + duplicate fix;
  voice_fm weak-carrier path verified by CTCSS/DCS (−6 / −3 dB) + stricter modulation/CTCSS gates; Py + C++.
c++/README.md rows: analog_vtx "harmonic grid line rate, dup-emitter fix (2026-12-23), parity"; voice_fm "weak
carrier path + CTCSS/DCS verification (2026-12-23), parity".

## Open issues / not done
- C++ analog time is not dominated by the grid (unchanged 0.6–0.9 s/block). macOS `sample` of si_analyze
  `--enable analog_vtx --threads 1` on LIVE_ANALOG_VTX_5945MHz (3740 samples): analog detect 43 % (Scanner folds 8 %,
  refine_timing 8 %, line_locked_spectrum 7 %, demod_features 6 %, tf_power 4.5 %, grid only 1.7 %),
  slice_band 13 % (several full-block complex128 pocketfft inverse slices per block: refine_timing, sync_tip_freq,
  fm_discriminate twice), video_frame 13 %, the pipeline's own detect 15 %. Next speed steps (not done, they change
  numerics so they need Python first + parity): one shared slice per emitter for demod_features and video_frame,
  float32 slices, fewer scan hypotheses after a coarse pass.
- voice: speech without a sub-audio code still ~12 dB; the voice_fm sweep case target is NXDN (above).
- Analog noise-only false-alarm check: done only via the C++/Python parity null capture (LIVE_ADSB_1090MHz) and the
  unit tests; test_det_analog_vtx.py (heavy) was not rerun.

## Harness change (coordinator, 2026-12-23)
- The `voice_fm` case was removed from `bench/lowsnr/cases.json`. Its signal (861.3456 MHz in LIVE_868MHz) is NXDN, not voice. A real PMR446 / NBFM capture with CTCSS is needed for a proper voice case (data request). Synthetic voice results are in this file.
- `dji_o4plus` now runs the `digital_vtx` receiver, which labels O4+.
