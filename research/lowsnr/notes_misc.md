# Low-SNR work: adsb (+uat), pmr_digital (TETRA, DMR, NXDN), jammer, microwave_oven, cofdm, radar (agent "misc")

Status and doc text for the coordinator to merge into README.md / receiver READMEs / c++/README.md. SNR is in-band
(the harness definition, bench/lowsnr/sweep.py) unless stated. Thresholds: lowest level passing in >= 2/3 seeds.

## Mode S / ADS-B 1090 MHz (receivers/adsb) — Python + C++ done

What changed (modes.py `demod_lowsnr`, modes.cpp `demod_lowsnr`, plugin.py / plugin.cpp now call it):
- the envelope goes through the 0.5 us pulse matched filter before detection (`matched_envelope`: |4-sample complex
  box| at 8 MSps): ~2 dB better bit decisions than |y| at the +-2 MHz slice (synthetic: BER 4.0 % -> 2.4 % at a pulse
  SNR of 8 dB in 2 MHz);
- preamble trigger: 4 pulses minus 6 quiet points of that envelope, over 3 robust deviations (median/MAD of the
  statistic), instead of 6 x the envelope median (which needed ~17 dB pulses);
- every candidate read in one vectorised pass: soft PPM (on half minus off half), CRC-24 residual from per-bit
  syndromes (the residual is linear over GF(2));
- DF17/18 repair: any 1 bit outside the DF field (dump1090 rule), or 2-4 of the 12 least reliable bits (by soft
  margin) when the frame's whole-message PPM energy is >= 8 deviations over noise (noise reaches <= 5.6 over 1.2 M
  positions) or the address is confirmed by another frame; frames carry `corrected_bits` and `frame_z`;
- confirmation before overlap resolution (a random DF0/4/5/20/21 candidate no longer blocks a real frame);
- the noise median of |y| is computed only when a frame is kept (snr_db only).

Results:
- real capture LIVE_ADSB_1090MHz (clean): 8 frames vs 4 before (superset; same aircraft 770454 / 801727, more of
  their squitters); harness levels: -10 dB in-band still 1-4 frames (before: 0).
- testdata/adsb/real_1090_commb: 8 frames vs 6 before: two weaker aircraft, 8015CB (DF17 velocity, 396 kt,
  -2048 fpm, 2 weak bits repaired, frame_z 20) and 801772 (DF11, exact parity). tests/test_adsb.py updated (superset).
- synthetic (real hexes, pulse SNR in 2 MHz = harness in-band + ~3 dB): decoded fraction 12 dB 100 %, 9 dB 86 %,
  8 dB 55 %, 7 dB 9 %; before: 0 % below ~15 dB (the 6 x median trigger). Zero wrong frames; zero frames on 20
  noise-only blocks of 2^21 samples. CFO: 300 kHz costs ~0.5 dB, 700 kHz ~1.5 dB (the matched filter is 0.5 us).
- time: Python ~35 ms per 2^18-sample slice (a 2^21 block at 61.44 MSps gives 273 k samples at 8 MSps), same as
  before; C++ — see the table.
- target (targets.md): decode +6..+8 dB, ~+5 with soft CRC repair, per frame: reached (50 % of frames at a pulse
  SNR of 8 dB = ~5 dB harness in-band).

Tests: python/tests/test_adsb_lowsnr.py (weak frames decoded with repair, strong exact with 200 kHz CFO, noise-only
nothing); c++ test "adsb: low-SNR demod ... matches python" (real_1090_commb slice + synthetic 9 dB block,
c++/tests/vectors/adsb/{gen_lowsnr.py, lowsnr.json, synth_9db.cf32}): identical frames.

## UAT 978 MHz — unchanged
Synthetic (12 RS(48,34) messages, +-30 kHz CFO, the +-0.8 MHz slice): 12/12 at 7 dB, 1/12 at 5 dB, 0 at 3 dB in
1.3 MHz: at the target (+7..+9 dB). Not changed.

## COFDM / DVB-T (receivers/cofdm) — Python + C++ done (synthetic only)

What changed:
- weak-link candidates: the Welch spectrum smoothed over 240 kHz, runs >= floor + 0.3 dB whose width fits a DVB-T
  channel (at most 4, strongest first) besides the old floor + 2 dB runs;
- CP fold: a peak also passes on its z-score (>= 12 over the other phases, median/MAD) instead of the absolute 0.2;
- continual pilots: when the power test (+1.5 dB, margin 1.2) fails, the pilots are summed coherently over groups
  of 8 symbols per integer shift s, with the symbol turn 2 pi s L / N removed (z >= 10, margin >= 1.5);
- TPS differential: the same turn 2 pi si L / N removed (a bug: an integer carrier offset not a multiple of
  N / Ng rotated the DBPSK decisions);
- speed: CP sums shared by the 4 guard intervals of one FFT size, one slice per candidate for P1 and DVB-T,
  scipy FFTs with workers.

Results (synthetic, 2^21 at 61.44 MSps, 2 seeds): detection 0 dB -> -10 dB (8 MHz 2K 1/8, 8 MHz 8K 1/32,
4 MHz 2K 1/4); -12 dB fails (the candidate stage). TPS BCH decode: 0 dB (2K 8 MHz, one seed at -3 dB); not below.
No detection on 10 noise-only blocks (half of them with a +-15 % spectral ripple: 4-5 weak candidates each, all
refused by the CP fold / pilots). Time Python 0.3-1.3 s per block (dominated by the non-fast-length slice IFFT
~312 k points and the P1 metric); C++ see table. Target -15..-20 dB (CP + pilots): gap ~5 dB, set by the
energy candidate stage. Tests: tests/test_cofdm.py 21 pass; c++ vectors gen_cofdm.py adds a -8 dB off-grid case
(dvbt_2.cf32), si_tests cofdm pass.

## TETRA / DMR / NXDN (receivers/pmr_digital) — Python + C++ done

Changes (Python tetra.py / fsk4.py / detector.py, ported to C++ tetra.cpp / fsk4.cpp / detector.cpp):
- tetra.demod: per-block carrier residual r = angle(-mean(dd^4)) / 4 (in (-pi/4, pi/4]); before, a positive residual
  wrapped to r - pi/2, so blocks with a positive residual were demodulated a quarter turn per symbol off (their
  training sequences only matched with another `quarter`): bug fix;
- tetra.viterbi vectorised over states (0.49 ms vs 2.2 ms per BSCH, identical output on 300 random inputs);
- soft training-sequence correlation folded on the 510-bit slot (`soft_corr`, `slot_fold`): framing verified by
  z >= 8; BSCH tried also where the soft sync correlation >= 0.55 and at the folded sync phase in every slot;
- weak candidates: the 1 kHz spectrum smoothed over the channel (19 kHz TETRA, 9 kHz 4FSK) >= floor + 1 dB
  (at most 4 per family), verified by training folds / sync words; a weak 4FSK candidate needs >= 2 NXDN frame
  syncs on the frame grid (no single exact one);
- 4FSK constant-envelope gate: the envelope CV after removing the noise's share (white noise of the floor power
  on a constant envelope) when the raw CV fails — at <= 6 dB noise alone pushes the raw CV over 0.35 (DMR was lost at
  3 dB only by this gate);
- DMR: soft sync search (normalised correlation of 24 symbol-spaced matched-filter samples with each SYNC) besides
  the hard-bit search; a sync correlation 0.8-0.9 is kept only when another kept burst lies on its 30 ms grid
  (and up to 10 of 48 sync bits wrong); soft trigger 0.75;
- speed: the three carrier quarters are scored by the cheap folds only; the BSCH Viterbi runs only for the best
  quarter, at hard sync hits, at the folded sync phase per slot (soft sync corr >= 0.3), or at soft maxima >= 0.55
  when there is no fold.

Results (harness, 3 seeds, LIVE_TETRA_390.78MHz / LIVE_PMR_860.4MHz; 1.75 s captures at 2.4 MSps):
- TETRA: detect 6 -> 3 dB, BSCH decode 6 -> 3 dB (0 dB: 1/3 seeds detected). Target detect ~-2 dB (E): gap ~4 dB;
  decode target +4..+6: reached.
- DMR: detect 6 -> 0 dB (2/3 seeds at 0 dB). Target +1..+2 dB: reached. Decode: the capture's CSBK CRC fails even
  clean (decode None in the harness, before and after): not assessed.
- NXDN: no capture in the cases; weak NXDN candidates need >= 2 frame syncs.
- noise only: 8 blocks of 2^22 at 2.4 MSps (390.5 / 860.5 MHz, white and coloured): 0 emissions.
- time (Python receiver, per 1.75 s capture, contended machine): TETRA clean 0.66 -> 1.02 s, noisy rows
  0.18 -> 0.47 s; DMR clean 0.27 -> 0.48 s, rows 0.14 -> 0.36 s. Slower: the weak-candidate pass and the soft
  searches cost; not yet profiled further (open).
- tests: python/tests/test_pmr_lowsnr.py (one quarter across blocks, 0 dB training fold verifies and noise does not,
  vectorised Viterbi == loop, noise-corrected envelope CV); si_tests pmr/tetra/dmr pass.

## Jammer (receivers/jammer), microwave oven, radar
- jammer: real capture detected down to 3 dB in-band (clean 10.3); at 0 / -3 dB the cyclic line is still 31 / 28 dB
  over its median, the fold fails on the trajectory checks ("2 frequency jumps": the fast transit's smeared bins fall
  under the 3 dB bridge floor). Synthetic sensitivity is +4 dB per MHz (~-12 dB in 45 MHz). Not changed (see report).
- microwave oven: detected down to 0 dB in-band (clean 20.5); target -3..0 dB: at target. Not changed.
- radar_sband: the label "Pulsed radar (S-band ATC ...)-like" comes from classify/rules.py `_radar_class` on core
  pulse detection (core, not a receiver: not edited). Baseline: not detected at 6 dB in-band (clean 9.1 dB).
  Core change needed (for the coordinator): a PRI-folded pulse-train detector (Albersheim: 30 pulses ~3 dB per
  pulse in 1/tau; LFM pulses gain BT after dechirp) gating on the train, not on single-pulse energy.
