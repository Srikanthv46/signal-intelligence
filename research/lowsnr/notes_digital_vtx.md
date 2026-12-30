# digital_vtx low-SNR / latency work (2026-12-23) — notes for the coordinator

## URGENT core finding (affects every receiver): OpenBLAS threading makes small BLAS calls ~500x slower
`np.vdot` / `np.dot` / `@` on small vectors goes through scipy-openblas (OpenBLAS 0.3.29, MAX_THREADS=64, threaded).
On this loaded machine one `np.vdot` of 12,500 complex samples took ~22 ms (with `OPENBLAS_NUM_THREADS=1`: ~20 us).
In digital_vtx, `blind._tu_refine` (a per-chunk `np.vdot` loop) was 110 s of a 179 s block (LIVE_OFDM_VTX_5805MHz).
Fixed inside digital_vtx (no BLAS in hot loops), but other code still calls BLAS on small vectors, e.g.
`core/ofdm15k.py:145` (`ofdm_numerology`, np.vdot per lag). Proposed core change (coordinator / core owner):
limit BLAS to one thread at package import, e.g. in `spectrum_intel/__init__.py` before numpy is imported:
`os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")` (plus `threadpoolctl.threadpool_limits(1, "blas")` if numpy
was imported first). The pipeline's own parallelism is pmap threads; BLAS threads only oversubscribe.

## What changed in digital_vtx (Python + C++)
1. **HDZero low-SNR path (pilot z).** Besides the old rule (pilot coherence >= 0.2 and >= 4x the data carriers),
   a link is accepted when the 26 continual pilots, summed coherently over carriers x symbols, give
   z = |sum q|^2 / sum |q|^2 >= 40 (q = symbol-to-symbol pilot products, normalised per carrier with a floor of
   0.25 x median; noise: z ~ Exp(1)) AND pilot coherence >= 1.6x the data carriers. The carrier offset is chosen
   by the largest z. New link / log field `pilot_z` (internal, not in the response). Python `hdzero.py`,
   C++ `hdzero.cpp/.hpp`; new unit vector `hdzero_low` (-10 dB, 250 symbols: old rule rejects, new accepts).
2. **Equal-numerics speedups (Python):** `blind._tu_refine` vectorised (no BLAS), `window_phases` one shared
   bin map + cumsums, `band_cp` batched FFTs, `_slice` threaded IFFT, `_cfo_cp` without vdot. Results identical
   (verified diff 0 / <= 5e-13).
3. **Fast slice rates: tried and WITHDRAWN (Python + C++ reverted).** Making every blind-scan slice length
   13-smooth (rate up to 15 % above the minimum, Tu within 0.02 samples of an integer) cut the digital_vtx time by
   15-55 % (e.g. LIVE_OFDM_VTX 23.8 -> 16.6 s, LIVE_ANALOG_VTX_PAL_5740MHz 75.7 -> 33.7 s), but it changed the
   output on 9 of 24 captures: mostly band edges by <= 0.02 MHz and "15 kHz" -> "14.99 kHz" SCS labels, but also
   two NEW 0.6-confidence "OFDM drone video link-like" links on D_20260211-161341 (a Microhard-only capture:
   2038-2045 and 2074-2088 MHz) and a new weak O4-like link on D_20251119-172214. Tighter settings (span 1.05,
   tolerance 0.01 / 0.005) still added the 2038-2045 MHz link. Lesson: the blind CP-OFDM confirm / weak-link gates
   sit at the edge of their thresholds on some captures, and any change of slice rate flips them. The slice rate
   can only be sped up once those gates have margin (a calibrated false-alarm threshold per statistic, measured on
   noise and the negative captures), which is follow-up work.

## Verification (2026-12-23)
- HDZero rule (bench, real LIVE_HDZERO_5658MHz + AWGN, 2 M samples, 4 seeds): found 4/4 at -12, -13, -14 dB
  (pilot z 113-124 / 73-82 / 47-53), 0/4 at -15 dB (z 29-35). Noise: 30 blocks x 6 centre frequencies, no link,
  max z 19.8. 18 non-HDZero captures (Wi-Fi, Walksnail video + uplink, DJI O2 / O4 / O4+, 7 analog-video captures,
  5 CDRF drones): no link, max z 23.4 (DJI O4 old fw). Threshold 40 sits between 23.4 and 47.
- Python digital_vtx tests (test_walksnail, test_hdzero, test_drone_models, test_tx_streams, test_modularity):
  83 passed. C++ si_tests digital_vtx / walksnail / hdzero / hop: 29 cases, 3625 assertions passed (vectors
  regenerated: `hdzero_low` new; ref.json / hops_ref.json differ from HEAD only in the last bits of floats).
- parity.py --receivers digital_vtx on D_20251125-110453, LIVE_HDZERO_5658MHz, LIVE_OFDM_VTX_5805MHz,
  LIVE_WALKSNAIL_UPLINK_5770MHz, LIVE_DJI_O4PLUS_MINI5PRO_5770MHz: 5 / 5 identical (8 digital_vtx signals).
- digital_vtx-only Python reports on 24 captures, before vs after the equal-numerics speedups: the speedups give
  identical numbers on the pieces (verified per function); the full 24-capture A/B of exactly the final code vs
  HEAD was NOT run (the A/B that ran compared the withdrawn fast rates against the final code).

## Proposed doc text (coordinator merges)
**README.md signal table, HDZero row (detection column):** "... continual-pilot coherence; weak links: all 26
pilots summed coherently over carriers x symbols (pilot z >= 40 and pilots >= 1.6x the data carriers): found to
-14 dB in-band SNR on the real capture with added noise (was -6 dB); no false link on 30 noise blocks and 18
non-HDZero captures."
**README.md limitations:** "HDZero below -14 dB in-band and the Walksnail video below about -3 dB are not detected
(Walksnail: the fixed 2-symbol burst preamble is measured but not yet searched). The blind CP-OFDM scan costs
10-25 s per 2 M-sample block in Python (12-15 s C++, loaded machine): far from milliseconds; the slice IFFT
lengths are the main cost, and speeding them up changes marginal blind detections (see notes)."
**ROADMAP change-log line:** "2026-12-23 digital_vtx low-SNR/latency: HDZero weak-link path (coherent pilot sum,
-6 -> -14 dB, Py + C++, parity 5/5); Python blind scan speedups with identical numerics (BLAS-free Tu refine,
batched band FFTs, window phases, threaded slices: LIVE_OFDM_VTX 179 s -> ~24 s under load); fast slice rates
withdrawn (flipped marginal detections); OpenBLAS-threads core proposal."
**c++/README.md digital_vtx row:** "HDZero low-SNR path (pilot z) ported 2026-12-23, unit vector hdzero_low, parity
5/5 on the digital_vtx inputs + O4+."

## Walksnail video: preamble finding (not implemented)
LIVE_OFDM_VTX_5805MHz at 22.4 MS/s: Nu 2048, Ts 2304, bursts every 7.163 ms. The first 2 OFDM symbols of every
burst repeat across bursts (cross-burst |rho| 0.61-0.89); symbols 2-7 correlate 0.2-0.35 (pilots); data ~0.
A template search like `walksnail.py` (uplink) over the 2-symbol preamble, coherent per burst and summed over the
~4 bursts per 34 ms block, should reach the -15 dB target (E). Needs: the template from the clean capture, a
CFO grid, a frame-timing fold, noise / negative-capture false-alarm calibration, then Py + C++ + parity.

## Herelink
Detection meets the -10 dB target (the lowest level swept; found 3/3). Not measured below -10 dB. PCI decode at
low SNR not checked separately.
- Sweep `dvtx_after` (bench/lowsnr, case hdzero, 3 seeds): detect 3/3 at -6, -10, -12, -14 dB, 0/3 at -15 dB ->
  detect >= -14 dB (dvtx_base: -6 dB). Run time 6.4-14.7 s per block (Python, whole report, loaded machine).
