# Walksnail Avatar video from one Pluto channel (bench, 2026-12-09)

Data: `signal-vault-data/captures/2026-12-09/pluto/SWEEP_2bands_5150-5850MHz_WALKSNAIL_…` (86 snapshots × 2,000,000
samples ci16 at 61.44 MSps; LO 5793.6 MHz × 36 and 5819.28 MHz × 50; every snapshot holds the link, ~19 dB SNR,
1–5 frames each, ~320 frames in all). Link centre 5805.03 MHz (TX +5.7 ppm against the Pluto; drifts +8 → +11 kHz
over the 80 s sweep).

## Result
- **All frames decode now** (odd frames needed +130 samples of timing against +80 for even frames; `fe.refine`
  searches ±400). Batch over all 86 snapshots (`decode_all.py`, per-snapshot JSON in `../tmp/walksnail_out`):
  3.58 MB of H.265 in contiguous runs, 756 slices, 75 starting a picture, 129 SEI; some 5793.6 MHz snapshots decode
  few banks.
- Snapshot 46: 768/768 codewords, seq 127–142 continuous, 82,559 bytes, one complete picture.

## H.265 format (measured from the slices)
- Every slice is a **P slice** (TRAIL_R); **no VPS/SPS/PPS and no IRAP anywhere** in the 86 snapshots.
- 1280×720, CTB 64 (8-bit slice address, addresses 0, 20, 40 …): **one slice per 64-pixel CTB row**, 12 per picture,
  dependent_slice_segments_enabled = 1 (flag 0 in every slice), 8-bit POC LSB, one short-term RPS {−1}, no TMVP.
- Slice header after the POC: only two layouts parse both observed headers with nothing but one field changing
  (`hdrenum.py`). Most likely: SAO on (slice luma 0, chroma 1), override → 1 ref, cabac_init_present
  (flag 0), MaxNumMergeCand 2, slice_qp_delta 0 / +1 per picture, plus one trailing flag (lf_across, WPP or
  extension). Alternative: deblocking override with beta 2, tc 0/1.
- SEI: user_data_unregistered (UUID ff…ff) holding a frame counter / timestamp; no picture hash.
- CTB-level parameters (block sizes, transform depths, AMP, sign hiding, transform skip, cu_qp_delta, init_qp)
  are **not found yet**. Validator (`ctbprobe.py`, batched in `batchprobe.py`): flip a byte at 98.5 % of a slice;
  with the right parameters only the last CTB (19) changes. FFmpeg's own error messages do not discriminate.
  Searched (`gridsearch*.py`, ~100 configs/s): min CB 8/16, TB 4–32 / 4–16 / 4–8 / 8–32 / 8–16, transform depths 0–3,
  AMP, SDH, transform skip, cu_qp_delta depth, init_qp −26…25, with layout 1. No configuration holds on several slices.
  32-pixel min CB is impossible (720 is not a multiple of 32).

## Pipeline (own code; constants measured on this capture)
- 22.4 MSps, FFT 2048, CP 256 (CP fold: lag 2048 exact, period 2304). Frame = 2 × 2048 training (1024-periodic,
  no CP) + 50 rows; 7.163 ms period; uplink ~8 weak symbols in the gap.
- Training symbol: BPSK on even carriers; **the sequence is the m-sequence s[n] = s[n−2] ⊕ s[n−11]** (BM linear complexity
  11 after removing an alternating sign; 864/864 bits match) — same family as the 802.16e pilot PRBS x¹¹+x⁹+1.
- Carriers −864…−1, +1…+864; per row 192 reserved pilot carriers (K mod 9 = (8+3·pair) mod 9), 1536 data.
  Pilot signs per the mh1412 formula **verified here**: same-antenna pilot coherence 0.87–0.98 on all 50 rows (0.1 without).
  Antenna = K parity of the pilot; the parity↔antenna mapping swaps inside a pair and per pair pattern (`frame_channels`).
- Channel: pilots of each antenna pooled over the frame, delay-domain LS (taps −48…160), per-row gain + timing slope
  fitted on the row's own pilots (iterated). Pilot fit 13–14 dB (noise limit ~16 dB). The first, per-row interpolation
  left ±20° slope errors (−10 dB) — that was the main loss.
- Data whitening ×(1 − 2·A[(1758 + row mod 32 − K) mod 2047]) **before** the Alamouti combine.
- 1-RX Alamouti per pair; sign rule measured: row's parity labels (0,1) → (−1, +1), (1,0) → (+1, −1).
  Note: DD-EVM to the 64-QAM grid is useless as a quality metric here (Gaussian noise scores −18 dB);
  use the grid-lock statistic −E[cos(2π·Re z/Δ)] (`fe.grid_lock`) or the LDPC pass rate.
- 64-QAM max-log LLRs with per-carrier noise, polarity ×[+1,−1,−1,−1,−1,−1], WiMAX n=2304 r=1/2 LDPC (alist, MIT)
  with affine target (block row 5 = 1), normalised min-sum; 96-bit roll −1, word roll −28, scrambler x¹⁵+x¹⁴+1
  (all ones) from phase 5097; records 24 × 288 B with an 8-byte header (seq, length, offset·32, 0x5A).

## Interleaver (formula, `interleaver.py`)
g = bit index in a bank; u = g // 768, j = g % 768, p = P[j] (768-entry residual, still from the oracle);
t = u·(768/bps) + p // bps; v = t % 192; q = 192·((off + t//192 + 27v) % 96) + v; row = q // 1536,
dc = 1535 − q % 1536; flat = (row·1536 + dc)·bps + lane. bps 6 / off 40 (mcs10), bps 4 / off 48 (mcs8).
Reproduces the oracle map exactly for both.

## Not ours (oracle only)
The 110,592-entry bit gather (mh1412/Artosyn-Reverse-Engineering `tables/decoder_tables.json.gz`, key `mcs10.map`,
SHA-256 of the JSON b363c5c3…) has **no licence**; it was used from the scratchpad (`WALKSNAIL_ORACLE_DIR`) to check
this chain and is not in the repo. Before anything goes into `python/`: derive the interleaver ourselves (look for its
formula: 802.16e-style bit interleaver + carrier permutation + time interleave over 12 rows).

## Next
1. Finish the CTB-parameter search (10-bit, transquant bypass, layout 2, num_extra_slice_header_bits); then chain
   pictures by rewriting the POC (`render.chained`) to build up the static scene from intra blocks.
2. Fastest route to a real picture: a capture holding an IDR + parameter sets (power-cycle the VTX or re-plug the
   goggles while recording, ≥ 0.5 s continuous at the link frequency).
3. Measure the 768-entry residual ourselves (LDPC parity) to drop the unlicensed table; then Python receiver
   (`digital_vtx` decode) + C++ port per the usual rules.

# 2026-12-22 captures: link in its low-rate modes (bench, 2026-12-23)

Data: `../signal-vault/signal-vault-data/captures/2026-12-22/pluto/*WALKSNAIL_AVATAR_GT2*` (558 snapshots x 2,000,000 ci16
at 61.44 MSps, LO 5730-5820 MHz in 10 MHz steps, 40 / 60 dB, 17:13-17:19 local; the LO folders interleave in time).
Scripts: `lowrate_1222/` (`wsfe.py` frame finder for a channel-changing link, `classify.py` modulation per frame,
`bpsk_hyp.py` / `bpsk_cons.py` interleaver tests). Every-8th-snapshot survey: `lowrate_1222/classify_8.log`.

## Measured
- Same PHY as 12-09: 18.9 MHz CP-OFDM, 2048 FFT at 22.4 MSps, CP 1/8, frame 7.163 ms, 1024-periodic training,
  pilot signs per the 12-09 formula (pilot coherence 0.8-0.98 on most frames).
- **The video link changes channel on a 10 MHz grid** (5760 / 5770 / 5780 / 5790 MHz), sometimes inside one 32 ms
  snapshot (171931_090: 5780 then 5770 14 ms later). Carrier offset stays +59.4...+61.2 kHz on every channel
  (~10 ppm = the Pluto), so it is one transmitter retuning, not stale LO metadata. 5 GHz Wi-Fi (ch 153-165) is busy
  in this band.
- **Modulation adapts per frame; no 64-QAM frame anywhere in the survey**:
  - BPSK: z^2 coherence 0.6-0.83 at 0 deg, best Alamouti signs (-1,+1) (e.g. 171351, 171402, 171940_714);
  - QPSK: z^2 ~0, z^4 0.54-0.67 at 180 deg; noise only lowers c4 from its clean value (QPSK 1.0, 16-QAM 0.52,
    64-QAM 0.45), so >0.52 is QPSK; the "64-QAM grid lock" 0.1-0.2 on those frames is a QPSK artefact
    (0.707 sits near a 64-QAM level). Effective post-equaliser SNR ~8-9 dB at 15 dB CP-fold SNR.
- Hence the 12-09 chain (64-QAM gather + WiMAX r1/2 graph) decodes 0 codewords here (tested 171349, 171404,
  171624, 171930_800, 171939_273, 171943).
- Frames whose pilots do not lock (coherence 0.11-0.16 at 9-17 dB, ~10 %): different structure, not examined.
- BPSK payload is coded random data: no repetition inside a frame (|corr| <= 0.12 between rows) or across frames.

## What failed (so nobody repeats it)
- Reference repo's "reconstructed, not received" VPS/SPS/PPS (`parameter_sets_hex`, oracle file) on the 12-09 slices:
  CTB 32 / 16-bit POC / long-term refs; 50/392 slice headers align (chance ~25), FFmpeg "PPS changed between
  slices", no picture. They describe another encoder setup.
- BPSK interleaver = 12-09 formula with bps 1 and residual P in {identity, P10, P8, inverses} x off 0..95 x both
  polarities x {WiMAX r1/2, mcs8 3/4 graph}: parity checks at chance (0.507); cross-frame syndrome agreement
  best 0.565 vs median 0.534. The residual tables of 16-QAM and 64-QAM are unrelated (no shared ROM reading),
  so the BPSK / QPSK ones cannot be derived from them.
- The reference project (mh1412, checked 12-23, no licence) documents only MCS8 = 16-QAM 3/4 and MCS10 = 64-QAM
  (it says rate 2/3); BPSK appears only in the FCH. No public BPSK / QPSK payload map exists.

## Next
1. **Fastest route to a picture (needs a capture):** a recording where the link runs 64-QAM: VTX at a fixed
   channel away from Wi-Fi ch 149-165 (e.g. 5660 / 5695 MHz if allowed), 1-2 m, good SNR (>= 20 dB CP-fold),
   LO on the link channel, plus the key-frame events (goggles off/on, VTX power-up). Check on arrival with
   `lowrate_1222/classify.py` (64-QAM frames show z^2 ~0, z^4 < 0.45, grid lock > 0.3).
2. Own research, no data needed but long: identify the BPSK / QPSK gather maps blind from LDPC structure
   (QC Z = 96, unknown graph per mode, per-word syndromes as in mcs8). Start from the FCH rows (BPSK, repeated:
   the reference's `fch_replica_map`) to learn the mode signalling, then the payload code.
3. Library (after bench): digital_vtx could report the Walksnail link's modulation class per frame (BPSK / QPSK /
   higher) and its channel changes; evidence-only, Python then C++.
