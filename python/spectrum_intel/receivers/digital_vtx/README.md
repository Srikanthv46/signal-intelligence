# digital_vtx — Herelink, HDZero and any CP-OFDM video/data link (drones of any make)

**Detects**
- **HDZero (Divimath DM6300) digital FPV video, 27 MHz mode** (`hdzero.py`, measured 2026-10-22 on a user-confirmed
  HDZero Freestyle V2, `testdata/live/LIVE_HDZERO_5658MHz`): CP-OFDM, 1024 FFT at 27 MSps (Tu 37.926 µs, SCS
  26.367 kHz), CP 32 (1/32), 889 used subcarriers (−444…444) = 23.44 MHz, 26 continual pilots (carriers −444, −400,
  −360, −312, −280, −240, −224, −211, −200, −168, −136, −96, −56, 0, 56, 104, 128, 160, 184, 216, 264, 280, 312, 364,
  404, 444), scattered pilots every 32 carriers shifting 8 per symbol (4-symbol cycle), a ~17-symbol block of
  repeated preamble symbols once per video frame (426 symbols = 16.66 ms at 60 fps), one TX, continuous.
  - **How:** on each HDZero channel inside the capture (R1–R8, E1, F1, F2, F4, L1–L8) the band is cut from the block
    FFT at nw/1024 × 27 MSps, where `slice_plan` picks a fast (13-smooth) slice length whose per-symbol FFT size nw is
    an integer (2^n blocks: exactly 27 MSps; signal-vault's 2,000,000-sample blocks: 894,348 → nw 1042, 15 ms instead
    of a 0.21 s prime-length IFFT). The CP metric folded on the fractional symbol grid gives the timing and the
    fractional CFO; each symbol is transformed with its half-sample start offset corrected (otherwise the edge carriers
    lose 1.3 rad). Over the integer carrier offsets within ±25 ppm the 26 continual pilots must be coherent symbol to
    symbol: mean coherence ≥ 0.2 and ≥ 4× that of the data carriers ±2 beside them (real link 0.95 vs 0.09 at 14 dB;
    Wi-Fi 0.30 vs 0.25; Walksnail-like / DJI / noise ≤ 0.14). Preamble = symbols that repeat one of the next four
    (|ρ| > 0.3; data ~0.035); two preambles give the frame period.
    **Low-SNR path (2026-12-23):** a link is also accepted when the pilots, summed coherently over carriers ×
    symbols, give z = |Σq|² / Σ|q|² ≥ 40 (q: symbol-to-symbol pilot products normalised per carrier, floor
    0.25 × median; z ~ Exp(1) for noise) and the pilot coherence is still ≥ 1.6× the data carriers. The carrier
    offset is the one with the largest z (`pilot_z` in the link and the search log). Measured on the real capture
    with added noise (2 M samples, 4 seeds): z 113–124 at −12 dB, 73–82 at −13 dB, 47–53 at −14 dB (4/4 found),
    29–35 at −15 dB (0/4). Noise: 30 blocks on 6 centre frequencies, max z 19.8, no link; 18 non-HDZero captures
    (Wi-Fi, Walksnail, DJI O2 / O4 / O4+, analog video, CDRF drones): max z 23.4 (DJI O4), no link.
  - **Result:** label `HDZero digital FPV video link` (0.9, partial): channel, carrier, CFO / ppm, frame period and
    fps, SNR, `model` (every HDZero VTX, unresolved: identical on air apart from power). Sensitivity on the real
    capture with added noise: found to −14 dB in-band SNR (32 ms; −6 dB before the low-SNR path), frame rate to
    −3 dB; 65 k-sample blocks (1 ms)
    are found in 3 ms. Cost ~0.1 s per in-band channel on a 2 M-sample block. Blind links of the same Tu over the
    HDZero band are left to it. The 17 MHz narrow mode (Nano 90) and Shark Byte are not measured and not searched.
- **CubePilot Herelink:** an LTE Rel-8 downlink PHY used in the 2.4 GHz ISM band (and searched at 5 GHz), with a 5 ms TDD rhythm.
- **Any hopping narrowband CP-OFDM link (RC uplinks), found blind** (`blind.py` `blind_hops`): DJI O4 (30 kHz,
  4.4 MHz × 0.41 ms hops), DJI O4+ (15 kHz, 4.39 MHz × 0.8 ms, beside its 15 kHz video), OcuSync 2 / Autel (15 kHz,
  1.1 MHz), or a hop train at any numerology found in the capture.
- **Any CP-OFDM link with Tu ≥ 10 µs (SCS ≤ 100 kHz), found blind** (`blind.py`): no vendor, numerology or band
  knowledge. Every drone video link in `testdata/` and `tmpdata/` is found this way, including links no protocol
  receiver knows. 802.11-family numerologies (Tu 3.2 / 6.4 / 12.8 µs, 5.82 µs) are left to the Wi-Fi receivers.

**Decodes** Herelink's physical-layer identity: carrier, PCI from PSS + SSS, CFO and clock ppm, and the
control / video / uplink subframes. The payload is proprietary or encrypted, so the status is `partial`. A blind
link is measured, not decoded (`partial`, label `-like` or `unknown`).

## How
- **Herelink:** an LTE PSS (ZC roots 25/29/34) fold on the 5 ms half-frame across the band, then a carrier search,
  SSS decode → PCI, and CFO from the CP phase. Subframe activity separates control / video / uplink.
  - **PSS purity check:** the PSS correlation is compared with what a pure LTE PSS gives at the measured SNR,
    and a link is rejected below 0.5. DJI OcuSync's sync symbol also repeats every 5 ms and partly matches the PSS.
  - Measured purity: real Herelink stays at 0.62 or more down to its sensitivity limit; DJI scores 0.10–0.35.
    At the old limit of 0.35, a far 10 MHz Mini 2 (D_20260916-171218, purity 0.351) was labelled Herelink.
  - **Cell id required when strong (2026-12-20):** Herelink is an LTE cell, and its SSS (cell id) decodes down to a
    PSS window SNR of −2.8 dB; every one of its PSS instances lies on the 5 ms grid at every SNR (AWGN sweep). So a
    PSS at ≥ 0 dB window SNR with no SSS, or with fewer than half its instances on the grid, is not Herelink. The
    Autel EVO II (CDRF, 2457 MHz) sends an LTE PSS every 5 ms with no SSS at +10.8 dB (purity 0.50–0.56) and was
    labelled Herelink 0.99 before; weak Autel blocks had 3 of 20 instances on the grid.
  - **The rejected PSS is evidence:** it is recorded (`info["pss_no_sss"]`) and attached to the blind link whose
    band holds it (`lte_pss`, `sss: absent`). The catalog counts "LTE PSS without SSS" as a match for Autel SkyLink
    and a conflict for Herelink; when Autel then leads by ≥ 2 and only the width conflicts (Autel changes its width:
    3.5–18 MHz on one EVO II), the link is "Autel SkyLink-like drone video link" (`system_like`, 0.6, model
    candidates EVO II / Lite+ / Nano / Max).
- **Blind CP-OFDM links** (`blind.py`). Every OFDM symbol ends with a copy of its first Tu seconds; that is found
  without knowing the vendor, and below the noise floor:
  1. **scan:** each 10 / 20 MHz slice (half-overlapping; one slice for a narrow capture) is time-AGC'd (20 µs
     envelope, so strong Wi-Fi bursts weigh no more than the quiet time between them) and its autocorrelation over
     lags 8–120 µs is summed coherently over the whole capture (one FFT); peaks over the detrended lag profile
     (z > 7) are candidate Tu. A second lag profile sums the magnitude per 0.5 ms chunk (one TDD slot): several links
     of one numerology in a slice (four drones and their RC uplinks) have CP correlations of different phase (their
     carrier offsets), which cancel in the coherent sum (bench 2026-12-05: the score fell from 7–11 to ~2 on three
     of four Mini 2 SE links) but not per chunk. Peaks of both profiles are candidates; the coherent one keeps a weak
     single link's full gain. The sub-sample Tu refinement sums per chunk too.
     Candidates of the same Tu within half a slice of a stronger one are merged; after the merged list, a merged
     candidate whose slice is mostly outside every link found at its Tu is tried again, re-centred on the uncovered
     part (up to 8; drones 10–15 MHz apart were merged into one).
  2. **confirm:** a symbol-rate line in the cyclic spectrum of the CP metric (z ≥ 10; noise / Wi-Fi ≤ 5), or a
     sharp per-1 ms-window CP fold in ≥ 3 windows after the period refinement (strong LTE-like links have many
     slot-rate lines that hide the symbol line: Herelink scores line z 6.6 but 19 windows). The line's sub-bin offset is interpolated only at a true peak and kept within its bin (2026-12-07: an unguarded parabola gave a negative period on the PAL video of LIVE_ANALOG_VTX_PAL_5740MHz, which raised in Python and crashed C++). Tu is refined to a
     fraction of a sample around the ACF maximum, and every later slice is taken at a rate where Tu is an integer
     number of samples: a one-sample lag error decorrelates the band edges of an 18 MHz link.
  3. **band:** the CP cross-spectrum (per symbol, FFT of the CP and of the same window Tu later, summed
     coherently) holds only what repeats at lag Tu: overlapping Wi-Fi, RC hops at another timing and a mirrored IQ
     image 17 dB down do not widen it. Within 6 dB of the in-band level, gaps < 1 MHz closed; the slice is widened
     and re-centred while the band touches its edge.
  4. **bursts:** the symbol period is refined from the window-to-window drift of the grid phase (a 0.17 % period
     error smears a 2 ms fold), then the grid phase is found per 2 ms window (1 ms hop), so a link that re-times
     mid-capture keeps its bursts (D_20260609-151042: the grid jumps by 10.3 µs at 16.8 ms). Per-symbol CP
     evidence → runs → the TDD frame (activity ACF, then the frame-fold contrast) completes weak bursts frame by
     frame (as the `dji` receiver). The rate is ≥ 16 samples per CP (a short CP on a narrow link is too noisy).
  4b. **band and bursts from in-band power** (`core/bursts.py`, 2026-10-13): the band is refitted as the best
     contiguous rectangle of the per-bin on-vs-off power ratio (medians over the link's burst / idle frames), and the
     bursts become the in-band power runs (per 16.7 µs frame, the 25th-percentile rank of the sub-band powers over each
     sub-band's floor; a quarter of the sub-bands next to a lit guard band left out; a much stronger signal over the
     band is "unknown" and bridged, as are dips of ≤ 2 symbols) that the CP runs touch; CP runs where the power says
     clearly off are dropped or trimmed. D_20260609-151042 ch0: band 5761.5–5779.6 MHz (the CP cross-spectrum gave
     5761.3–5782.2), 13 whole bursts.
  5. **gates:** Tu ≥ 10 µs, ≥ 40 symbols in bursts and one burst ≥ 10 symbols (an FM video's line rate folds onto
     a short "Tu" with 1–8-symbol blips); duplicates (same Tu, bands overlapping > 50 %) and IQ images (same Tu,
     mirrored about fc, ≥ 10 dB weaker) are dropped.
  - **numerology table** (`KNOWN_NUMEROLOGIES`): what the link resembles and its role — `drone` (label
    `OFDM drone video link-like (… numerology)`, confidence 0.6), `infrastructure` (`OFDM fixed-wireless
    link-like`, 0.6) or unknown (`unknown OFDM (TDD) link`, 0.45).

- **Walksnail goggle / VRX uplink, by its preamble** (`walksnail.py`, bench 2026-12-22). Every uplink burst
  (0.95 ms every 7.163 ms, 433 BPSK subcarriers = 4.74 MHz) starts with the same 308.6 µs in both captures
  (correlation 0.98): a fixed preamble. The template (`walksnail_tpl.py`, int8 I/Q at 11.2 MS/s, generated with the
  C++ table by `c++/src/receivers/digital_vtx/gen_walksnail_tpl.py` from `LIVE_WALKSNAIL_UPLINK_5770MHz`) is
  resampled to the slice rate (the fast FFT length nearest 11.2 MS/s for the block). Per 9 MHz slice every 4 MHz across
  5.1–6.0 GHz ∩ the capture:
  1. delay-multiply y[n]·y*[n+64] correlated with the template's own product (no carrier search needed), robust z;
  2. candidates: up to 8 from the z folded over the 7.163 ms frame (+ the frames' local peaks), up to 4 raw (z ≥ 6);
  3. coherent |ncc|·√L over every carrier (FFT of the matched product, 2× padded, then ±1 kHz) at ±4 samples ≥ 8
     (noise maximum over 9,589 checks: 5.2);
  4. purity: when the band holds ≥ 2× its noise, the preamble must explain ≥ half the above-noise band power (real
     bursts 0.90–0.99; a chance match inside the Walksnail video 0.10, one-symbol echoes of real bursts ≤ 0.12);
  5. the other frames at the found carrier (±40 µs by FFT correlation, ±1 kHz) ≥ 6 and pure.
  Emissions `ofdm_hop_10.94kHz` with `system_id` (Walksnail Avatar, sync-identified, "-like"), `preamble_z`,
  `found_by: walksnail_preamble`, SNR from the bursts' band energy over the noise floor; they replace the blind CP
  hops / weak links of that numerology they cover. AWGN on the bench capture (`test_walksnail.py`, sweep): every
  burst in 16/16 blocks at 0 / −6 / −8 dB in-band SNR (carrier anywhere in the slice), 10/16 at −10 dB, 4/16 at
  −12 dB; no false link in noise-only blocks (10 + 5 test blocks on the final code, 38 on earlier versions). ~0.8 s per block in Python, ~0.25 s in C++.
- **DJI Lightbridge video downlink, by its preamble** (`lightbridge.py`, bench 2026-12-30,
  `bench/ofdm_2427_20260130/`). User ground truth: one DJI Phantom flying, Lightbridge, generation unknown
  (`testdata/live/LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz`). PHY: 1024-FFT at 11.2 MS/s (10.9375 kHz, Tu 91.43 µs),
  CP 128 (1/8), 864 used subcarriers (−432..+432, DC null, 9.46 MHz), bursts of irregular length (0.5–10 ms). Some
  bursts start with **one fixed 1024-sample symbol on the even subcarriers only** (two identical 512-sample halves),
  **without a cyclic prefix** (its CP slot is the burst's power ramp), **every 14.000 ms**. The two instances in the
  capture correlate 0.91; the same symbol is in `testdata/DJI_Phantom_4_20251119-182450` (another session; same
  sequence on every sub-band, 14.0 ms apart again), so it belongs to the protocol. It is not a Zadoff-Chu sequence.
  The template (`lightbridge_tpl.py`, the phase-aligned mean of the two instances, generated with the C++ table by
  `c++/src/receivers/digital_vtx/gen_lightbridge_tpl.py`) runs on the common engine `preamble.py`, which is also
  Walksnail's: slices of ~16.8 MS/s (±7 MHz, every 3 MHz across 2.400–2.4835 and 5.725–5.850 GHz in the
  capture), delay-multiply candidates folded over 14 ms, a coherent check over every carrier ≥ 8, then purity **or**
  carrier-by-carrier **sequence coherence** ≥ 0.75. Sequence coherence is the coherence of the adjacent products of
  X_k·T_k* over the template's occupied carriers. Multipath lowers purity but not the coherence: the Phantom 4
  preamble has purity 0.39 and coherence 0.89. Walksnail video's comb-2 training symbol scores z ≈ 15 with
  coherence 0.47 and is dropped. The search then tracks the other preambles 14 ms apart.
  - A blind link of this numerology that the preamble band covers by more than half gets `system_id`. The label
    is "DJI Lightbridge-like video downlink (Phantom; generation not identified)", confidence 0.8. The model block
    lists Phantom 3 Professional / Advanced, Phantom 4, Phantom 4 Pro / Advanced, Inspire 1 / 2, Matrice 600 and
    Lightbridge / Lightbridge 2 (standalone), unresolved.
  - The link's `tx_antennas` claim is dropped (`verdict: not_claimed`, `measured_verdict` kept). This capture
    measured `2tx_stbc_like` on one run, the Phantom 4 capture of the same preamble measured `unknown`, and no
    Alamouti pairing was verified.
  - Below the CP floor, one `ofdm_link_10.94kHz` emission per preamble is reported (`found_by:
    lightbridge_preamble`). It replaces any weak link of this numerology that it covers.
  - AWGN on the capture (`bench/ofdm_2427_20260130/lb_sweep.py`): found in 3/3 seeds at −6 and −9 dB in-band
    SNR, 2/3 at −11 dB and 1/3 at −12 / −13 dB. The candidate stage is the limit: when found, the coherent z at
    −12 dB is still ~10.
  - With the full receiver (`bench/lowsnr/sweep.py`, case `dji_lightbridge`, 3 seeds), the detect threshold
    went from −6 dB (blind CP path only) to −9 dB.
  - No false link in 16 noise-only blocks (2.4 / 5.8 GHz) or in 19 other 2.4 / 5.8 GHz testdata captures: Wi-Fi,
    DJI O2 / O4 / O4+, Walksnail video and uplink, Autel, Skydio, Anafi, ELRS, jammer, oven.
  - Cost: ~0.4 s per block in C++ (16 slices) and ~0.9 s in Python, only when the block overlaps those bands.
 (O4: a one-symbol preamble, an 8 µs gap, 10 symbols) is too
  short and too spread in frequency for the capture-level scan:
  1. numerologies: every blind link's, then the drone families' (15 kHz and 30 kHz, normal CP) — a drone's uplink
     shares its video numerology;
  2. scan (`core.ofdm15k_scan`): slices of ~75 subcarriers (≥ 1 MHz), CP metric folded in 0.25 ms windows, z > 5;
     the threshold statistics (median, MAD) leave out the slices inside the blind links' bands (`stats_exclude`,
     while ≥ 25 % of the slices remain): a video of the same numerology fills up to a third of the grid and lifted
     the threshold over the DJI O4+ uplink hops (2026-11-27);
  3. each hit: a hit inside a burst of its own numerology's link is skipped before refining (a piece of the link);
     edges from the in-band envelope (10 µs blocks, ±1 ms), band from the on-vs-off spectrum (rectangle fit over
     ±1.5 W, re-centred and the window widened ×1.5 while the band touches its edge, up to 8 MHz; rejected if it
     still does — a slice of a wider signal; a 4.4 MHz hop at 15 kHz needs three passes), then the CP fold z at that
     numerology over the burst must exceed 6; 4 symbols to 1 ms, 0.5–8 MHz, ≥ 3 dB contrast; not inside a burst of
     the link with that numerology; of two refinements of one burst the stronger CP fold is kept (an overlapping
     Wi-Fi channel cut one O4+ fit to 2.75 of 4.4 MHz);
  4. the hop cadence (the longest period most hop-start differences are multiples of, ≥ 3 pairs) predicts the
     missed hops, re-tested at a lower scan threshold with the same verification;
  5. one numerology per hop (stronger fold), the hops of a link share dwell (±20 %) and width (±30 %), ≥ 2 hops;
     hops whose bands overlap form a channel (one report signal each).
  Labels: `OFDM hopping RC uplink-like (… numerology)` (0.6; `RC uplink-like` without "hopping" on one channel),
  `OFDM fixed-wireless uplink-like` for an infrastructure numerology, else `unknown OFDM hopping / narrowband burst
  link` (0.45). A hop the `dji` uplink tracker covers, or that sits inside a `dji` video link's bursts and band, is
  that receiver's (`explained_receiver_detections`).

## Drone link waveforms (what the blind detector sees)
Measured here on real captures (blind, no protocol receiver), plus public information:

| Link | SCS / Tu | CP | Band | Frame / bursts | Seen on |
|---|---|---|---|---|---|
| DJI OcuSync 2 (Mini 2) video | 15 kHz / 66.67 µs (LTE-like) | 4.7 µs (1/14, LTE normal) | 9 / 18 MHz | TDD, bursts of 1–5 ms, ZC sync | DJI_Mini_2, D_20260515-*, test_signal 2484 MHz |
| DJI O4 (Mini 4 Pro) video | 30 kHz / 33.33 µs | 2.34 µs (1/14) | 9 / 18 MHz (40 MHz mode exists) | 2.5 ms frame, ~1.7 ms bursts; comb-4 repeated reference; can re-time mid-capture | DJI_Mini_Pro_4, D_20260609-151042, test_signal ch0 |
| HDZero (Freestyle V2) video, 27 MHz mode | 26.367 kHz / 37.926 µs (1024 at 27 MSps) | 1.185 µs (1/32): too short for the blind scan, found by the `hdzero` pilot path | 23.44 MHz (889 sc) | continuous; per-frame preamble every 16.66 ms (60 fps) | LIVE_HDZERO_5658MHz |
| DJI Lightbridge video (Phantom; user ground truth, generation unknown) | 10.94 kHz / 91.43 µs (802.16e: 1024 FFT at 11.2 MSps) | 11.4 µs (1/8) | 9.46 MHz (864 sc + DC null) | irregular bursts 0.5–10 ms; comb-2 preamble (no CP) every 14.000 ms | `LIVE_DJI_LIGHTBRIDGE_PHANTOM_2425MHz` (2425.515 MHz), DJI_Phantom_4 (2426.5 MHz true): same preamble |
| DJI OcuSync 2 RC uplink | 15 kHz, 72 subcarriers | LTE | 1.1 MHz, hopping | 0.51 ms hops | `dji` receiver; blind: `blind_hops` (D_20260916, 4 of 5) |
| DJI O4 RC uplink | 30 kHz / 33.33 µs | 2.34 µs (72/1024) | 4.4 MHz, hopping (5747.5 / 5762.4 / 5792.5 MHz seen) | 0.41 ms hops (1 preamble symbol, 8 µs gap, 10 symbols), 2.5 ms cadence, TDD with the video | `blind_hops` (D_20260609-151042 ch0–3, test_signal 2484 MHz at ~2510 MHz) |
| DJI O4+ RC uplink (Mini 5 Pro, user-annotated) | 15 kHz / 66.67 µs | 4.69 µs (normal) | 4.39 MHz (~293 sc), hopping (5752.5 / 5792.5 MHz seen) | ~0.8 ms hops on the video's 5 ms frame (3.03–3.06 ms into it); `hop_model` → Mini 5 Pro-like | `blind_hops` (`LIVE_DJI_O4PLUS_MINI5PRO_5770MHz`, 3 of 4; the 4th collides with Wi-Fi PPDUs in its band) |
| DJI Wi-Fi link (Spark / Mavic Air class) | 802.11a at a 5 MHz clock: 78.125 kHz / 12.8 µs | 1/4 | 4.4 MHz | CSMA | `wifi_ofdm_scaled` (D_20251119-183758) |
| Herelink | 15 kHz (LTE Rel-8 DL) | LTE normal | 18 MHz | 5 ms TDD | Herelink_20251125 |
| Microhard pDDL / data links | 802.11n at an 11 MHz clock: 171.9 kHz / 5.82 µs | 1/4 | 9.8 MHz | CSMA | `wifi_ofdm_scaled` (D_20260211-*) |
| Walksnail Avatar (public; matched live, device unconfirmed; data 2-TX STBC-like) | 10.94 kHz (802.16e 20 MHz, 2048 FFT) | 1/8 | 18.9 MHz (1729 subcarriers, DC used) | TDD 6.67 ms frame, 5.8–6.4 ms bursts; 4.8 MHz BPSK-like uplink bursts (0.94 ms) in the gaps | `testdata/live/LIVE_OFDM_VTX_5805MHz` (5805.07 MHz); the **goggle uplink alone** (no video, 2026-12-22): 433 BPSK subcarriers (4.73 MHz) 2.5 MHz above the channel centre, 0.95 ms every 7.163 ms, found by the hop search (10.94 kHz CP 1/8 is now a hop family) and named by its timing (`catalog.HOP_MODELS`), and **identified by its preamble** (`walksnail.py`, below; also far below the noise) → `LIVE_WALKSNAIL_UPLINK_5770MHz` |
| Autel SkyLink (public; EVO II measured on CDRF) | 15 kHz | LTE | 9 MHz video (EVO II: 3.5–18 MHz, changes in flight), 1.1 MHz uplink | 5.004 ms frame, one ~3.9 ms burst; LTE PSS (N_ID2 2) every 5 ms, **no SSS** | `testdata/live/CDRF_AUTEL_EVO2_2457MHz_{a,b}` (local only) |
| Cambium PMP 450 (fixed wireless, not a drone) | 43.75 kHz / 22.86 µs | 1/16 | 18.5 MHz | 2.5 ms TDD, Tu/3 preamble | D_20260515-192148 / -192835 (5765 MHz) |

Common to every drone video link here: CP-OFDM, 1–40 MHz, a TDD frame (2.5–10 ms) with long bursts, in the 2.4 /
5.1–5.8 GHz ISM bands. That is what the blind detector keys on; the numerology only names the family.

- **Transmit antennas** (`streams.py`, `tx_streams`; bench: `bench/tx_antennas/FINDINGS.md`). On links with
  SNR ≥ 20 dB and ≥ 200 subcarriers, it reuses the link's slice from `blind_links` (`lk['slice']`, rate N / Tu).
  Per burst it folds the symbol grid from the CP metric and takes the fractional CFO from the CP phase.
  Symbols with CP correlation < 0.5 or < 75 % occupancy (training, narrowband bursts) are dropped. Then, per run of
  ≥ 20 contiguous symbols on the central 90 % of the band:
  - **kurtosis**: per-subcarrier E|X|⁴/(E|X|²)², after per-symbol normalisation. One stream (QPSK … 256-QAM, CDD,
    switching) ≤ 1.40; two streams ~1.45–1.65; Gaussian-like ~1.9.
  - **pair delta** (Alamouti fingerprint): the power correlation of symbol pairs (2i, 2i+1) minus (2i+1, 2i+2), counted
    from the run start. The same over subcarrier pairs, per block between null subcarriers, detects SFBC.
  Verdicts in `decoded.fields.tx_antennas`:
  - `2tx_stbc_like` / `2tx_sfbc_like`: |delta| ≥ 0.10 with the same sign on every run the capture does not cut off
    (`tx_antennas: 2`, label suffix `2-TX STBC-like`);
  - `1_stream_like`: kurtosis ≤ 1.43 and no pairing;
  - otherwise `unknown`, with a note.
  About 50 ms per link in Python.

- **System candidates** (`catalog.py`; **research**: `research/drone_transmitters/02_digital_video.md`, synthetic /
  catalog tests only). Each blind link gets a ranked `system_candidates` list (top 3), and the evidence names the first.
  - **Inputs:** Tu (a known Tu must match, ±1.5 %), CP fraction, nearest bandwidth mode (±12 %), band, channel raster,
    antennas from `tx_antennas` (2 TX vs a 1-antenna system is a conflict), and frame period.
  - **Rasters:** DJI x.5 MHz; the DJI FPV / Walksnail channel set; Raceband 37 MHz steps; AR8030 extra centres.
  - **Frame period** only ever adds a match: the blind frame estimate can be off (Walksnail: 6.673 ms reported, the
    data runs are 7.163 ms apart).
  - **2026-11-27 (non-DJI research, `research/drone_transmitters/20_non_dji_links.md`):** Autel SkyLink gains the
    13.5 MHz mode (measured 18 / 13.6 / 9 MHz on EVO II Pro / Nano / Lite). `hop_model` gains third-party-measured
    rows: Autel EVO II Pro / EVO Lite 1.2 MHz x 0.8 ms bursts; YunZhuo (Skydroid) H16 10.05 MHz x 1.05 ms / 5.09 ms,
    H30 4.5 MHz x 1.36 ms / 5.0 ms (also fits the SIYI FT24: both named), and a second H12 recording. The SIYI rows
    are renamed MK15E / MK32E (2.4 GHz), since the MK15 / MK32 are 5.1-5.8 GHz links. No capture of any of these is
    in testdata.
  - **2026-11-28 (FCC test reports, `research/drone_transmitters/21_fcc_hop_parameters.md`):** rows "Skydroid H12 /
    T10 (FCC-filed FHSS link)" 1.49 / 1.45 MHz x 0.334 / 0.333 ms, period not filed (both are named for such a
    train). They contradict the RFUAV H12 / T10 widths (6.06 / 5.27 MHz); both kept. The Autel 1.4 MHz mode's filed
    99 % bandwidth (1.10 MHz, 1 MHz raster 2403.5-2475.5 MHz) agrees with the 1.2 MHz row.
- **Hop trains: hopping links of any modulation** (`hoptrain.py`, research 2026-11-28). Most non-DJI control links
  (Skydroid, SIYI, Autel) hop with bursts of an unpublished modulation that the OFDM hop search cannot see.
  1. `gate`: coarse energy boxes (0.6-16 MHz, 0.08-5 ms, not continuous, not flagged) with >= 3 peers of similar
     width and on-time (+-40 %) on another channel; the strongest 120.
  2. `refine`: each box re-measured from the IQ (+-0.2 ms margin): 1024-bin PSD over the box, components > 6 dB over
     the floor cut to half power; per component the band-limited envelope (float64, 10 us or 20 / bandwidth
     smoothing), runs > 6 dB over the floor cut to half power; the width re-measured over the burst alone. A box the
     spectrogram merged (bursts touching in time or frequency) is split. `refine_all` keeps a burst found twice once.
  3. `hop_trains`: bursts 0.8-12 MHz x 0.1-4 ms grouped by width (+-15 %) and on-time (+-20 %), >= 4 bursts on >= 2
     channels, hop period = the smallest interval explaining >= 70 % of the start-to-start intervals as multiples.
  4. A train with a hop lattice, not overlapping a blind OFDM hop, and matched by `catalog.hop_model` becomes
     `hop_train` emissions (one signal per channel): "<models>-like hopping link (hop timing)", status
     `not_possible`, technology `drone_hopping_link` (research).
  5. **Unknown hopping links (PLAN I3, research 2026-12-07; `research/drone_transmitters/22_india_defence_drones.md`).**
     An unmatched train is reported when `hoptrain.unknown_train_ok` passes: ≥ 6 hops on ≥ 3 channels, lattice fit
     ≥ 0.8, and not a Bluetooth BR/EDR slot lattice (≤ 1.6 MHz wide with a period of 1–6 × 625 µs within 2 %).
     - Label "unknown frequency-hopping link (W MHz hops, R hops/s)" + "in the <band>" (`uav_link_band`).
     - Status `not_possible`, confidence 0.5, technology `frequency_hopping_link` (family `other`, research).
     - Fields: `hop_rate_per_s`, `hop_span_mhz`, `band_context`, no `model`.
     - `arbitrate` (`_drop_explained_unknown_hops`) drops a whole train when another receiver's signal (Bluetooth, RC
       link, DJI, Wi-Fi, blind OFDM) covers ≥ 30 % of its channels (> half the hop width, overlapping in time), and
       records it in that signal's `explained_receiver_detections`.
     - The same rule drops a train named only from its hop timing ("…-like hopping link (hop timing)") when the other
       receiver DECODED those hops (status `success`, e.g. CRC-verified). Example (2026-12-16,
       `testdata/live/LIVE_FLRC_1M3_IDLE_2440MHz`): Semtech FLRC packets (1.35 MHz × 0.91 ms every 1.06 ms) also fit
       the Autel SkyLink uplink timing (1.2 MHz × 0.8 ms ± 15 / 20 %), and the report carried both labels.
     - Synthetic: a 2 MHz × 0.9 ms / 3.7 ms train on 7 channels is reported (270.3 hops/s); a Bluetooth-like 1 MHz ×
       0.366 ms / 1.25 ms train is not, and the three catalogued trains are not reported as unknown.
  - Synthetic (`tests/receivers/test_hoptrain.py`): Skydroid H12, SIYI MK15E and Autel-like trains named in a 34 ms
    block with random 4 MHz bursts (not named); edges within 10-15 us / 0.15 MHz. Cost ~5 ms per refined box
    (Python). Limitation: bursts touching in both time and frequency are measured as one.
  - **Systems:** DJI O4 (2T) / O4 Air Unit Lite (1T), O3, OcuSync 2, OcuSync 1, Herelink, Autel SkyLink, Walksnail
    dual- / single-antenna air units, the AR8030 family, DJI Lightbridge (confirmed live 2026-12-30; generation not
    identified), HDZero / Shark Byte (numerology not public:
    needs BW + raster), DJI O1, Cambium PMP 450.
  - **Example:** the 5805 MHz bench link ranks "Walksnail Avatar HD (dual-antenna air unit)" first (6 matches, 0
    conflicts).

## API (depends on `spectrum_intel.core` only)
```python
from spectrum_intel.receivers.digital_vtx import detect
ems = detect(x, fs, fc, {"report_wifi": False})   # Emission families: herelink | digital_vtx
```

## Pipeline plugin
- Runs on captures in 2.33–2.53 or 4.9–6.0 GHz.
- Herelink is reported only at 2400 MHz and above. Below that, the same PHY is LTE band 40 and is left to `lte`.
- A blind link inside a licensed cellular band is left to the `lte` / `nr` receivers.
- **Arbitration:** a blind link covered over more than half its band by a DJI video link or Herelink of the same
  subcarrier spacing is that receiver's signal: it is dropped and recorded on the host
  (`detection.explained_receiver_detections`), corroborating it.
- **Analog video is not searched (2026-12-20):** the plugin runs after `analog_vtx` (`after`) and passes the bands of
  the analog FM videos it found (`ctx["analog_video"]`). An FM video's line period (64 / 63.556 µs) looks like a
  CP-OFDM symbol to the lag-Tu search and gave up to 10 false "OFDM links" (Tu 51–66 µs) inside each video, at a
  high cost. `generic_detect(..., analog=...)` skips blind-link and blind-hop candidates inside each band widened by
  `ANALOG_VIDEO_MARGIN` (half its width each side) and drops a confirmed link centred there. Real OFDM outside the
  video is still searched. Run time per block: Hubsan X4 Air NTSC 59.6 -> 5.3 s (Python), PAL 5740 63.7 -> 15.8 s;
  C++ receivers on the 13 analog testdata captures 8-24 s -> 1-12 s, results identical except the false links
  (`Analog_20260804-161815`: two "unknown OFDM link, Tu 63.3 µs" beside the NTSC video). Check:
  `test_det_digital_vtx.py` `analog_video_check`.

## Validation
`tests/receivers/test_det_digital_vtx.py`:
- the Herelink carrier and PCI 411 are found; no Herelink false alarm on the DJI Mini 2, Mini 4 Pro, Phantom 4,
  D_20260916 Wi-Fi captures or pure noise; detection limit unchanged by the cell-id rule (−20.9 dB in-band, d = 66);
- **Autel EVO II** (`autel_check`, local CDRF sample `CDRF_AUTEL_EVO2_2457MHz_a`, skipped when absent): no Herelink,
  the blind link is Autel SkyLink-like;
- **blind links** (no protocol receiver): Herelink (lte_like, Tu 66.65 µs, 17.9 MHz at 2400.70 MHz), DJI Mini 2
  (lte_like, 18.1 MHz at 5770.61 MHz), Mini 4 Pro (dji_o4_like, 9.1 MHz at 5770.58 MHz, frame 2.486 ms), Phantom 4
  (lightbridge_like, CP 1/8, 10.3 MHz); none in noise or in the D_20260916 Wi-Fi + RC-uplink capture.
- **four links of one numerology** (`multi_link_check`, `LIVE_DJI_O2_MINI2SE_X4_2437MHz`): four Mini 2 SE 10 MHz
  links at 2415.5 / 2432.5 / 2442.5 / 2457.5 MHz, each found with its own sync root (365 / 502 / 399 / 44) →
  DJI OcuSync 2 (O2). Before 2026-12-06 only the 2415.5 MHz link was found (coherent cancellation, then the
  candidate merge).
- On `tmpdata/`: D_20260609-151042 ch0–3 (O4, 18 MHz, ch0 at about −5 dB in-band: 14 bursts, 2 symbol grids),
  D_20260515-192148 / -192835 (OcuSync 2, 18.3 MHz; PMP 450-like link on -192835), test_signal 2484 MHz ch3
  (OcuSync 2 10 MHz at 2466.46 MHz) and ch0 (O4 10 MHz at 2467.5 MHz).
- **hops beside a same-numerology link** (`tests/receivers/test_hops_o4plus.py`, synthetic, also the C++ vector
  `hops_*`): a strong 9 MHz 15 kHz link plus three 4.4 MHz 15 kHz hops on three channels; all three found with their
  whole band (the code before 2026-11-27 found none at hop amplitudes ≤ 0.12). Real capture:
  `LIVE_DJI_O4PLUS_MINI5PRO_5770MHz` uplink at 3.01 / 13.03 / 18.04 ms (`blind_hops_check`).
- **hops** (`blind_hops_check`): D_20260916 OcuSync 2 uplink at 5.589 / 9.591 / 15.589 / 19.589 ms (the 25.59 ms hop
  next to the LO tone is not found blind); D_20260609-151042 ch0 O4 uplink at 1.37 / 3.87 / 8.88 / 17.08 / 24.57 ms
  (plus 6.38 ms); no hops on noise, Mini 2, Mini 4 Pro, Phantom 4.
- Sensitivity (added noise): Mini 4 Pro and Mini 2 found to +5 dB, lost at +10 dB — the same limit as the `dji`
  receiver.
- **tx_antennas** (`python/tests/test_tx_streams.py`): synthetic time-domain CP-OFDM links with 2×6-tap channels
  and a fractional CFO give one stream for 1 TX at QPSK / 64-QAM and for CDD; `2tx_stbc_like` for STBC at 16 / 64-QAM
  and with the second branch at −10.6 dB; `2tx_sfbc_like` for SFBC (DC null); `unknown` for spatial multiplexing
  and below 20 dB SNR. `LIVE_OFDM_VTX_5805MHz`: `2tx_stbc_like` (kurtosis 1.55, delta −0.18, 4 runs), as on the bench.
- `bench/regress.py` on all testdata: the only change is the new Phantom 4 link; no false link in the live /
  sweep captures (LTE / NR carriers are found blind but are outside the plugin's range or in cellular bands).

The Herelink capture's frequency label is 10 MHz low; the pipeline corrects it from BLE adverts, giving a true
carrier of 2410.6 MHz.

## Model level (`fields.model`, research, PLAN M3 / M4)
`catalog.model_candidates` turns the ranked `system_candidates` into the common model block
(`core/drone_models.model_block`). It takes the best-scoring systems with no conflict and their published model
lists (`catalog.MODELS`, from `research/drone_transmitters/11_model_level_identification.md`). The DJI O3 / O4
channel centres narrow the generation, and the HDZero 17 MHz mode implies the RunCam Nano 90 camera. A 2-TX
measurement already conflicts the single-antenna systems. The block names one model only when exactly one fits.
Otherwise it lists the candidates with `unresolved_reason`. Synthetic and table tests only:
`tests/test_drone_models.py`, and C++ == Python on the `vectors/digital_vtx` catalog cases.

## Wider search bands (2026-10-23, PLAN G8; research)
- `plugin.in_range` uses `core.bands_india.DIGITAL_LINK_RANGES`: 1.35–1.444, 1.6–2.53 and 4.4–6.0 GHz. A blind link
  outside the ISM / FPV bands carries `band_context` (1.4 GHz UAV band 1430–1444 MHz, L-band 1.35–1.44 GHz, 1.6–2.33 GHz
  and 4.4–4.9 GHz government / professional bands) and the label suffix "in the … band".
- **PLAN I2 (research 2026-12-07, Indian military / UAS bands):**
  - The ranges also cover UHF 300–470 MHz (Silvus UHF, Indian UHF military links; TV starts at 470), 806–826 MHz
    (iWave mesh radios) and L 1.444–1.525 GHz (Silvus L, iWave, DRDO DEAL's L-band link).
  - Those additions (`DIGITAL_LINK_GATED`) are searched only when the energy detector saw an unflagged emission
    ≥ 0.6 MHz wide inside them (`_triggered`), because they hold mostly narrowband land-mobile traffic. A capture
    touching `DIGITAL_LINK_UNGATED` runs as before.
  - New band contexts: UHF 300–512 MHz government / defence, 806–826 MHz, L 1.444–1.525 GHz, 5030–5091 MHz UAS
    control, and 4.9–5.15 GHz government / professional (also custom FPV channels).
  - 2.53–2.69 GHz is LTE B41 in India, so links there are left to the cellular receivers.
- Cheap band gate (`blind.scan` / `blind_links` / `blind_hops` `skip`): a slice, candidate or hop hit whose band and IQ
  mirror are both inside an LTE / NR band is not processed (the plugin dropped such links anyway); the hop scan is
  skipped only when the whole usable band is cellular, because its threshold is a whole-grid statistic. On
  LIVE_1840MHz digital_vtx fell from 3.8 s to 0.2 s (Python) and ~2.6 s to ~0.65 s (C++).
- Own-band hop gate (`blind_hops`, `HOP_OWN_BAND_W` 0.6, 2026-12-21): a hop scan hit centred in a link of the same
  numerology, with the scan width at least 0.6 of that link's band, is the link's own burst whatever its time, and is
  not refined. Real hops are narrower than the link they share a numerology with (O2 1.1 of 18 MHz, O4 2.25 of
  >= 9 MHz, O4+ 1.12 of 9 MHz scan width). DJI 5 MHz Wi-Fi (CDRF Mavic Air): only 16 of ~69 bursts were link runs,
  the rest were refined as hops (306 refines of 0.36 s); digital_vtx 110 -> 16 s (C++), 139 -> 30 s (Python) per
  block, same output. Hop tests (O2 / O4 / O4+ uplinks) unchanged.

## Low-SNR drone path (`blind.emit_weak`; research, 2026-10-26)

A far or minimal-hardware drone's CP-OFDM video sits only a few dB over the noise. The blind scan already sums the
cyclic prefix coherently over the whole capture, so it **confirms** such a link (ACF z and strong 1 ms fold windows)
even when per-symbol segmentation — which needs each symbol's CP individually — collapses. Previously those links
were dropped at the burst gate (`sum(nsym) >= 40, longest >= 10`); now, when the aggregate evidence is strong
(`>= LOWSNR_WIN` strong windows, or a symbol-rate line), the link is still reported:

- **band** from the CP cross-spectrum over a burst-gated full symbol grid (coherent over the whole block, no
  per-symbol detection), **aggregate SNR** from the band power, numerology and carrier as usual;
- one whole-capture emission `ofdm_link_<SCS>kHz_lowsnr`; the plugin labels it
  `OFDM drone video link-like (... numerology, ... kHz SCS), low SNR`, confidence 0.6 (0.5 unknown-role), status
  `partial`, no bursts / transmit-stream / decode;
- a weak candidate whose band overlaps a strong decoded HDZero / Herelink link is that link's artifact at a nearby
  numerology and is dropped;
- a whole-capture link at `>= LOWSNR_SNR_MAX` = 20 dB is not weak: `unsegmented` = `short_or_hopping_bursts`, label
  `OFDM link-like (...), short or hopping bursts` (role not claimed), confidence 0.45; weaker ones keep
  `unsegmented` = `low_snr` and the label above. Review 2026-11-01: the 3 whole-capture links in testdata were all
  strong (23.6–34.6 dB: a Mini 4 Pro RC uplink in Wi-Fi ch 149, a piece of a Microhard link, the Mini 2 SE video
  after its hop); the real weak drone measured 13.1 dB.

**Validated** on a real 5840 MHz capture of a DJI drone at 500 m co-channel with strong Wi-Fi: the ~3 dB in-band
OcuSync (30 kHz SCS) video, which the energy-gated receivers miss, is now reported
`OFDM drone video link-like (DJI O4-like numerology, 29.98 kHz SCS), low SNR`. No false alarm on 10 noise blocks; a
clean synthetic link (even at −1 dB) still takes the normal strong path with resolved bursts.

**Strong bursts of other signals (2026-12-17, HOLI 2440 MHz):** the weak-link SNR is measured only on samples
≤ 100 × the median power, so a 60 dB BLE advert in the band no longer gives a weak link 44 dB SNR. When those strong
samples hold ≥ 50 % of the energy, they are blanked (± 0.1 ms) and the CP correlation at lag Tu must still reach
z ≥ 5 (`_cp_z_blanked`), else the link is dropped: it was the bursts' own structure, not a weak OFDM link (a false
link at an FLRC hop channel). A weak 15 kHz link at 2426 MHz passed (z ≥ 5) and stays reported, unconfirmed.

**CP evidence must be specific to lag Tu (2026-12-30, `off_lag_evidence`):** a cyclic prefix repeats only at lag
Tu. So a weak link's symbol-rate line must be ≥ 3× the strongest line at the same symbol period at lags 0.8 / 0.9 /
1.1 / 1.2 × Tu. Otherwise its strong 1 ms windows must exceed the most at those lags by ≥ `LOWSNR_WIN`. If neither
holds, the link is dropped. In the 2427 MHz Lightbridge capture, three weak "unknown OFDM" links (Tu 74.0 / 77.0 /
83.0 µs, from one 20 MHz slice at 2409 MHz) all had an 88.8 µs line of z 24–33 and no windows. Their line was as
strong at every lag (z 39–40), so it came from another emitter's envelope, not a CP. The band's lag ACF peaks only at
91.43 µs. Real weak links keep their evidence: off-lag lines ≤ 2 and no off-lag windows (synthetic weak 30 kHz links,
`test_lowsnr_drone.py::test_weak_link_still_reported`). The check costs 4 lags of CP metric per weak candidate.

## Sync fingerprint (`sync.py` + `catalog.sync_match`; research, 2026-10-31)

The fixed symbols of a link identify its protocol where the numerology cannot. On the link's slice (kept by
`blind_links` for links >= `SYNC_SNR_MIN` = 0 dB):

1. symbols on each burst's folded CP grid, plus the strongest CP peak in the two periods before the burst (a
   burst-start sync can stand off the grid: O4+ leads by P + 272 samples at 30.72 MSps); fractional CFO from the CP;
2. per symbol, three branches of the band: contiguous (DC a gap in the index, DJI mapping), even, odd. ZC test =
   |mean second difference| on tones above 5 % of the median power, > max(0.35, 6 / sqrt(pairs)); the angle gives
   u/L. A contiguous ZC wins over its comb branches; even and odd both coherent at different angles = dual comb;
   2b. burst-start symbols (position 0 / −1) that fail this at low SNR: the first difference A[n+1]·A*[n] of a ZC is
   a tone at −u/L (noise squared, not cubed), peak coherence > 5 / sqrt(pairs) (one FFT per symbol; ~6 dB gain:
   synthetic O4 resolves at 0 dB, the blind test alone at ~2 dB; old-firmware Mini 4 Pro at link SNR 4.8 dB);
3. clusters by (branch, angle); length = the prime nearest above the occupied index span (smoothed core, so noise
   tones do not widen it), or 601 / 1201 when the capture cuts the band; root by exact correlation in a window of
   ±1.2 % of L around L·u/L (scan on 4 symbols, confirm on 16; accepted >= 0.45); clusters resolving to the same
   sequence merge; unresolved near-flat phase (u/L < 0.02) or fewer than 3 symbols is dropped;
4. cadence: spacing in symbols, position in the burst (-1 = the off-grid lead), phase in the TDD frame. With >= 4
   symbols the frame is refined from the sequence's own times (`frame_us`): the period within ±5 % of the link's
   burst estimate that puts the most symbols within 50 µs of the grid (then the least deviation), the phase from
   those symbols; jittery low-SNR bursts (2.406 ms measured, 2.5 true) and a frame-timing jump no longer hide it.

`fields.sync` lists the sequences; `catalog.sync_match` → `fields.system_id` {system, sequence, model}. Cadence rules:
O4+ ZC-1201 = the off-grid lead (position −1); O2 slot = 7 among the spacings or all spacings multiples of 7 (no 6 /
13); O4 frame = burst position 0 within 50 µs of the frame grid. A sync sequence on the frame grid (>= 4 symbols)
also gives the numerology catalog its frame period. Rows
(`SYNC_SYSTEMS`): O4+ (15 kHz, ZC-1201 root 232 → Mini 5 Pro-like; dual-comb ZC-601 on 13-symbol blocks), O4 (30 kHz,
ZC-601 at the frame start: 155 → Mini 4 Pro-like (2026-10 firmware), 291 → Mini 4 Pro-like (older firmware), 330 →
Air 3S-like), O2 (15 kHz, ZC-601 / 1201 every slot: model
unresolved), O3 (dual comb every slot, from the public Air 2S decoder only); any other DJI-mapped ZC-601 / 1201 →
"DJI OcuSync family (generation unresolved)". The label becomes `<system> video link (<model>-like)`, confidence
0.85. When the DJI receiver hosts the same link (`arbitrate`), the fingerprint, `system_id` and (if the host has
none) the model move to the host and its label gains `(<system>, <model>-like)`.

**Validated** on `LIVE_DJI_O4PLUS_MINI5PRO_5770MHz`, `LIVE_DJI_O2_MINI2SE_2440MHz`, `LIVE_DJI_O4_MINI4PRO_2480MHz`,
`LIVE_DJI_O4_MINI4PRO_OLDFW_5770MHz` (user-labelled) and on synthetic O4 / band-cut O4 / O2 / O4+ / plain-OFDM /
0 dB O4 / frame-jump O4 links (`tests/receivers/
test_sync_fingerprint.py`). Cost 50–120 ms per link on real captures (Python).

