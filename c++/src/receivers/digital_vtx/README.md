# digital_vtx (C++) — Herelink, HDZero and any CP-OFDM video/data link

Port of `python/spectrum_intel/receivers/digital_vtx` (detector.py, plugin.py). Same method; the Python
README and the detector.py docstring describe the physics.

## What it does
- **Herelink** (CubePilot, LTE Rel-8 downlink PHY in the 2.4 GHz ISM band): the capture FFT (spur bins
  notched) is sliced at every 10 kHz carrier hypothesis to 1.92 MSps; the energy-normalised PSS matched filter
  (roots 25/29/34) is clipped, folded on the 5 ms half-frame, dilated ±1 sample and normalised by
  max(row median, global median). Candidates (z > 7, one per ±400 kHz) are refined: carrier/root search over
  ±28 subcarriers × 2.5 kHz then 250 Hz, PSS instances on a 5 ms grid (least-squares frame period and clock
  ppm), SSS over all half-frames → PCI and 10 ms frame phase, a PSS-purity test (rejects DJI's 5 ms ZC slot),
  20/10 MHz mode from the PSD shape, per-subframe power → control (sf 0/5), video (DL runs) and uplink
  (activity in the silent subframes) bursts, CP-phase CFO (link and per burst).
- **Any CP-OFDM link (Tu >= 10 us), blind** (`blind.cpp`, python `blind.py`): time-AGC'd lag-Tu ACF scan over
  10/20 MHz slices (coherent over the capture plus |ACF| per 0.5 ms chunk, so several same-numerology links in a
  slice do not cancel; merged candidates beside a found link re-tried, 2026-12-06), symbol-rate line / per-window
  fold confirmation (symbol-line interpolation only at a peak, within its bin), sub-sample Tu (per-chunk |ACF|) with integer-lag slice rates,
  CP cross-spectrum band, bursts on local symbol grids, TDD frame completion, then band and bursts from in-band
  power (`core/bursts`: on-vs-off rectangle fit, energy runs seeded by the CP runs), duplicate / IQ-image removal;
  numerology table with roles (drone / infrastructure / wifi).
- **Hopping narrowband CP-OFDM links (RC uplinks), blind** (`blind_hops`): `core/ofdm15k` window scan at every blind
  link's numerology and at 15 / 30 kHz, threshold statistics without the blind links' bands (`stats_exclude`);
  hits inside a burst of their own numerology's link skipped; per hit envelope edges, on-vs-off band (rectangle fit,
  re-centred and widened x1.5 per pass up to 8 MHz), CP-fold verification (z > 6), of two refinements of one burst
  the stronger kept; hop cadence tracking; one numerology per hop; dwell / width consistency; hop channels.
  Emissions `ofdm_hop_<SCS>kHz`, one report signal per channel. 2026-11-27: the DJI O4+ (Mini 5 Pro) 15 kHz uplink
  beside its 15 kHz video == python on `vectors/digital_vtx/hops_*` (`test_rx_digital_vtx_hops.cpp`).
- **Hop trains: hopping links of any modulation** (`hoptrain.cpp`, research 2026-11-28): energy boxes gated,
  re-measured from the IQ (PSD half-power edges, float64 band-limited envelope, merged boxes split), grouped by
  width / on-time with a hop lattice, matched to `catalog::hop_model` -> `hop_train` emissions, technology
  `drone_hopping_link`. == python on `vectors/digital_vtx/hoptrain*` (`test_rx_digital_vtx_hoptrain.cpp`: gate,
  refine, refine_all, period, hop_trains) and on the 34 ms synthetic of `test_hoptrain.py` (22/22 signals identical).
  **Unknown hopping links (PLAN I3, research 2026-12-07):**
  - `hoptrain::unknown_train_ok` (≥ 6 hops, ≥ 3 channels, fit ≥ 0.8, no Bluetooth slot lattice) → "unknown
    frequency-hopping link (W MHz hops, R hops/s)", technology `frequency_hopping_link`, fields `hop_rate_per_s`,
    `hop_span_mhz` and `band_context`.
  - `drop_explained_unknown_hops` in `arbitrate` mirrors python's `_drop_explained_unknown_hops`: a whole train
    covered ≥ 30 % by another receiver's signal is dropped and recorded.
  - The rules are tested in `test_rx_digital_vtx_hoptrain.cpp`.
- **Search ranges (PLAN I2):** `bands::digital_link_ranges()` adds UHF 300–470 MHz, 806–826 MHz and L 1.444–1.525 GHz.
  Those (`digital_link_gated()`) run only when the energy detector has an unflagged emission ≥ `kDigitalLinkGateBw`
  (0.6 MHz) inside them (`triggered()`). New `uav_link_band` contexts: UHF military, 806–826 MHz, L 1.444–1.525 GHz,
  5030–5091 MHz UAS control, 4.9–5.15 GHz.
- **Transmit antennas** (`streams.cpp`, python `streams.py`): on blind links with SNR ≥ 20 dB, the slice kept by
  `blind_links` (`Link::slice`, `keep_slice_snr`). Per burst it folds the CP grid and takes the CP-phase CFO, then
  computes per-subcarrier kurtosis and the Alamouti pair power correlation (time / per-block frequency) on runs of
  ≥ 20 full-band symbols. Result in `features.tx_antennas`: `2tx_stbc_like` / `2tx_sfbc_like` / `1_stream_like` /
  `unknown`, with a label suffix `2-TX STBC-like`. Grid rounding is half to even (`nearbyint`), as in numpy.
- `hdzero.cpp` (python `hdzero.py`, 2026-10-22): `slice_plan`, `hdzero_links` (CP fold on the fractional grid,
  fractional CFO, per-symbol FFT with the half-sample start correction, continual-pilot coherence over the integer
  offsets, preamble blocks → frame period) and `detail::hdzero_detect` (family `hdzero`, label `hdzero_video`). The
  plugin labels it `HDZero digital FPV video link` with `catalog::hdzero_model`. Unit test against
  `vectors/digital_vtx` (`hdzero.cf32`: a synthetic link at R1 + 20 kHz, ~10 dB): slice plans, search log, links and
  detect() features identical to Python. `parity.py` 2026-10-22: 48 / 48 inputs identical, incl. LIVE_HDZERO_5658MHz.
- Plugin `digital_vtx` (package `digital_vtx`): capture-level `EmissionReceiver`, in range of the 2.4 and
  5 GHz FPV ranges; keeps Herelink above 2400 MHz (confidence ≥ 0.5) and unknown OFDM with confidence ≥ 0.6,
  blind links outside cellular bands whose role is not wifi; groups blind links by (family, label, carrier);
  `arbitrate` attributes a blind link to a DJI video link / Herelink of the same SCS covering > half its band, a
  blind hop channel to a DJI uplink hop it overlaps (or to a DJI video link whose bursts and band hold most of its
  hops). The analog_vtx plugin absorbs weak digital_vtx detections inside a VTX's FM
  spectrum (done there, as in Python).

## C++ API (`namespace si::rx::digital_vtx`, depends on core/ only)
```cpp
#include "receivers/digital_vtx/detector.hpp"
std::vector<si::Emission> em = detect(iq, fs, fc, /*report_wifi=*/true);  // herelink | digital_vtx | wifi_ofdm
auto links = blind::blind_links(slicer, fs, fc, usable, noise);   // blind.hpp building blocks
auto [name, hits] = classify_numerology(tu_us, bw_mhz);
```
Files: `detector.cpp` (entry, slice, PSS template), `herelink.cpp` (fold search, refinement, bursts),
`generic.cpp` (numerology table, blind links -> emissions), `blind.cpp` (blind CP-OFDM detector), `common.hpp` (internal helpers), `plugin.cpp`.

## Exactness notes
- Fold search: float32 throughout as numpy/scipy (complex64 slices, scipy single-precision IFFT, float64
  cumsum of the float32 energy, float32 mean/clip/fold sum); rows go through pocketfft's multi-row transform
  (`fft::fft_rows`) in batches of 16, per-row identical to scipy's batched `ifft(axis=1)`.
- `np.exp(1j*θ)` via `__sincos` (cexp); θ as numpy's complex multiplies/divisions leave it
  (`((2π·df)·n)·(1/ofs)` in the carrier search); `round()` follows the numpy-vs-Python float type of each value.
- BLAS-backed dot products (`np.correlate`, `np.vdot`, `np.convolve`) are summed sequentially (Python sums
  them in OpenBLAS order): last-bit differences only, no decision on testdata depends on them.

## Parity
`parity.py` (all receivers): 28/28 inputs identical, 2026-10-13 (digital_vtx 2/2: Herelink PCI 411, the
Phantom 4 Lightbridge-like link); tmpdata (`dji`, `digital_vtx`): 8/8 identical, incl. the PMP 450-like links.
Unit tests: `tests/unit/test_rx_digital_vtx.cpp` (vectors from `tests/vectors/digital_vtx/gen_digital_vtx.py`):
PSS template, slice, fold search, carrier search, blind scan / confirmation / segmentation / frame period and
completion / band, numerology table and detect() on a synthetic capture; tx_streams on two synthetic link slices
(1 TX 64-QAM → `1_stream_like`, STBC 16-QAM → `2tx_stbc_like`; values to 1e-3, notes identical).
2026-10-21 (tx_antennas): `parity.py --inputs LIVE_OFDM_VTX_5805MHz`: identical (digital_vtx 2/2, incl.
`tx_antennas` = `2tx_stbc_like`).

Timing (Herelink capture, 2 M samples at 61.44 MSps): receiver 5.4 s with 2 threads (3.8 s with 4) vs
Python detect 9.8 s (4 threads, scipy workers = all cores). The PSS fold (16 k IFFTs of 62 500 points) is
~90 % of it.

## Low-SNR drone path (research)
Port of `blind.emit_weak` / the `low_snr` link field (python `blind.py`, `detector.py`, `plugin.py`): a confirmed
CP-OFDM link whose per-symbol segmentation is below the noise is reported as one whole-capture
`ofdm_link_<SCS>kHz_lowsnr` emission ("... low SNR"). Band from the CP cross-spectrum over a burst-gated full symbol
grid; a weak candidate overlapping a strong HDZero / Herelink link is dropped. Byte-identical to Python on the real
5840 MHz DJI-at-500 m capture; the digital_vtx synthetic vectors (`vectors/digital_vtx/ref.json`) gained the
additive `low_snr` field; 2026-11-01: `unsegmented` (`low_snr` / `short_or_hopping_bursts` at >= 20 dB, label
"OFDM link-like (...), short or hopping bursts", confidence 0.45).
2026-11-27: the burst gate of `emit_weak` is python `_movsum` (valid, left-aligned float64 cumsum difference, length
n-k+1), not a centred `uniform_filter1d`, and the grid is `np.arange(0, dur-ts, ts)` (ceil count, values i·ts, also
for the < 8-symbol fallback). The centred filter shifted the > median gate by k/2 samples and moved the band edges.
Parity identical on D_20260211-161341, LIVE_ANALOG_VTX_PAL_5740MHz, Analog_20260804-161815,
LIVE_ANALOG_VTX_5945MHz_weak.

## Sync fingerprint (research, 2026-10-31)
Port of `sync.py` (`sync.cpp`), `catalog.sync_match` (`catalog.cpp`, same `SYNC_SYSTEMS` rows) and the plugin's
label / evidence / `arbitrate` carry-over. Exactness: numpy's complex division by a real (Smith: x·(1/L)), `expj`
for np.exp(1j·x), pairwise sums and means, axis-0 means as sequential row sums, stable sorts, Python float `%`.
`tests/unit/test_rx_digital_vtx_sync.cpp` == python on `vectors/digital_vtx/sync_*` (O4, band-cut O4, O2, O4+, 0 dB
O4, frame-jump O4); parity on `LIVE_DJI_O4PLUS_MINI5PRO_5770MHz`, `LIVE_DJI_O2_MINI2SE_2440MHz`, `LIVE_DJI_O4_MINI4PRO_2480MHz`,
`LIVE_DJI_O4_MINI4PRO_OLDFW_5770MHz`: 4/4 identical (2026-11-01; burst-start first difference, frame refinement from
the sync times, unresolved clusters >= 3 symbols, root 291).

