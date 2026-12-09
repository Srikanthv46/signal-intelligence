# emitters — burst → radio → drone-system association

Given Emission records from any receiver (DJI, Herelink, analog VTX, RC links), this decides:
- which bursts come from **one radio**, for example one hopping link seen on several channels;
- how strongly the physics says two radios of the same type are **different**;
- which radios belong to one **drone system**.

## How
- **Timing:** burst starts on one frame-clock lattice (frame period, slot phase; residual rms in ns), from
  CP-train fits re-timed on learned reference symbols.
- **Oscillator fingerprint:** carrier offset in ppm, consistent across hops because one crystal drives them all,
  and clock ppm.
- **Scoring:** a pairwise same-emitter log-likelihood ratio from per-family models (`families.py`), followed by
  average-linkage clustering. Each emitter carries its hop pattern, fingerprint, confidence and evidence.

## Blind CP-OFDM links and hops of any make (2026-11-27)
`digital_vtx` reports `ofdm_link_<SCS>kHz` (video / data) and `ofdm_hop_<SCS>kHz` (RC uplink) emissions with their
measured numerology (`tu_us`, `cp_us`). For an unknown system the integer subcarrier cannot be resolved (no DC null
or reference symbol is known, and a hop's band fit beside other signals is several subcarriers off). The carrier is
therefore measured **modulo the subcarrier spacing**:
- `_cp_wrapped`: CP-phase fine CFO relative to the nominal channel on the 0.5 MHz raster (DJI x.5 MHz; integer-MHz
  rasters lie on it), at a working rate N / Tu >= 1.15 x the band; the first symbol is the first CP-grid point whose
  CP correlation reaches half the burst median, looking two symbols before the energy edge.
- `_share_nominals`: bursts of one type less than one raster step apart are one channel and take the nominal of the
  member whose band centre lies closest to a raster point (a hop's band fit 443 kHz off rounded to the wrong point).
- Cue `oscillator_wrapped`: one crystal gives a wrapped normal around 0, independent crystals a uniform distribution
  over the spacing; across two channels a raster slip (step mod SCS) and a broad outlier term are allowed.
- Models `DIGITAL_HOP` / `DIGITAL_LINK` (by label prefix): hops are on the detector's `hop_period_ms` lattice with
  a 0.5 % period sigma (the period is estimated from energy edges: 5.02 ms for 5.000) and +-1-symbol slips; video
  bursts are re-timed per burst (no lattice).
- Emitter fingerprint `cfo_wrapped_hz` (circular inverse-variance mean after one outlier-rejection pass, e.g. a hop
  hit by Wi-Fi); a controller <-> drone `linked` entry when the hop and video offsets agree within 3 sigma (0.1 ppm
  lock residual) and an unrelated radio would match by chance with p <= 0.5 (`p_chance` is reported).

Bench 2026-11-27:
- **Mini 5 Pro (O4+, LIVE_DJI_O4PLUS_MINI5PRO_5770MHz).** The video is one emitter: 7 bursts at +7066 Hz (spread 493 Hz).
  The 3 found hops are one emitter at +6640 Hz; the one hit by the MikroTik link is dropped as an outlier. The two
  are linked: 426 Hz apart, p_chance 0.30.
- **Mini 4 Pro (O4, LIVE_DJI_O4_MINI4PRO_2480MHz).** The video is one emitter: 13 bursts at +1840 Hz. The hops are
  one emitter on 2463.5 and 2464.5 MHz at −8303 Hz (spread 57 Hz, pairwise LLR +7.6 to +8.5). The uplink is
  10 kHz off the video, so not frequency-locked, and they are not linked.
- **Test:** `tests/receivers/test_assoc_ofdm.py` (synthetic: two controllers on the same channels, one drone video,
  a misfit band, early and late energy edges).

The same answer across blocks: `spectrum_intel.api.EmitterTracker` follows `emitters` fingerprints (and decoded
identities of every other signal) from block to block.

## API (depends on `spectrum_intel.core` only)
```python
from spectrum_intel.receivers.emitters import measure_fingerprints, associate, _assoc_models
measure_fingerprints(x, fs, fc, emissions)
for em in associate(emissions, fc, models=_assoc_models()):
    print(em.emitter_id, em.family, em.frequencies, em.confidence)
```
`extract_bursts(x, fs, fc)` produces 15 kHz-OFDM bursts directly, for use without the other receivers.

## Pipeline plugin
- `postprocess` adds `report["emitters"]` and tags each signal with `decoded.fields.emitter_ids`.
- `finalize_report` adds the `signal_ids` of each emitter.

## Validation
`tests/receivers/test_drone_assoc.py` (pytest): the 5 DJI uplink hops in D_20260916 form one emitter; injected and
synthetic two-radio cases split correctly; same-clock clones are reported as ambiguous.
