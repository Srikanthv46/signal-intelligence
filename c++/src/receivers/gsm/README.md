# gsm (C++) — GSM BCCH carrier receiver

Port of `python/spectrum_intel/receivers/gsm` (plugin `gsm`, capture level, `after = lte`, owns its band).

**What:** every 200 kHz ARFCN inside GSM-900 / DCS-1800 downlink energy regions (100 kHz - 6 MHz wide):
FCCH (pure +67.708 kHz tone) -> GSM BCCH carrier confirmed, residual CFO; SCH one TDMA frame later
(coherent since 2026-12-23: training-sequence timing, least-squares 5-tap channel, 16-state max-log BCJR, rate-1/2 K=5 Viterbi, CRC-10) -> BSIC
(NCC, BCC), T1/T2/T3', frame number.

**How (`sch.hpp`):** `find_fcch` (sliding tone purity, plateau start), `demod_sch` (+-20 symbol search, both
polarities), `viterbi`, `crc10_ok`, `sch_fields`. The plugin channelises each ARFCN at 4 samples/symbol with
the receiver ppm from `ctx.cache["ppm"]` (lte) or `["sweep_ppm"]`; ARFCNs are decoded in parallel
(`si::pmap`, ordered) after the same in-order de-duplication as Python.

**C++ API:** `si::rx::gsm::{find_fcch, demod_sch, viterbi, crc10_ok, sch_fields, arfcn_freq}`.

**Parity:** 16/16 inputs identical (cellular 928 MHz: 8 BCCH carriers, FCCH found, SCH not decoded, as Python).
The SCH success path is checked by `tests/unit/test_rx_gsm.cpp` on synthetic FCCH + SCH bursts
(`tests/vectors/gsm/gen_gsm.py`: FCCH start/CFO/purity, soft bits, Viterbi bits, CRC, BSIC/FN fields).

**Deviations:** the FCCH sliding sums use running sums re-anchored every 64 samples instead of numpy's
convolution (~1e-13 relative); no decision moved on the vectors or testdata.

**Uplink (2026-12-08, `uplink.hpp`):** port of `uplink.py` and the plugin's `_uplink` (training-sequence match of
handset normal bursts, frame-predicted re-tests, neighbour-leakage de-duplication); ARFCNs run in parallel
(`si::pmap`, ordered). `tests/unit/test_gsm_uplink.cpp` == python on `vectors/gsm_uplink` (GMSK references to 1e-9,
ARFCN plan, TSC / correlation / timing / CFO on synthetic bursts and noise). The plugin uses `searchable()` for
downlink and uplink candidates. Parity on testdata pending.

**2026-12-23 low SNR (ported with Python):** `demod_sch_mlse` / `sch_sync` (coherent SCH), weak FCCH (`min_pur`)
confirmed by the SCH, coherent FCCH timing + refined CFO, `weak_carriers` mean-power trigger (40 strongest ARFCNs).
`tests/vectors/gsm/gen_gsm_lowsnr.py` → `gsm_lowsnr.json` (FCCH + coherent SCH at 12 / 3 / 0 / −3 / −8 dB);
`gsm.json` regenerated (FCCH start changed); `test_rx_gsm.cpp` new case. ~3.5 ms per ARFCN; 0.06–0.2 s per block.
Parity `--receivers gsm,lte,nr`: 9/9 inputs identical (gsm 49 signals, 0 diffs).
