# FSK rate table: radio-chip data-sheet rates (2026-12-16)

**Question:** clean FSK bursts at a rate missing from `FSK_CLASSES` became `fsk_unknown` (below 0.5 confidence) and
lost their identity. That is how the SX1280 FLRC link (`bench/flrc_1m3`) became "BPSK-like". Which data-sheet rates
are affected?

**Bench (`bench_rates.py`):**
- one synthetic 2.4 GHz FHSS link per rate: 1 packet per ms on a 2 MHz grid, 20 dB in-band SNR, white noise,
  2 seeds × 8 packets;
- rates covered: SX1280 FLRC (2.6 / 2.08 / 1.3 / 1.04 / 0.65 / 0.52 / 0.325 / 0.26 Mb/s, h 0.5), SX1280 GFSK
  (2.0 / 1.6 / 0.8 / 0.5 / 0.4 / 0.25 / 0.125 Mb/s, h 0.5 and 1), nRF24 (2M ±320k, 1M / 250k ±160k), A7105 500k,
  CC2500 (250k MSK, 128.1k, 100k, 70k), ELRS 300k;
- results: `before.json` / `after.json`.

**Measurement:**
- the rate is measured within 0.1 % at every rate up to 1.3 MBd;
- deviation reads ~0.8 × the true value;
- above 1.3 MBd no rate is measured (`_symbol_rate` r_hi = 1.3e6, and the smoothing caps it at 16 MSps), so the
  1.6 / 2.6 Mb/s bursts are `nb_burst`;
- 2.0 / 2.08 Mb/s are sliced by the ESB path (`esb_like_2m`).

**Before → after (labels of 16 packets):**

| Rate | Before | After |
|---|---|---|
| FLRC 1.04 | bluetooth_like | flrc_1m04_like |
| GFSK 0.8 (h 0.5 / 1) | fsk_unknown | gfsk_800k_like |
| FLRC 0.52 | afhds2a_like | flrc_520k_like |
| GFSK 0.5 h0.5, A7105 0.5 | afhds2a_like | afhds2a_like (rate cannot separate them) |
| GFSK 0.4 (h 0.5 / 1) | fsk_unknown | gfsk_400k_like |
| FLRC 0.325 | elrs_gfsk_like | flrc_325k_like |
| ELRS 0.3 | elrs_gfsk_like | elrs_gfsk_like |
| FLRC 0.26, GFSK 0.25, CC2500 MSK 250k | fsk_unknown | gfsk_250k_like |
| nRF24 250k | elrs_gfsk_like 6 / fsk_unknown 10 | gfsk_250k_like |
| GFSK 0.125, S-FHSS 128.1k | fsk_unknown | gfsk_125k_like |
| FrSky LBT 100k | fsk_unknown | fsk_100k_like |
| nRF24 1M | nb_burst / fsk_unknown | unchanged (deviation reads 100 kHz, below the Bluetooth row) |
| 1.6 / 2.6 Mb/s | nb_burst | unchanged (rate not measured) |

- Pure noise (6 captures): no labels before or after.

**Open:**
1. Measure rates above 1.3 MBd (a change to the measurement itself, not the table).
2. nRF24 1M labelling.
3. A testdata regression for the label changes on real captures.
