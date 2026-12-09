# dsss_link — single-carrier PSK / DSSS data links (research, PLAN I1)

**Why:** the radio links of medium and large Indian defence drones use direct-sequence spread spectrum (DSSS) or plain
single-carrier PSK, and the library had no detector for them. Examples are HAL's UDLU 1000A (UHF 450–500 MHz, DSSS,
TDD / FDD) and CDLS (C-band FDD, DSSS uplink), the IAI ELK-1882 backup links on Heron (spread spectrum) and DRDO
command links. Research: `research/drone_transmitters/22_india_defence_drones.md` §3, item I1.

**Detects** an unexplained energy box that is a linearly modulated single carrier. **Measures** the chip (symbol)
rate, BPSK or QPSK / QAM, the carrier frequency and the band context. Nothing is decoded: the spreading code is
unknown and military payloads are encrypted. Single-carrier PSK and DSSS look the same at chip level, so both are
named. A short spreading code could tell them apart, but long or encrypted codes show no period.

## How (`detector.analyse(ch, f0, f1, bursts)`)
1. **Gate (plugin).** The box comes from the energy detector and no receiver explained it. It must be 0.8–40 MHz
   wide, ≥ 6 dB, with ≥ 1 ms of bursts. Boxes in LTE / NR bands are skipped (WCDMA / CDMA belong to the operators), and
   so are the pulsed aeronautical bands (`arns_l`, `rnss_l5`, `radalt`: DME, SSR, ADS-B, FMCW altimeters).
2. **Slice.** The box's band at 3 × its width comes from the capture FFT (`core.dsp.Channelizer`). Only its bursts
   are kept, at most 2^16 samples.
3. **Envelope.** k = E|x|⁴ / E²|x|² must be ≤ 1.9. PSK plus noise is below 2. OFDM and band-limited noise are about
   2, and pulses / on-off keying (ADS-B) are well above.
4. **Chip rate.** The delay product y = x(t) x*(t − τ), with τ ≈ half a chip, has a periodic part at the chip rate Rc
   whatever the carrier offset. Its spectrum is searched over 0.3–1.3 × the width. The line must be ≥ 12 dB over the
   local median at both +f and −f, within 6 dB of each other; a chirp or a carrier offset gives a one-sided tone. The
   lowest line within 6 dB of the strongest is Rc (harmonics sit at 2 Rc), refined by parabolic interpolation.
5. **Width.** The box width divided by Rc must be 0.7–2.4: rectangular chips give about 2, RRC 1 + α.
6. **Modulation.** The x² spectrum must show one dominant line (BPSK), or else x⁴ (QPSK / square QAM). The line must
   be ≥ 15 dB over the median and ≥ 6 dB over the next line. PSK chip-rate sidelines (a symmetric pair at ±Rc, ±2 Rc)
   do not count as competitors. A line with an equal partner on one side only, 0.5–2 Rc away, is a two-tone GFSK /
   MSK spectrum (x^n puts the tones at ±n × the deviation). A two-tone x² spectrum (a real line, ≥ 20 dB over its
   neighbourhood) rejects the box before x⁴ is tried. The line frequency / n gives the carrier.
7. **802.11b.** 11 Mchip/s in the 2.4 GHz band is left to the Wi-Fi receiver.

## Labels
- `Single-carrier PSK / DSSS data link (<Rc> Mchip/s, BPSK-like | QPSK / QAM-like)`, plus `in the <band>` when
  `core.bands_india.uav_link_band` names the band. Examples: UHF 300–512 MHz government / defence, L 1.444–1.525 GHz,
  4.4–4.9 GHz, 5030–5091 MHz UAS control.
- Technology `psk_dsss_link`, family `other`, validation `research`. Confidence 0.55, status `partial`.
- Fields: `chip_rate_mcps`, `modulation`, `carrier_mhz`, `bw_mhz`, `bw_over_rate`, `envelope_k`, `rate_line_db` /
  `rate_line_neg_db`, `x2_line_db` / `x2_dominance_db` (and x4), `n_samples`, `duration_ms`, `band_context`.

## Validation (synthetic only: `python/tests/receivers/test_dsss_link.py`)
- **Detected:** BPSK and QPSK, rectangular and RRC (α 0.2 / 0.35) chips at 1–20 Mchip/s, 15 dB in-band. The chip rate
  is within 0.1 %, the modulation correct, the carrier within 10 kHz. Also bursty links (2 ms every 5 ms) and 16-QAM
  (named QPSK / QAM).
- **Low SNR:** detected at 0 dB in-band SNR (5 of 5 seeds, QPSK / BPSK RRC 5 Mchip/s); missed at −3 dB. At −3 dB
  the envelope is too close to Gaussian, and the energy detector would not see the box anyway.
- **Rejected:** GFSK (BLE-like 1 Mb/s, h 0.5), MSK (802.15.4-like 2 Mchip/s), CP-OFDM 10 MHz, band-limited noise and
  ADS-B-like pulse bursts, at 6 and 20 dB. GFSK / MSK gave 0 false positives in 80 trials at 0–20 dB.
- **Pipeline:** a 5 Mchip/s QPSK link at 4607 MHz gets the label `… (5 Mchip/s, QPSK / QAM-like) in the 4.4-4.9 GHz
  government / professional band`. An 11 Mchip/s link at 2437 MHz is left to Wi-Fi.
- **Time:** 11–65 ms per box on the development machine (Python; slice IFFT plus three 2^16-point FFTs), run only on unexplained
  wide boxes.

## Limits
- **No code, no payload.** DSSS cannot be told from plain PSK, and a make or model needs a real capture (file 22 §4).
- **Below the noise floor:** a DSSS link far below the noise floor (processing gain) is not seen. The energy detector
  must find the box first, and despreading needs the code.
- **Single-carrier QAM radios** (point-to-point microwave links in the 4.4–5 GHz government band) are also named here,
  as QPSK / QAM-like. That is correct at the PHY level; the role is not claimed.
- **Filtering:** strongly filtered chips (RRC α < 0.2) weaken the chip-rate line. Only α ≥ 0.2 is validated.
- **Bands skipped:** cellular bands, so a DSSS link inside an LTE band is not examined. Constant-envelope spread
  spectrum (MSK-based) is refused as FSK.
