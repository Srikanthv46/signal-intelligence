# dsss_link (C++) — single-carrier PSK / DSSS data links (research, PLAN I1)

Port of `python/spectrum_intel/receivers/dsss_link` (detector.py, plugin.py). Same method; see the Python README for
the reasoning, the validation (synthetic only) and the limits. Research:
`research/drone_transmitters/22_india_defence_drones.md` (HAL UDLU 1000A / CDLS-class DSSS links, IAI spread-spectrum
backup links).

## What it does
- **Gate (per-signal decoder `dsss_link`):** an unexplained energy box 0.8–40 MHz wide, ≥ 6 dB, ≥ 1 ms of bursts,
  outside LTE / NR bands and the pulsed aeronautical bands (`arns_l`, `rnss_l5`, `radalt`).
- **Measures** from the box's slice (capture FFT at 3 × its width, its bursts, ≤ 2^16 samples):
  - the envelope k (≤ 1.9);
  - the chip rate, from symmetric lines of the delay product x(t) x*(t − ~Tc/2) over 0.3–1.3 × the width;
  - width / rate (0.7–2.4);
  - BPSK or QPSK / QAM, from one dominant x² or x⁴ line (a two-tone x² spectrum = GFSK / MSK is refused);
  - the carrier.
- **Label:** "Single-carrier PSK / DSSS data link (R Mchip/s, BPSK-like | QPSK / QAM-like)" + band context. Technology
  `psk_dsss_link`, family `other`, research. 11 Mchip/s in the 2.4 GHz band is left to Wi-Fi.

## C++ API (`namespace si::rx::dsss_link`, depends on core/ only)
```cpp
#include "receivers/dsss_link/detector.hpp"
si::Json r = analyse(ch, f0, f1, {{t0, t1}, ...});   // r["class"] == "psk_dsss" or null (+ r["why"])
```

## Implementation notes
- Float64 from the slice on, as the Python detector (`astype(complex128)`); FFTs `fft::fft` on complex128 (pocketfft,
  as numpy); medians `np::median`; complex products `np::cmul`; Python `round()` as `py_round` / `py_round_int`.
- The 64 strongest delay-product bins are tested in descending order (stable sort; numpy's unstable argsort differs
  only on exact ties, which do not change the chosen line).
- Unit test: `tests/unit/test_rx_dsss_link.cpp` on vectors from `tests/vectors/dsss_link/gen_dsss_link.py` (Python
  reference outputs).
