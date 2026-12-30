// Walksnail Avatar goggle / VRX uplink: matched search for its fixed preamble (python
// receivers/digital_vtx/walksnail.py, bench 2026-12-22) on the common engine (preamble.cpp). Delay-multiply
// correlation per 9 MHz band slice -> frame-folded candidates -> coherent check over every carrier (FFT) -> purity ->
// the link's other frames. AWGN sweep of the bench capture: every burst down to -8 dB in-band SNR.
#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "receivers/digital_vtx/preamble.hpp"

namespace si::rx::digital_vtx::walksnail {

constexpr double RATE = 11.2e6;           // template rate (61.44 MS/s x 35 / 192)
constexpr size_t LENGTH = 3456;           // 308.6 us: 3 symbol lengths
constexpr double BAND_LO = 5.100e9, BAND_HI = 6.000e9;
constexpr double FRAME_S = 7.163e-3;      // burst period
constexpr double BURST_S = 947.6e-6;      // burst length
constexpr double BW_HZ = 433 * 10937.5;   // 433 subcarriers
constexpr double TU_S = 1 / 10937.5, CP_S = 1 / 10937.5 / 8;
constexpr size_t D = 64;                  // delay of the delay-multiply
constexpr double SLICE_HALF = 4.5e6, SLICE_STEP = 4.0e6, SLICE_EDGE = 2.4e6;
constexpr double MIN_FS = 10e6;
constexpr double Z_COH = 8.0;

extern const int8_t kPreambleIQ[2 * LENGTH];   // walksnail_tpl.cpp (generated: gen_walksnail_tpl.py)

using Slicer = preamble::Slicer;
using Burst = preamble::Burst;
using Link = preamble::Link;

const preamble::Spec& spec();   // python SPEC
// python search(slicer, fs, fc, n, noise): n = block length, noise = floor power per sample over fs. Strongest first.
std::vector<Link> search(const Slicer& sl, double fs, double fc, size_t n, double noise);
// python slice_rate (preamble.slice_rate with SPEC)
double slice_rate(size_t n, double fs);
// python frame_period(times): burst period (s) on the frame lattice, or nullopt
std::optional<double> frame_period(const std::vector<double>& times);
const cfvec& tpl();   // the stored template at RATE, unit norm

}  // namespace si::rx::digital_vtx::walksnail
