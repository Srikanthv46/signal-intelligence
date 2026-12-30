// DJI Lightbridge video downlink: matched search for its fixed comb-2 preamble (python
// receivers/digital_vtx/lightbridge.py, bench 2026-12-30) on the common engine (preamble.cpp). 1024-FFT at 11.2 MS/s,
// 864 used subcarriers + DC null, CP 1/8; one fixed 1024-sample even-carrier symbol (no CP) every 14.000 ms.
#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "receivers/digital_vtx/preamble.hpp"

namespace si::rx::digital_vtx::lightbridge {

constexpr double RATE = 11.2e6;           // template rate (61.44 MS/s x 35 / 192)
constexpr size_t LENGTH = 1024;           // the preamble: one 1024-sample symbol, no CP
constexpr double FRAME_S = 14.000e-3;     // preamble period
constexpr double TU_S = 1 / 10937.5, CP_S = 1 / 10937.5 / 8;
constexpr double PRE_S = static_cast<double>(LENGTH) / RATE;
constexpr double BW_HZ = 865 * 10937.5;   // -432..+432 subcarriers (9.46 MHz)
constexpr int USED_SC = 864;
constexpr size_t D = 64;
constexpr double SLICE_RATE = 16.8e6;
constexpr double SLICE_HALF = 7.0e6, SLICE_STEP = 3.0e6, SLICE_EDGE = 4.5e6;
constexpr double MIN_FS = 14e6;
constexpr double Z_COH = 8.0;
constexpr double COH_MIN = 0.75;          // sequence coherence of a candidate failing purity (multipath)

extern const int8_t kPreambleIQ[2 * LENGTH];   // lightbridge_tpl.cpp (generated: gen_lightbridge_tpl.py)

const preamble::Spec& spec();   // python SPEC
// python search(slicer, fs, fc, n, noise): bursts = preambles. Strongest first.
std::vector<preamble::Link> search(const preamble::Slicer& sl, double fs, double fc, size_t n, double noise);
// python frame_period(times): preamble period (s) on the 14 ms lattice, or nullopt
std::optional<double> frame_period(const std::vector<double>& times);

}  // namespace si::rx::digital_vtx::lightbridge
