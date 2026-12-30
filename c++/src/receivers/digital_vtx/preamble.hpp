// Matched search for a link's fixed preamble, far below the noise floor (python
// receivers/digital_vtx/preamble.py): one engine, one Spec per protocol (walksnail.cpp: Walksnail goggle / VRX
// uplink; lightbridge.cpp: DJI Lightbridge video downlink). Delay-multiply correlation per band slice -> frame-folded
// candidates -> coherent check over every carrier (FFT) -> purity (or carrier-by-carrier sequence coherence) -> the
// link's other frames.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "core/types.hpp"

namespace si::rx::digital_vtx::preamble {

struct Spec {
  std::string name;
  const int8_t* iq = nullptr;   // template: int8 I/Q interleaved
  size_t length = 0;            // template samples
  double rate = 0;              // template rate
  std::vector<std::pair<double, double>> bands;
  double frame_s = 0, burst_s = 0, bw_hz = 0;
  size_t d = 64;                // delay of the delay-multiply
  double slice_rate = 0, slice_half = 0, slice_step = 0, slice_edge = 0, min_fs = 0;
  int n_fold = 8;
  double z_fold = 3.5;
  int n_raw = 4;
  double z_raw = 6.0, z_coh = 8.0, z_track = 6.0;
  double purity_gate = 2.0, purity_min = 0.5;
  double coh_min = 0.0;         // > 0: a candidate failing purity passes on its sequence coherence
};

// slicer(f_off, half_bw, rate, &ofs) -> band slice (python detector._slice32)
using Slicer = std::function<cfvec(double, double, double, double*)>;

struct Burst {
  double t_s = 0, z = 0;
};
struct Link {
  double center_off = 0, ofs = 0;
  std::vector<Burst> bursts;
  double z = 0, snr_db = 0;
};

// python search(S, slicer, fs, fc, n, noise): n = block length, noise = floor power per sample over fs. Strongest first.
std::vector<Link> search(const Spec& S, const Slicer& sl, double fs, double fc, size_t n, double noise);
// python slice_rate(S, n, fs): the fast FFT length nearest n S.slice_rate / fs, as a rate
double slice_rate(const Spec& S, size_t n, double fs);
// python centres(S, fs, fc): slice centres (offsets from fc)
std::vector<double> centres(const Spec& S, double fs, double fc);
// python frame_period(S, times): preamble period (s) on the frame lattice, or nullopt
std::optional<double> frame_period(const Spec& S, const std::vector<double>& times);
const cfvec& tpl(const Spec& S);   // the stored template at S.rate, unit norm

}  // namespace si::rx::digital_vtx::preamble
