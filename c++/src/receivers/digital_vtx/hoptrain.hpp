// Hopping links of any modulation from their energy bursts alone (python receivers/digital_vtx/hoptrain.py;
// research 2026-11-27, research/drone_transmitters/20_non_dji_links.md).
//
//   gate(boxes)                      -> the coarse boxes worth re-measuring (similar boxes on several channels)
//   refine_all(iq, fs, fc, boxes)    -> bursts re-measured from the IQ (merged boxes split, edges tightened)
//   hop_trains(bursts, duration_s)   -> trains: width, on-time, hop period from the start-time lattice, channels
//   unknown_train_ok(train)          -> an unmatched train worth reporting as an unknown hopping link (PLAN I3)
#pragma once

#include <optional>
#include <utility>
#include <vector>

#include "core/types.hpp"

namespace si::rx::digital_vtx::hoptrain {

// (t0 s, t1 s, f0 Hz, f1 Hz, snr dB), as the python tuples (compared lexicographically)
struct HBox {
  double t0 = 0, t1 = 0, f0 = 0, f1 = 0, snr = 0;
  bool operator<(const HBox& o) const;
};

struct Train {
  std::vector<HBox> bursts;
  double bw_mhz = 0, on_us = 0;
  std::optional<double> period_ms;
  double lattice_fit = 0;
  int n_channels = 0;
  dvec channels_mhz;
};

// python _period(starts) -> (period_s or None, fit)
std::pair<std::optional<double>, double> period(const dvec& starts);
std::vector<HBox> gate(const std::vector<HBox>& boxes);
std::vector<HBox> refine(const cfvec& iq, double fs, double fc, const HBox& box);
std::vector<HBox> refine_all(const cfvec& iq, double fs, double fc, const std::vector<HBox>& boxes);
std::vector<Train> hop_trains(const std::vector<HBox>& boxes, double duration_s);
// python unknown_train_ok (PLAN I3): an unmatched train strong enough to report as an unknown hopping link
bool unknown_train_ok(const Train& tr);

}  // namespace si::rx::digital_vtx::hoptrain
