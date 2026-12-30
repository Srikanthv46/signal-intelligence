// DJI Lightbridge preamble search (python receivers/digital_vtx/lightbridge.py): SPEC on preamble.cpp.
#include "receivers/digital_vtx/lightbridge.hpp"

namespace si::rx::digital_vtx::lightbridge {

const preamble::Spec& spec() {
  static const preamble::Spec S = [] {
    preamble::Spec s;
    s.name = "lightbridge";
    s.iq = kPreambleIQ;
    s.length = LENGTH;
    s.rate = RATE;
    s.bands = {{2.400e9, 2.4835e9}, {5.725e9, 5.850e9}};   // Lightbridge 2.4 GHz; Lightbridge 2 also 5.8 GHz
    s.frame_s = FRAME_S;
    s.burst_s = PRE_S;
    s.bw_hz = BW_HZ;
    s.d = D;
    s.slice_rate = SLICE_RATE;
    s.slice_half = SLICE_HALF;
    s.slice_step = SLICE_STEP;
    s.slice_edge = SLICE_EDGE;
    s.min_fs = MIN_FS;
    s.n_fold = 8;
    s.z_fold = 3.5;
    s.n_raw = 4;
    s.z_raw = 6.0;
    s.z_coh = Z_COH;
    s.z_track = 6.0;
    s.purity_gate = 2.0;
    s.purity_min = 0.5;
    s.coh_min = COH_MIN;
    return s;
  }();
  return S;
}

std::vector<preamble::Link> search(const preamble::Slicer& sl, double fs, double fc, size_t n, double noise) {
  return preamble::search(spec(), sl, fs, fc, n, noise);
}
std::optional<double> frame_period(const std::vector<double>& times) { return preamble::frame_period(spec(), times); }

}  // namespace si::rx::digital_vtx::lightbridge
