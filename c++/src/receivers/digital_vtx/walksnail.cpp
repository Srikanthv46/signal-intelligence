// Walksnail goggle / VRX uplink preamble search (python receivers/digital_vtx/walksnail.py): SPEC on preamble.cpp.
#include "receivers/digital_vtx/walksnail.hpp"

namespace si::rx::digital_vtx::walksnail {

const preamble::Spec& spec() {
  static const preamble::Spec S = [] {
    preamble::Spec s;
    s.name = "walksnail uplink";
    s.iq = kPreambleIQ;
    s.length = LENGTH;
    s.rate = RATE;
    s.bands = {{BAND_LO, BAND_HI}};
    s.frame_s = FRAME_S;
    s.burst_s = BURST_S;
    s.bw_hz = BW_HZ;
    s.d = D;
    s.slice_rate = RATE;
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
    return s;
  }();
  return S;
}

std::vector<Link> search(const Slicer& sl, double fs, double fc, size_t n, double noise) {
  return preamble::search(spec(), sl, fs, fc, n, noise);
}
double slice_rate(size_t n, double fs) { return preamble::slice_rate(spec(), n, fs); }
std::optional<double> frame_period(const std::vector<double>& times) { return preamble::frame_period(spec(), times); }
const cfvec& tpl() { return preamble::tpl(spec()); }

}  // namespace si::rx::digital_vtx::walksnail
