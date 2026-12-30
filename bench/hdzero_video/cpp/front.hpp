// HDZero bench front end in C++: IQ -> equalised cells.
// Port of bench/hdzero_video/live.py to_27msps and tracking.demod_iq (frontend.py timing, symbols, integer_offset,
// used, common_phase, scattered_phase, pilot_mask, pilot_channel; tracking._front_y, _track, _static, _data_rows,
// _pilot_grid, _image_fit) with their default arguments. Numerics follow what numpy 2.2 / scipy 1.13 actually do
// (dtypes, fused complex multiply, Smith division, pairwise sums, temporary elision order) so the outputs match the
// Python reference to the last bit in most cells; see front.cpp for the details.
// Reentrant: no global mutable state.
#pragma once
#include <complex>
#include <cstddef>
#include <memory>
#include <vector>

namespace hdz {

constexpr int kN = 1024;       // FFT size
constexpr int kCP = 32;        // cyclic prefix
constexpr int kHalf = 444;     // used carriers -444..444
constexpr int kNK = 2 * kHalf + 1;   // 889

struct FrontResult {
  int nsym = 0;                                  // symbols
  std::vector<std::complex<float>> Z;            // nsym x 889, row-major: equalised cells (tracking.demod_iq's Z)
  std::vector<std::complex<float>> H;            // nsym x 889: the channel actually used (demod_iq's H)
  std::vector<int> starts;                       // preamble run starts (demod_iq's starts)
  int p0 = 0;                                    // scattered-pilot phase
  bool ok = false;                               // false: no link / no timing (Python raised an exception)
};

// Scratch buffers (~110 MB for a 2^21-sample block) kept between calls, so repeated calls do not pay for
// allocating and page-faulting them again (~15 ms per block). One per thread; not shared between threads.
class FrontWorkspace {
 public:
  FrontWorkspace();
  ~FrontWorkspace();
  FrontWorkspace(const FrontWorkspace&) = delete;
  FrontWorkspace& operator=(const FrontWorkspace&) = delete;
  struct Impl;
  std::unique_ptr<Impl> impl;
};

// y27: the link at 27 MSps, centred (live.to_27msps output).
FrontResult demod_iq(const std::complex<float>* y27, size_t n);
// Same, reusing a workspace and the result's storage (the fast path for a live stream).
void demod_iq(const std::complex<float>* y27, size_t n, FrontResult& out, FrontWorkspace& ws);

// Full precision variant (Z and H in complex<double>, as Python computes them); used by the parity tool.
struct FrontResultD {
  int nsym = 0;
  std::vector<std::complex<double>> Z, H;
  std::vector<int> starts;
  int p0 = 0;
  bool ok = false;
};
FrontResultD demod_iq_d(const std::complex<float>* y27, size_t n);
void demod_iq_d(const std::complex<float>* y27, size_t n, FrontResultD& out, FrontWorkspace& ws);

// live.to_27msps: mix the link at offset_hz to 0 Hz, resample_poly to 27 MSps (scipy's default Kaiser-5 filter).
std::vector<std::complex<float>> to_27msps(const std::complex<float>* x, size_t n, double fs, double offset_hz);

}  // namespace hdz
