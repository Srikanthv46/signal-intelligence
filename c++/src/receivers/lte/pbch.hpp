// LTE downlink front end and PBCH / MIB decoder (python: receivers/lte/pbch.py).
//
// Implemented from 3GPP TS 36.211 (OFDM numerology, CRS 6.10.1, PBCH 6.6, transmit diversity 6.3.4.3),
// TS 36.212 (CRC 5.1.1, tail-biting convolutional code 5.1.3.1, sub-block interleaver / rate matching 5.1.4.2,
// BCH 5.3.1) and TS 36.331 (MasterInformationBlock). Depends on core/ only.
//
// Pipeline: Channelizer slice centred on the carrier -> fine PSS timing per half-frame, linear fit (timing +
// sample-clock error) -> OFDM grid of the needed subframes -> CFO from the CP, then CRS slot-to-slot phase (+
// 2 kHz alias) -> CRS channel estimate per antenna port -> PBCH REs, SFBC combining, QPSK LLRs -> descrambling
// (4 frame offsets) -> rate recovery to 120 coded bits -> tail-biting Viterbi -> CRC-16 with antenna mask -> MIB.
//
// Conventions: LLR > 0 means bit 0. Subcarrier index k = 0..12*N_RB-1 (DC not counted), as in 36.211.
#pragma once

#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "core/dsp.hpp"
#include "core/npcompat.hpp"
#include "core/types.hpp"
#include "receivers/lte/cellsearch.hpp"

namespace si::rx::lte::pbch {

using Bits = std::vector<int8_t>;

constexpr double kFRef = 30.72e6;  // 36.211 Ts = 1/30.72 MHz
constexpr int kNRef = 2048;
constexpr int64_t kSubframeRef = 30720;
constexpr int64_t kFrameRef = 307200;
constexpr int kNRbMax = 110;
constexpr int kBwNRb[6] = {6, 15, 25, 50, 75, 100};  // MIB dl-Bandwidth n6..n100
constexpr int kPssRoots[3] = {25, 29, 34};

// np.exp(0 + 1j*im): libm cexp (on Apple __sincos, which may differ from sin() in the last bit)
cd expj(double im);

int symbols_per_slot(const std::string& cp);
dvec symbol_useful_offsets_ref(const std::string& cp);  // useful-part start of each symbol of a subframe (Ts)
double pss_offset_ref(const std::string& duplex, const std::string& cp);
// python k_to_bin(arange(n_sc), n_sc, nfft)
std::vector<int64_t> k_to_bin(int n_sc, int nfft);

// ---------------------------------------------------------------- CRC / bit helpers (36.212 5.1.1)
// python crc_bits(bits, name): name "24A", "24B", "16", "8"
Bits crc_bits(const int8_t* bits, size_t n, const std::string& name);
inline Bits crc_bits(const Bits& b, const std::string& name) { return crc_bits(b.data(), b.size(), name); }
uint64_t bits_to_int(const int8_t* b, size_t n);
Bits int_to_bits(uint64_t v, int n);

// ---------------------------------------------------------------- tail-biting convolutional code (5.1.3.1)
// python cc_encode(bits) -> (3, K)
Mat<int8_t> cc_encode(const Bits& c);
// python viterbi_tb(llr3, n_wrap=1): llr3 (3, K), LLR > 0 = bit 0
Bits viterbi_tb(const dmat& llr3, int n_wrap = 1);
// python subblock_perm(D): v[j] = y[perm[j]], -1 for <NULL>
std::vector<int64_t> subblock_perm(int64_t D);
std::vector<int64_t> cc_rate_match_index(int64_t D, int64_t E);
// python cc_rate_recover(llr, D) -> (3, D)
dmat cc_rate_recover(const double* llr, size_t E, int64_t D);
Bits cc_rate_match(const Mat<int8_t>& d3, int64_t E);

// ---------------------------------------------------------------- reference signals
cdvec crs_seq(int ns, int l, int pci, const std::string& cp);
std::vector<int> crs_symbols(int port, const std::string& cp);

// python CellTiming
struct CellTiming {
  double t_frame0 = 0;  // start of a radio frame (subframe 0), seconds of the capture's time base
  double clock = 1;     // actual / nominal sample-time ratio
  double cfo_hz = 0;    // residual carrier offset after the slice centre
  std::string duplex = "FDD", cp = "normal";
  int pci = 0;
  double carrier_hz = 0;
  std::vector<std::string> notes;
};

struct CarrierSlice {
  std::shared_ptr<const cfvec> y;
  double fs = 0;
  int nfft = 0;
};
// python slice_carrier(ch, carrier_hz, n_rb)
CarrierSlice slice_carrier(const Channelizer& ch, double carrier_hz, int n_rb);
// python _pss_fine: (refined start, normalised |correlation|) or nullopt
std::optional<std::pair<double, double>> pss_fine(const cfvec& y, double fs_s, int nfft, int nid2, double p,
                                                  int span = 6);
// python acquire(y, fs_s, nfft, cell, clock_prior)
CellTiming acquire(const cfvec& y, double fs_s, int nfft, const Cell& cell,
                   std::optional<double> clock_prior = std::nullopt);

// python Grid: Y[f, sf, l, k] of the complete subframes sfs (complex64), t[f, sf, l] (s), valid[f, sf].
class Grid {
 public:
  Grid(std::shared_ptr<const cfvec> y, double fs_s, int nfft, int n_rb, CellTiming tim,
       const std::vector<int>& sfs, double backoff_frac = 0.25, double f_shift = 0.0);

  cf* Yp(int fi, int sf, int l) { return Y_.data() + ((static_cast<size_t>(fi) * 10 + sf) * nsym + l) * n_sc; }
  const cf* Yp(int fi, int sf, int l) const {
    return Y_.data() + ((static_cast<size_t>(fi) * 10 + sf) * nsym + l) * n_sc;
  }
  double t(int fi, int sf, int l) const { return t_[(static_cast<size_t>(fi) * 10 + sf) * nsym + l]; }
  bool valid(int fi, int sf) const { return valid_[static_cast<size_t>(fi) * 10 + sf] != 0; }
  int n_frames() const { return nF; }

  double cp_cfo() const;
  void apply_cfo(double cfo_hz);
  // valid (fi, sf) pairs, frame-major, sf in the order given
  std::vector<std::pair<int, int>> subframes(const std::vector<int>& sf_list) const;
  // python crs_ls: (k, LS estimate) of a port's CRS in subframe symbol l
  void crs_ls(int fi, int sf, int port, int l, std::vector<int64_t>& k, cdvec& h);
  std::pair<double, double> estimate_cfo(const std::vector<int>& sfs = {0, 5}, const std::vector<int>& ports = {0, 1});
  std::pair<double, double> cfo_alias(const std::vector<int>& sfs = {0, 5}, const std::vector<int>& ports = {0, 1});
  double crs_snr_db(int fi, int sf, const std::vector<int>& ports = {0, 1});
  // python channel(fi, sf, port, smooth, time_avg): H[l, k] (nsym x n_sc, complex64)
  cfmat channel(int fi, int sf, int port, int smooth = 2, bool time_avg = true);

  std::shared_ptr<const cfvec> y;
  double fs = 0, frame_len = 0, f_shift = 0;
  int nfft = 0, n_rb = 0, n_sc = 0, nsym = 0, f0 = 0, nF = 0;
  std::string cp;
  CellTiming tim;

 private:
  const cdvec& crs_cached(int slot, int l);
  cfvec Y_;
  dvec t_;
  std::vector<uint8_t> valid_;
  dvec U_;
  std::map<std::pair<int, int>, cdvec> crs_cache_;
};

// python td_combine(r, H): soft symbols (complex128); arithmetic in the dtype of r / H (complex64 or complex128).
template <class R>
cdvec td_combine(const std::vector<std::complex<R>>& r, const std::vector<std::vector<std::complex<R>>>& H);
dvec qpsk_llr(const cdvec& z);

// python pbch_re(cp, pci): (l_sf, k72) in mapping order
std::vector<std::pair<int, int>> pbch_re(const std::string& cp, int pci);

struct Mib {
  int dl_bandwidth_n_rb = 0;  // 0 = None (reserved code)
  std::string phich_duration, phich_resource, spare_bits, mib_bits;
  int sfn_msb8 = 0, n_ports = 0, sfn = 0, frame_index = 0, frames_combined = 0, sfn_frame0 = 0;
  double coded_bit_agreement = 0;
  std::vector<std::pair<int, int>> frames_ok;  // (frame, sfn); sfn -1 = None (combined)
};
// python parse_mib + _try_bch_soft (fields of a CRC-valid BCH)
std::optional<Mib> try_bch_soft(const dmat& d3, int P);
// python decode_mib(grid, port_hyp)
std::optional<Mib> decode_mib(Grid& grid, const std::vector<int>& port_hyp = {1, 2, 4});

// python front_end(ch, cell, n_rb, timing, sfs)
Grid front_end(const Channelizer& ch, const Cell& cell, int n_rb = 6, const CellTiming* timing = nullptr,
               const std::vector<int>& sfs = {0, 5});
// python front_end_raw(x, fs, fc, cell, n_rb, timing, sfs)
Grid front_end_raw(std::shared_ptr<const cfvec> x, double fs, double fc, const Cell& cell, int n_rb,
                   const CellTiming& timing, const std::vector<int>& sfs = {0, 5});

}  // namespace si::rx::lte::pbch
