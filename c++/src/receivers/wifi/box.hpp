// Box mode (python receivers/wifi/box.py): the Wi-Fi receivers on one detection box instead of a block.
//
// A box is the IQ of one detection, mixed to baseband and band-limited by the caller (a detector plus extractor). It
// is short and holds no noise-only stretch, so the block front end has nothing to work with; the receivers use the
// box's span and the channels / clocks of the block flow:
//   standard 20 MHz channels       ofdm::channel_plan, the channels the box covers (subcarriers past its cutoff erased)
//   off the grid                   the block's off-grid test (3.2 us CP correlation) on the box, then the blind 1 MHz
//                                  centres the box covers, nearest first, stopping at the first that decodes
//   another clock (5 / 10 MHz ...) scaled::scan_bands on the box span (numerology of the box, box flag)
//   802.11b DSSS                   the 2.4 GHz channels whose centre lies in the box
// The input y is the box with n_pad zeros at both ends (the pipeline's padding: the quiet air a block has after a
// PPDU); packets come back in box samples.
#pragma once

#include <utility>
#include <vector>

#include "core/types.hpp"
#include "receivers/wifi/ofdm_rx.hpp"
#include "receivers/wifi/ofdm_scaled.hpp"

namespace si::rx::wifi::box {

inline constexpr double kPadS = 40e-6;           // python PAD_S
inline constexpr double kMinStandardSpanHz = 12e6;
inline constexpr double kUsableMarginHz = 0.4e6;  // ofdm_rx's guard inside usable_half_hz
inline constexpr double kMinOverlap = 0.5;

std::vector<ofdm::Channel> box_ofdm_channels(double fc, double fs, double lo, double hi);
std::vector<ofdm::Channel> box_offgrid_channels(const cfvec& y, double fs, double fc, double lo, double hi,
                                                int64_t n_pad, const std::vector<double>& tried);
struct OfdmBox {
  std::vector<ofdm::Packet> packets;
  size_t n_rejects = 0;
};
OfdmBox box_ofdm(const cfvec& y, double fs, double fc, double lo, double hi, int64_t n_pad);
std::vector<scaled::Link> box_scaled(const cfvec& y, double fs, double fc, double lo, double hi, int64_t n_pad);
std::vector<std::pair<int, double>> box_dsss_channels(double lo, double hi,
                                                      const std::vector<std::pair<int, double>>& table);

}  // namespace si::rx::wifi::box
