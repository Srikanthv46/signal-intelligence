// Semtech FLRC links at 1.3 Mb/s (SX1280 / SX1281-class radios; python: receivers/rc_link/flrc.py): 1.3 Mb/s slicing
// behind a 0xAA preamble, and the joint CRC-32 (0xF4ACFB13) check of the packets of one node (same first 32 bits),
// which finds the CRC span and the node's seeds (a link may use several) from the packets alone; nodes whose sync
// words differ in <= 2 bits are the two ends of one link (bench 2026-12-15, bench/flrc_1m3).
#pragma once

#include <cstdint>
#include <optional>
#include <vector>

#include "core/model.hpp"
#include "core/types.hpp"
#include "receivers/rc_link/esb.hpp"

namespace si::rx::rc_link::flrc {

constexpr double kRate = 1.3e6;          // bit/s (FLRC_BR_1_300_BW_1_2)
constexpr double kHalfBw = 1.0e6;        // slice half-width
constexpr double kOutFs = 13e6;          // 10 samples per bit
constexpr int kMinPreamble = 16;         // alternating bits
constexpr int kPreambleStart = 128;      // ... starting within the first 128 bits of the burst
constexpr int kSyncBits = 32;            // packets of one node share their first 32 bits after the preamble
constexpr uint32_t kCrcPoly = 0xF4ACFB13u;
constexpr int kMinSpan = 48;
constexpr int kMinAfter = kMinSpan + 32 + 16;
constexpr int kMinVerified = 2;          // distinct packets sharing one (E, K)
constexpr int kLinkSyncBits = 2;
constexpr double kBandLo = 2370e6, kBandHi = 2520e6;
constexpr double kRateLo = 1.2e6, kRateHi = 1.4e6;
constexpr double kUsLo = 80.0, kUsHi = 2000.0;
constexpr double kBwLo = 0.6e6, kBwHi = 3.0e6;
constexpr double kMarginUs = 50.0;
constexpr double kNoiseWinUs = 2000.0;   // dwell re-cut: noise from +-2 ms outside the box
constexpr double kDwellSnr = 4.0;        // ... runs above 6 dB over the noise
inline const char* const kProtocol = "Semtech FLRC 1.3 Mb/s";
inline const char* const kCrcName = "CRC-32 0xF4ACFB13 (Semtech FLRC)";

// python slice_packet(y, ofs): esb::slice_packet at 1.3 Mb/s, the preamble's last bit dropped
std::optional<esb::Packet> slice_packet(const cf* y, size_t n, double ofs);

// python verify_links(frames, starts_us, f_carriers): one decoded dict per frame (with the link summary)
std::vector<Json> verify_links(const std::vector<std::vector<uint8_t>>& frames, const std::vector<double>& starts_us,
                               const std::vector<double>& f_carriers);

}  // namespace si::rx::rc_link::flrc
