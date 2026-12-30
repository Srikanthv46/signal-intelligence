// FlySky AFHDS 2A (A7105) passive identification (python receivers/rc_link/afhds2a.py; research, synthetic only,
// PLAN R7).
#pragma once

#include <cstdint>
#include <optional>
#include <vector>

#include "core/types.hpp"

namespace si::rx::rc_link::afhds2a {

constexpr double kRate = 500e3, kDev = 186e3;
constexpr uint32_t kIdCode = 0x5475C52Au;   // python ID_CODE
constexpr int kPayload = 38;
uint16_t crc16(const uint8_t* p, size_t n, unsigned poly, unsigned init);
// python afhds1_hops(id3): the 16 AFHDS 1 hop channels of TX ID byte 0 (as sent)
std::vector<int> afhds1_hops(unsigned id3);
constexpr double kA7105F0 = 2400.000977e6, kA7105Step = 0.5e6;
// python try_identify(y, ofs, rate=RATE, f_hz=None): the dict or null (AFHDS 1 first, then AFHDS 2A)
Json try_identify(const cfvec& y, double ofs, double rate = kRate, std::optional<double> f_hz = std::nullopt);

// low SNR (python try_identify_soft, bench/lowsnr 2026-12-23): the last 16 preamble bits + the ID code by normalised
// correlation of the bit-integrated, clipped discriminator, then soft (maximum-likelihood) Hamming (7,4) decoding on
// the verified convention, CRC-16 checked; an ID-code-only result needs kSoftIdOnlyNcorr
constexpr double kSoftMinNcorr = 0.62, kSoftIdOnlyNcorr = 0.80, kSoftClip = 0.5, kSoftHalfBw = 300e3;
constexpr int kSoftPreBits = 16;
Json try_identify_soft(const cfvec& y, double ofs, double rate = kRate);

}  // namespace si::rx::rc_link::afhds2a
