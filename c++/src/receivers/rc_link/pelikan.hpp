// Pelikan RC (A7105, 250 kb/s; python receivers/rc_link/pelikan.py; bench 2026-12-19, bench/pelikan_2417).
#pragma once

#include <cstdint>
#include <optional>
#include <vector>

#include "core/types.hpp"

namespace si::rx::rc_link::pelikan {

constexpr double kRate = 250e3, kDev = 190e3;
constexpr uint32_t kIdCode = 0x06230623u;
constexpr int kIdMaxErr = 3;
constexpr double kF0 = 2400.000977e6, kStep = 0.5e6;
constexpr int kMaxLen = 15;
// python parse(raw): the fields when a known format's checksums all pass, else null
Json parse(const std::vector<uint8_t>& raw);
// python try_decode(y, ofs, f_hz=None): the dict (checksums passed) or null
Json try_decode(const cfvec& y, double ofs, std::optional<double> f_hz = std::nullopt);

}  // namespace si::rx::rc_link::pelikan
