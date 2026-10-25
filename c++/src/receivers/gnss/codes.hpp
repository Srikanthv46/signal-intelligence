// Ranging codes of the other GNSS systems (research; python: receivers/gnss/codes.py): NavIC L5 SPS, BeiDou B1I,
// GLONASS L1OF. GPS C/A is ca_code() in acquire.hpp.
#pragma once

#include <cstdint>
#include <map>
#include <set>
#include <vector>

namespace si::rx::gnss {

constexpr double kFNavicL5 = 1176.45e6, kFB1I = 1561.098e6, kFGloL1 = 1602e6, kGloStep = 0.5625e6;
constexpr int kB1IChips = 2046, kGloChips = 511;
constexpr double kB1IRate = 2.046e6, kGloRate = 0.511e6;

const std::map<int, const char*>& navic_l5_g2();   // PRN -> initial G2 state (first character = stage 10)
const std::set<int>& b1i_geo();                     // GEO PRNs (D2 navigation message, no NH code)
const std::map<int, std::vector<int>>& b1i_taps();  // PRN -> G2 stages of the phase assignment

std::vector<uint8_t> navic_l5_code(int prn);
std::vector<uint8_t> b1i_code(int prn);
std::vector<uint8_t> glonass_code();

}  // namespace si::rx::gnss
