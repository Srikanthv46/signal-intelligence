// TBS Crossfire 150 Hz FSK air packets (python receivers/rc_link/crossfire.py; research, synthetic only, PLAN R9).
#pragma once

#include <string>
#include <tuple>

#include "core/types.hpp"

namespace si::rx::rc_link::crossfire {

constexpr double kRate = 85.1e3, kDev = 42.48e3;
// python grid_channel(f_hz): {band, channel, link} or null
Json grid_channel(double f_hz, double tol_hz = 20e3);
// control vs telemetry (research 23 Part B §1): python length_cue(y, ofs, ph, pos) -> {bytes, tail_to_head_power} or
// null; packet_role(ch, lc) -> (role, certainty, basis)
Json length_cue(const cfvec& y, double ofs, double ph, int64_t pos);
std::tuple<std::string, std::string, std::string> packet_role(const Json& ch, const Json& lc);
// python try_decode(y, ofs, f_hz): the dict or null
Json try_decode(const cfvec& y, double ofs, double f_hz);

}  // namespace si::rx::rc_link::crossfire
