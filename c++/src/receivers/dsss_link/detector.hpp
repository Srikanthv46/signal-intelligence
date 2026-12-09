// Single-carrier PSK / DSSS data links from an energy box (python receivers/dsss_link/detector.py; research, PLAN I1,
// research/drone_transmitters/22_india_defence_drones.md).
//
//   analyse(ch, f0, f1, bursts) -> measurements + "class" ("psk_dsss" | null) + "why" when null
#pragma once

#include <utility>
#include <vector>

#include "core/dsp.hpp"
#include "core/types.hpp"

namespace si::rx::dsss_link {

Json analyse(const Channelizer& ch, double f0, double f1, const std::vector<std::pair<double, double>>& bursts);

}  // namespace si::rx::dsss_link
