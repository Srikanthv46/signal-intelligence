// Wi-Fi drone vs regular Wi-Fi: the clues of one BSS in one block and the verdict ladder
// (python receivers/wifi/clues.py; see there for the method and the testdata measurements, PLAN W9).
#pragma once

#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "core/types.hpp"

namespace si::rx::wifi::clues {

constexpr double kUptimeRecentS = 3600.0;      // AP powered on less than this: weak support
constexpr double kUptimeLongS = 6 * 3600.0;    // AP up at least this: strong counter
constexpr double kWeakStep = 0.05;
constexpr double kRadioConf = 0.6;
constexpr double kLikeMin = 0.5;

// the infrastructure maker a vendor name belongs to (access points, routers, fixed wireless), or nullopt
std::optional<std::string> infra_maker(const Json& name);
// BSSIDs that share a radio with another BSSID of a different SSID (equal but for the first octet)
std::set<std::string> multi_ssid(const std::vector<std::pair<std::string, Json>>& beacon_ssids);
// python clues.assess(row, drone, beh, behaviour_match, radio, multi): {role, confidence, basis, clues}.
// clock_mhz: the 802.11 clock of the PHY that decoded the frames (0 = standard Wi-Fi decoder, no radio clue)
Json assess(const Json& row, const std::vector<Json>& drone, const Json& beh, bool behaviour_match, double clock_mhz,
            bool multi);

}  // namespace si::rx::wifi::clues
