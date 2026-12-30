// Drone Wi-Fi links among the 802.11 traffic of one signal (python receivers/wifi/field.py; research, PLAN W1).
#pragma once

#include <vector>

#include "core/types.hpp"

namespace si::rx::wifi::field {

// frames: python field.py frames {t0, t1, dur_us, bytes (or null), ta (or null), macs [], ctrl, video}
// -> one profile per BSS (AP, clients, airtime / PPDUs / bytes per direction, drone_link verdict), heaviest first
// clock_mhz: the 802.11 clock of the decoding PHY (wifi_ofdm_scaled: 5 / 10 MHz), a radio clue (clues.hpp); 0 = none
Json links(const std::vector<Json>& frames, double block_s, double clock_mhz = 0);

}  // namespace si::rx::wifi::field
