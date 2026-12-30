// Protocol tables of the rc_link detector (python detector.py: ELRS_LORA, ELRS_DOMAINS,
// FSK_CLASSES, _nominal_channel). Insertion order as the Python dicts.
#pragma once

#include <cmath>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "core/types.hpp"

namespace si::rx::rc_link::detail {

// ExpressLRS air-rate modes: name, band, sf, bw, cr_den, preamble, payload bytes, hop_every, interval_us
struct ElrsMode {
  const char* name;
  const char* band;
  int sf;
  double bw;
  int cr_den, preamble, payload, hop_every, interval_us;
};
inline const std::vector<ElrsMode>& elrs_lora() {
  static const std::vector<ElrsMode> t = {
      {"2g4_500hz", "2G4", 5, 812.5e3, 6, 12, 8, 4, 2000},      {"2g4_333hz_8ch", "2G4", 5, 812.5e3, 8, 12, 13, 4, 3003},
      {"2g4_250hz", "2G4", 6, 812.5e3, 8, 14, 8, 4, 4000},      {"2g4_150hz", "2G4", 7, 812.5e3, 8, 12, 8, 4, 6666},
      {"2g4_100hz_8ch", "2G4", 7, 812.5e3, 8, 12, 13, 4, 10000}, {"2g4_50hz", "2G4", 8, 812.5e3, 8, 12, 8, 2, 20000},
      {"900_200hz", "900", 6, 500e3, 7, 8, 8, 4, 5000},         {"900_100hz_8ch", "900", 6, 500e3, 8, 8, 13, 4, 10000},
      {"900_100hz", "900", 7, 500e3, 7, 8, 8, 4, 10000},        {"900_50hz", "900", 8, 500e3, 7, 10, 8, 4, 20000},
      {"900_25hz", "900", 9, 500e3, 7, 10, 8, 2, 40000},
      // dual-band 150 Hz (LR1121), 900 MHz side (bench 2026-12-08, testdata/live/LIVE_ELRS_DUAL150_915MHz)
      {"dual_150hz", "900", 6, 500e3, 8, 12, 8, 4, 6666},
      // its 2.4 GHz side: SX1280 / LR1121 long interleaving CR 4/6 (lora_phy::decode_li; bench 2026-12-08)
      {"dual_150hz_2g4", "2G4", 7, 812.5e3, 6, 12, 8, 4, 6666},
  };
  return t;
}

struct ElrsDomain {
  const char* name;
  double f0, f1;
  int n;
};
inline const std::vector<ElrsDomain>& elrs_domains() {
  static const std::vector<ElrsDomain> t = {
      {"ISM2G4", 2400.4e6, 2479.4e6, 80}, {"FCC915", 903.5e6, 926.9e6, 40}, {"AU915", 915.5e6, 926.9e6, 20},
      {"EU868", 863.275e6, 869.575e6, 13}, {"IN866", 865.375e6, 866.95e6, 4}, {"AU433", 433.42e6, 434.42e6, 3},
      {"EU433", 433.1e6, 434.45e6, 3},     {"US433", 433.25e6, 438.0e6, 8},   {"US433W", 423.5e6, 438.0e6, 20},
      {"TH920", 920.5e6, 924.7e6, 8},
  };
  return t;
}

struct NominalChannel {
  std::string domain;
  int64_t index;
  double f;
};
// python _nominal_channel(f_hz): nearest ELRS channel of any domain
inline std::optional<NominalChannel> nominal_channel(double f_hz) {
  std::optional<NominalChannel> best;
  for (const auto& d : elrs_domains()) {
    const double sp = (d.f1 - d.f0) / (d.n - 1);
    const int64_t i = py_round_int((f_hz - d.f0) / sp);
    if (0 <= i && i < d.n) {
      const double fn = d.f0 + static_cast<double>(i) * sp;
      if (!best || std::fabs(f_hz - fn) < std::fabs(f_hz - best->f)) best = NominalChannel{d.name, i, fn};
    }
  }
  return best;
}

// SX1280 FLRC 1.04 Mb/s sits inside the 1 Mb/s Bluetooth window (python FLRC_1M04)
inline constexpr double kFlrc1m04Lo = 1.02e6, kFlrc1m04Hi = 1.065e6;

// readable names of the radio-chip rate classes (python CHIP_CLASS_NAMES)
inline const char* chip_class_name(const std::string& label) {
  static const std::pair<const char*, const char*> t[] = {
      {"flrc_1m04_like", "Semtech FLRC-like link (1.04 Mb/s, SX1280-class)"},
      {"gfsk_800k_like", "800 kb/s GFSK link-like (SX1280-class)"},
      {"flrc_520k_like", "Semtech FLRC-like link (520 kb/s, SX1280-class)"},
      {"gfsk_400k_like", "400 kb/s GFSK link-like (SX1280-class)"},
      {"flrc_325k_like", "Semtech FLRC-like link (325 kb/s, SX1280-class)"},
      {"gfsk_250k_like", "250 kb/s FSK link-like (nRF24 / XN297, CC2500, A7105, SX1280-class)"},
      {"gfsk_125k_like", "125 kb/s GFSK link-like (SX1280 / CC2500-class)"},
      {"fsk_100k_like", "100 kb/s FSK link-like (FrSky D16 LBT / CC2500-class)"},
      // rate only (python): WFLY2 / Kyosho / Joysway share the 500 kb/s A7105 PHY, so the class names the chip
      {"afhds2a_like", "500 kb/s FSK link-like (A7105-class: FlySky AFHDS, WFLY2, Kyosho, Joysway)"},
  };
  for (const auto& [k, v] : t)
    if (label == k) return v;
  return nullptr;
}

// GFSK families: label, symbol-rate range, deviation range, protocol nominal rate (0 = None)
struct FskClass {
  const char* label;
  double r0, r1, d0, d1, nominal;
};
inline const std::vector<FskClass>& fsk_classes() {
  static const std::vector<FskClass> t = {
      {"elrs_flrc_like", 560e3, 740e3, 90e3, 260e3, 650e3},    {"flrc_1m3_like", 1.2e6, 1.4e6, 150e3, 450e3, 1.3e6},
      // radio-chip rate classes (2026-12-16, bench/fsk_rate_table; python FSK_CLASSES): first match wins
      {"flrc_1m04_like", 1.02e6, 1.065e6, 150e3, 350e3, 1.04e6}, {"gfsk_800k_like", 770e3, 830e3, 100e3, 450e3, 800e3},
      {"flrc_520k_like", 510e3, 535e3, 80e3, 160e3, 520e3},    {"gfsk_400k_like", 385e3, 415e3, 60e3, 250e3, 400e3},
      {"flrc_325k_like", 315e3, 335e3, 50e3, 100e3, 325e3},    {"gfsk_250k_like", 240e3, 270e3, 35e3, 260e3, 0.0},  // A7105 250k h up to ~2
      {"gfsk_125k_like", 120e3, 135e3, 20e3, 80e3, 0.0},       {"fsk_100k_like", 95e3, 105e3, 40e3, 90e3, 100e3},
      {"elrs_gfsk_like", 250e3, 350e3, 60e3, 140e3, 300e3},
      {"afhds2a_like", 420e3, 580e3, 80e3, 260e3, 500e3},      {"crossfire_fsk_like", 78e3, 92e3, 30e3, 55e3, 85.1e3},
      {"frsky_d16_like", 62e3, 80e3, 40e3, 75e3, 70.0e3},      {"sik_like", 40e3, 260e3, 15e3, 160e3, 0.0},
  };
  return t;
}

}  // namespace si::rx::rc_link::detail
