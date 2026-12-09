// GSM uplink normal bursts (python: receivers/gsm/uplink.py; bench 2026-12-08, testdata/live/LIVE_ELRS_DUAL150_915MHz):
// coherent correlation with the 8 GMSK-modulated training sequences (TS 45.002 set 1) over a carrier-offset grid.
// Signals are channel-centred at kOfs (4 samples per symbol). Depends on core/ only.
#pragma once

#include <array>
#include <optional>
#include <tuple>
#include <vector>

#include "core/types.hpp"
#include "receivers/gsm/sch.hpp"

namespace si::rx::gsm::uplink {

extern const std::array<std::array<uint8_t, 26>, 8> kTsc;
constexpr double kTdmaFrameS = 120e-3 / 26;      // 4.615 ms
constexpr double kBurstS = 156.25 / kRsym;       // 577 us
constexpr double kCorrMin = 0.80;
constexpr double kMarginMin = 0.06;
constexpr double kCfoStep = 1.5e3;

// (ARFCN, carrier Hz, paired downlink Hz) of the uplink channel nearest f_hz (P/E-GSM 900, DCS 1800)
std::optional<std::tuple<int, double, double>> ul_arfcn(double f_hz);
// GMSK baseband of a bit run (BT 0.3, h 0.5), unit amplitude
cdvec gmsk(const std::vector<uint8_t>& bits, int sps = kSps, double bt = 0.3);

struct Match {
  int tsc = 0;
  double corr = 0, runner_up = 0, t_s = 0, cfo_hz = 0;
};
// python tsc_match(y, ofs, t_center_s, span_s, cfo_max_hz)
std::optional<Match> tsc_match(const cfvec& y, double ofs, double t_center_s, double span_s, double cfo_max_hz);
inline bool burst_passes(const std::optional<Match>& m) {
  return m && m->corr >= kCorrMin && m->corr - m->runner_up >= kMarginMin;
}

}  // namespace si::rx::gsm::uplink
