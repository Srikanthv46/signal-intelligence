// Radio-chip FSK rate classes (2026-12-16, bench/fsk_rate_table) == python tests/test_fsk_rate_classes.py:
// each data-sheet rate (as measured) maps to the same class and readable name.
#include <doctest/doctest.h>

#include <algorithm>
#include <string>

#include "receivers/rc_link/fsk.hpp"
#include "receivers/rc_link/tables.hpp"

using namespace si::rx::rc_link;

namespace {
detail::FskMeas meas(double R, double dev, double fc = 2.44e9) {
  detail::FskMeas r;
  r.has_rate = r.has_dev = true;
  r.sym_rate = R;
  r.dev_hz = dev;
  r.sym_conc = 0.9;
  r.snr_db = 20.0;
  r.const_env = true;
  r.t1_us = std::max(200.0, 120.0 / R * 1e6);
  r.bw99 = 2 * (dev + R / 2);
  r.fsk_center = fc;
  return r;
}
}  // namespace

TEST_CASE("rc_link: radio-chip FSK rate classes == python") {
  struct C { double R, dev; const char* label; };
  const C cases[] = {
      {1.300e6, 242e3, "flrc_1m3_like"},  {1.040e6, 183e3, "flrc_1m04_like"}, {1.000e6, 200e3, "bluetooth_like"},
      {0.800e6, 142e3, "gfsk_800k_like"}, {0.800e6, 339e3, "gfsk_800k_like"}, {0.650e6, 117e3, "elrs_flrc_like"},
      {0.520e6, 108e3, "flrc_520k_like"}, {0.500e6, 103e3, "afhds2a_like"},   {0.500e6, 159e3, "afhds2a_like"},
      {0.400e6, 83e3, "gfsk_400k_like"},  {0.400e6, 166e3, "gfsk_400k_like"}, {0.325e6, 68e3, "flrc_325k_like"},
      {0.300e6, 82e3, "elrs_gfsk_like"},  {0.260e6, 55e3, "gfsk_250k_like"},  {0.250e6, 139e3, "gfsk_250k_like"},
      {0.250e6, 53e3, "gfsk_250k_like"},  {0.125e6, 27e3, "gfsk_125k_like"},  {0.1281e6, 33e3, "gfsk_125k_like"},
      {0.100e6, 62e3, "fsk_100k_like"},   {0.070e6, 51e3, "frsky_d16_like"},
  };
  for (const auto& c : cases) {
    CAPTURE(c.R);
    const auto l = detail::fsk_classify(meas(c.R, c.dev), 2.44e9);
    REQUIRE(l.label);
    CHECK(*l.label == c.label);
    CHECK(l.conf < 0.95);
  }
  CHECK(*detail::fsk_classify(meas(0.25e6, 139e3, 915e6), 915e6).label != "gfsk_250k_like");
  CHECK(std::string(detail::chip_class_name("gfsk_250k_like")).rfind("250 kb/s FSK link-like", 0) == 0);
  CHECK(detail::chip_class_name("elrs_gfsk_like") == nullptr);
}
