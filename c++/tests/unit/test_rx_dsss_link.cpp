// receivers/dsss_link against python receivers.dsss_link.analyse (tests/vectors/dsss_link/gen_dsss_link.py;
// research, PLAN I1): class, why, chip rate, modulation, carrier and every rounded measurement.
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>
#include <string>

#include "core/dsp.hpp"
#include "receivers/dsss_link/detector.hpp"

using namespace si;

namespace {

Json ref() {
  std::ifstream f(std::string(SI_TESTVEC) + "/dsss_link/ref.json");
  REQUIRE(f.good());
  return Json::parse(f);
}

cfvec load(const std::string& name) {
  std::ifstream f(std::string(SI_TESTVEC) + "/dsss_link/" + name, std::ios::binary | std::ios::ate);
  REQUIRE(f.good());
  cfvec v(static_cast<size_t>(f.tellg()) / sizeof(cf));
  f.seekg(0);
  f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(cf)));
  return v;
}

}  // namespace

TEST_CASE("dsss_link: analyse == python (PSK / DSSS detected, MSK / OFDM refused)") {
  const Json R = ref();
  const double fs = R["fs"], fc = R["fc"];
  for (const auto& c : R["cases"]) {
    CAPTURE(c["name"].get<std::string>());
    const Channelizer ch(load(c["file"]), fs, fc);
    std::vector<std::pair<double, double>> bursts;
    for (const auto& b : c["bursts"]) bursts.emplace_back(b[0].get<double>(), b[1].get<double>());
    const Json got = rx::dsss_link::analyse(ch, c["f0"], c["f1"], bursts);
    const Json& want = c["out"];
    CHECK(got["class"] == want["class"]);
    if (want.contains("why")) CHECK(got.value("why", std::string()) == want["why"].get<std::string>());
    for (auto it = want.begin(); it != want.end(); ++it) {
      CAPTURE(it.key());
      REQUIRE(got.contains(it.key()));
      if (it.value().is_number_float()) {
        // rounded python floats: equal, or one rounding step apart (float32 slice vs scipy)
        CHECK(std::fabs(got[it.key()].get<double>() - it.value().get<double>()) <=
              1e-9 + (it.key() == "chip_rate_mcps" || it.key() == "carrier_mhz" ? 1e-4 : 0.1));
      } else {
        CHECK(got[it.key()] == it.value());
      }
    }
  }
}
