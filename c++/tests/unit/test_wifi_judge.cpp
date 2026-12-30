// si::WifiJudge against python spectrum_intel.api.wifi_judge (tests/vectors/wifi_judge/gen_wifi_judge.py): sticky
// identity, counter evidence from an earlier beacon, the latest uptime, steady behaviour, the radio clue, ageing.
#include <doctest/doctest.h>

#include <fstream>
#include <string>

#include "spectrum_intel/spectrum_intel.hpp"

using si::Json;

namespace {
void same(const Json& a, const Json& b, const std::string& path) {
  CAPTURE(path);
  if (a.is_number() && b.is_number()) {
    CHECK(a.get<double>() == doctest::Approx(b.get<double>()).epsilon(1e-9));
    return;
  }
  REQUIRE(a.type() == b.type());
  if (a.is_object()) {
    REQUIRE(a.size() == b.size());
    auto ib = b.begin();
    for (auto ia = a.begin(); ia != a.end(); ++ia, ++ib) {
      CHECK(ia.key() == ib.key());  // same field order as python
      same(ia.value(), ib.value(), path + "." + ia.key());
    }
  } else if (a.is_array()) {
    REQUIRE(a.size() == b.size());
    for (size_t i = 0; i < a.size(); ++i) same(a[i], b[i], path + "[" + std::to_string(i) + "]");
  } else {
    CHECK(a == b);
  }
}
}  // namespace

TEST_CASE("WifiJudge == python over a block sequence") {
  std::ifstream f(std::string(SI_TESTVEC) + "/wifi_judge/wifi_judge_ref.json");
  REQUIRE(f.good());
  const Json r = Json::parse(f);
  si::WifiJudge j(r["max_age_s"].get<double>());
  for (size_t b = 0; b < r["inputs"].size(); ++b) {
    Json resp = r["inputs"][b];
    j.update(resp);
    same(resp["wifi_networks"], r["wifi_networks"][b], "block" + std::to_string(b));
  }
  same(j.networks(), r["final"], "final");
  CHECK(r["final"].size() == 1);  // the first scene aged out
}
