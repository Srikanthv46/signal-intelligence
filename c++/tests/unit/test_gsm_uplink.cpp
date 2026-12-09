// GSM uplink normal bursts (receivers/gsm/uplink; bench 2026-12-08) vs python on tests/vectors/gsm_uplink
// (gen_gsm_uplink.py): GMSK references, the uplink ARFCN plan, training-sequence matches.
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>

#include "receivers/gsm/uplink.hpp"

using namespace si;
namespace UL = si::rx::gsm::uplink;

namespace {
const Json& ref() {
  static const Json j = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/gsm_uplink/cases.json");
    REQUIRE_MESSAGE(f.good(), "missing tests/vectors/gsm_uplink/cases.json (run gen_gsm_uplink.py)");
    return Json::parse(f);
  }();
  return j;
}
}  // namespace

TEST_CASE("gsm uplink: GMSK reference and ARFCN plan == python") {
  for (const auto& c : ref()["gmsk"]) {
    const cdvec g = UL::gmsk(c["bits"].get<std::vector<uint8_t>>());
    REQUIRE(g.size() == c["re"].size());
    double err = 0;
    for (size_t i = 0; i < g.size(); ++i)
      err = std::max(err, std::abs(g[i] - cd(c["re"][i].get<double>(), c["im"][i].get<double>())));
    CHECK(err < 1e-9);
  }
  for (const auto& c : ref()["arfcn"]) {
    const auto r = UL::ul_arfcn(c["f"].get<double>());
    if (c["out"].is_null()) {
      CHECK(!r);
      continue;
    }
    REQUIRE(r);
    CHECK(std::get<0>(*r) == c["out"][0].get<int>());
    CHECK(std::get<1>(*r) == doctest::Approx(c["out"][1].get<double>()));
    CHECK(std::get<2>(*r) == doctest::Approx(c["out"][2].get<double>()));
  }
}

TEST_CASE("gsm uplink: training-sequence match == python") {
  for (const auto& c : ref()["match"]) {
    cfvec y;
    for (size_t i = 0; i < c["re"].size(); ++i) y.emplace_back(c["re"][i].get<float>(), c["im"][i].get<float>());
    const auto m = UL::tsc_match(y, rx::gsm::kOfs, c["t"], c["span"], c["cfo"]);
    REQUIRE(m);
    CHECK(UL::burst_passes(m) == c["passes"].get<bool>());
    CHECK(m->corr == doctest::Approx(c["out"]["corr"].get<double>()).epsilon(1e-6));
    if (c["passes"].get<bool>()) {   // noise: near-tied TSCs, only the verdict must match
      CHECK(m->tsc == c["out"]["tsc"].get<int>());
      CHECK(m->runner_up == doctest::Approx(c["out"]["runner_up"].get<double>()).epsilon(1e-6));
      CHECK(m->t_s == doctest::Approx(c["out"]["t_s"].get<double>()).epsilon(1e-9));
      CHECK(m->cfo_hz == c["out"]["cfo_hz"].get<double>());
    }
  }
}
