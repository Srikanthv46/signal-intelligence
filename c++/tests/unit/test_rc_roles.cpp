// Control vs telemetry for the RC decoders (PLAN CT5 / CT6; research/drone_transmitters/23_control_vs_telemetry.md
// Parts C-D) vs python on tests/vectors/rc_roles (gen_rc_roles.py): one burst per case through each decoder.
#include <doctest/doctest.h>

#include <fstream>
#include <string>

#include "receivers/rc_link/afhds2a.hpp"
#include "receivers/rc_link/cc2500.hpp"
#include "receivers/rc_link/hitec.hpp"
#include "receivers/rc_link/hott.hpp"
#include "receivers/rc_link/hubsan.hpp"
#include "receivers/rc_link/mlrs.hpp"
#include "receivers/rc_link/radiolink.hpp"
#include "receivers/rc_link/xn297.hpp"

using namespace si;
namespace R = si::rx::rc_link;

namespace {
const Json& ref() {
  static const Json j = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/rc_roles/cases.json");
    REQUIRE_MESSAGE(f.good(), "missing tests/vectors/rc_roles/cases.json (run gen_rc_roles.py)");
    return Json::parse(f);
  }();
  return j;
}
}  // namespace

TEST_CASE("rc roles: control / telemetry of each RC decoder == python") {
  std::ifstream f(std::string(SI_TESTVEC) + "/rc_roles/bursts.cf32", std::ios::binary | std::ios::ate);
  REQUIRE(f.good());
  const size_t n = static_cast<size_t>(f.tellg()) / sizeof(cf);
  f.seekg(0);
  cfvec x(n);
  f.read(reinterpret_cast<char*>(x.data()), static_cast<std::streamsize>(n * sizeof(cf)));
  for (const auto& c : ref()["cases"]) {
    const size_t o = c["offset"].get<size_t>(), m = c["n"].get<size_t>();
    const cfvec y(x.begin() + static_cast<long>(o), x.begin() + static_cast<long>(o + m));
    const double ofs = c["ofs"].get<double>(), rate = c["rate"].get<double>();
    const std::string k = c["kind"].get<std::string>();
    Json got;
    if (k == "frsky") got = R::cc2500::try_identify(y, ofs, rate);
    else if (k == "hott") got = R::hott::try_decode(y, ofs);
    else if (k == "hitec") got = R::hitec::hitec_try_decode(y, ofs);
    else if (k == "radiolink") got = R::radiolink::try_decode(y, ofs);
    else if (k == "afhds2a") got = R::afhds2a::try_identify(y, ofs);
    else if (k == "hubsan") got = R::hubsan::try_decode(y, ofs);
    else if (k == "xn297") got = R::xn297::try_decode(y, ofs);
    INFO(k << " " << got.dump());
    // demod diagnostics may differ on a near-tie timing phase (float32 slicer); every decoded field must match
    Json want = c["out"];
    for (const char* key : {"id_bit_errors", "fec_corrections"})
      if (got.is_object()) got.erase(key), want.erase(key);
    CHECK(got == want);
  }
  for (const auto& c : ref()["mlrs"]) {
    const std::string h = c["hex"].get<std::string>();
    std::vector<uint8_t> b;
    for (size_t i = 0; i + 1 < h.size(); i += 2) b.push_back(static_cast<uint8_t>(std::stoi(h.substr(i, 2), nullptr, 16)));
    CHECK(R::mlrs::parse(b) == c["out"]);
  }
}
