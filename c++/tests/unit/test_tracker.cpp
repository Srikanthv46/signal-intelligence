// si::EmitterTracker against python spectrum_intel.api.tracker (tests/vectors/tracker/gen_tracker.py): identity
// across channels, MAC lists, ppm and wrapped-CFO fingerprints, two radios on one channel, ageing, artifacts.
#include <doctest/doctest.h>

#include <fstream>
#include <string>

#include "spectrum_intel/spectrum_intel.hpp"

using si::Json;

namespace {
// numbers compared with a relative tolerance (python vs C++ floating point), everything else exactly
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

TEST_CASE("EmitterTracker == python over a block sequence") {
  std::ifstream f(std::string(SI_TESTVEC) + "/tracker/tracker_ref.json");
  REQUIRE(f.good());
  const Json r = Json::parse(f);
  si::EmitterTracker tr(r["max_age_s"].get<double>());
  for (size_t b = 0; b < r["inputs"].size(); ++b) {
    Json resp = r["inputs"][b];
    tr.update(resp);
    same(resp["tracks"], r["tracks"][b], "block" + std::to_string(b));
  }
  same(tr.tracks(), r["final"], "final");
  // the second radio on the drone channel is its own track (fingerprint -2.4 vs +1.2 ppm)
  CHECK(r["final"].size() == 9);
}
