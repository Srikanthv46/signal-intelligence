// Catch-all for unknown FSK links (rc_link, 2026-12-19) vs python (tests/vectors/fsk_catchall/gen_fsk_catchall.py):
// synthetic Height / WFLY2 bind / Kyosho Hype bind links with no decoder -> rc_fhss labels, the readable name with the
// published A7105 ID code ("sync word <...>-like"), packet interval, protocol candidates and the blind frame summary.
#include <doctest/doctest.h>

#include <fstream>
#include <string>

#include "decode/emission_adapter.hpp"
#include "decode/registry.hpp"
#include "receivers/rc_link/detector.hpp"

using namespace si;

TEST_CASE("fsk catch-all: unknown A7105 links named by rate class + ID code == python") {
  std::ifstream jf(std::string(SI_TESTVEC) + "/fsk_catchall/cases.json");
  REQUIRE(jf);
  const Json ref = Json::parse(jf);
  const PluginList pl = plugins({"rc_link"});
  const EmissionReceiver* rc = nullptr;
  for (const auto& p : pl)
    if (p->name() == "rc_link") rc = dynamic_cast<const EmissionReceiver*>(p.get());
  REQUIRE(rc);
  for (const auto& c : ref["cases"]) {
    const std::string name = c["name"].get<std::string>();
    CAPTURE(name);
    std::ifstream f(std::string(SI_TESTVEC) + "/fsk_catchall/" + name + ".cf32", std::ios::binary | std::ios::ate);
    REQUIRE(f);
    const size_t n = static_cast<size_t>(f.tellg()) / sizeof(cf);
    cfvec x(n);
    f.seekg(0);
    f.read(reinterpret_cast<char*>(x.data()), static_cast<std::streamsize>(n * sizeof(cf)));
    Json labels = Json::array();
    std::vector<Emission> em;
    for (const auto& e : rx::rc_link::detect(x, ref["fs"], ref["fc"]))
      if (e.family == "rc_fhss") labels.push_back(e.label), em.push_back(e);
    CHECK(labels.dump() == c["labels"].dump());
    CHECK(rc->pretty(c["top"].get<std::string>(), em) == c["pretty"].get<std::string>());
    const auto r = rc->summarise(em, nullptr);
    for (const auto& [k, v] : c["fields"].items()) {
      CAPTURE(k);
      CHECK((r.fields.contains(k) ? r.fields[k] : Json()).dump() == v.dump());
    }
  }
}
