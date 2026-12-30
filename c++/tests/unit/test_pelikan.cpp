// Pelikan RC (rc_link pelikan; bench 2026-12-19) vs python (tests/vectors/pelikan/gen_pelikan.py): parse() of the live
// and built packets, detect's emissions on a synthetic capture, the plugin fields and the model block.
#include <doctest/doctest.h>

#include <fstream>
#include <string>

#include "decode/emission_adapter.hpp"
#include "decode/registry.hpp"
#include "receivers/rc_link/detector.hpp"
#include "receivers/rc_link/pelikan.hpp"

using namespace si;

TEST_CASE("pelikan: parse, rc_link pipeline, fields == python") {
  std::ifstream jf(std::string(SI_TESTVEC) + "/pelikan/cases.json");
  REQUIRE(jf);
  const Json ref = Json::parse(jf);
  for (const auto& c : ref["parse"]) {
    const std::string h = c[0].get<std::string>();
    std::vector<uint8_t> raw(h.size() / 2);
    for (size_t i = 0; i < raw.size(); ++i) raw[i] = static_cast<uint8_t>(std::stoul(h.substr(2 * i, 2), nullptr, 16));
    CAPTURE(h);
    CHECK(rx::rc_link::pelikan::parse(raw).dump() == c[1].dump());
  }
  std::ifstream f(std::string(SI_TESTVEC) + "/pelikan/capture.cf32", std::ios::binary | std::ios::ate);
  REQUIRE(f);
  const size_t n = static_cast<size_t>(f.tellg()) / sizeof(cf);
  cfvec x(n);
  f.seekg(0);
  f.read(reinterpret_cast<char*>(x.data()), static_cast<std::streamsize>(n * sizeof(cf)));
  Json labels = Json::array(), got = Json::array(), rates = Json::array();
  std::vector<Emission> em;
  for (const auto& e : rx::rc_link::detect(x, ref["fs"], ref["fc"]))
    if (e.label == "pelikan") {
      labels.push_back(e.label), got.push_back(e.decoded), rates.push_back(e.features["symbol_rate"]);
      em.push_back(e);
    }
  CHECK(labels.dump() == ref["labels"].dump());
  CHECK(got.dump() == ref["decoded"].dump());
  CHECK(rates.dump() == ref["symbol_rates"].dump());
  const PluginList pl = plugins({"rc_link"});
  const EmissionReceiver* rc = nullptr;
  for (const auto& p : pl)
    if (p->name() == "rc_link") rc = dynamic_cast<const EmissionReceiver*>(p.get());
  REQUIRE(rc);
  const auto r = rc->summarise(em, nullptr);
  for (const auto& [k, v] : ref["fields"].items()) {
    CAPTURE(k);
    CHECK(r.fields[k].dump() == v.dump());
  }
}
