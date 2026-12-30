// Identity tokens (schema 1.8.0) against python spectrum_intel.api.identity.derive / tracker.identity_tokens on the
// shared vectors tests/vectors/identity.json (python/tests/test_identity.py runs the same file).
#include <doctest/doctest.h>

#include <fstream>
#include <string>

#include "api/identity.hpp"
#include "spectrum_intel/spectrum_intel.hpp"

using si::Json;

TEST_CASE("identity: derive + identity_tokens match the python vectors") {
  std::ifstream in(std::string(SI_TESTVEC) + "/identity.json");
  REQUIRE(in.good());
  const Json vecs = Json::parse(in);
  REQUIRE(vecs.size() >= 8);
  for (const auto& v : vecs) {
    CAPTURE(v["name"].get<std::string>());
    const std::string dec = v.contains("decoder") && v["decoder"].is_string() ? v["decoder"].get<std::string>() : "";
    const Json ids = si::api::derive_identity(v["fields"], dec);
    CHECK(ids.dump() == v["identifiers"].dump());
    Json all = v.contains("plain") ? v["plain"] : Json::object();
    for (const auto& [k, x] : ids.items()) all[k] = x;
    const Json sig = {{"technology", v.value("technology", "x")}, {"identifiers", all}};
    CHECK(si::identity_tokens_json(sig).dump() == v["tokens"].dump());
  }
}

TEST_CASE("identity: DroneID serial and Remote ID UAS ID are never tokens") {
  const Json sig = {{"technology", "dji_droneid"}, {"identifiers", {{"serial", "F6CDC2448003K673"}, {"uas_id", "X"}}}};
  CHECK(si::identity_tokens(sig).empty());
  const Json f = {{"uas_id", "X"},
                  {"bursts", Json::array({{{"decoded", {{"crc_ok", true}, {"adv_addr", "00:11:22:33:44:55"},
                                                        {"tx_addr_random", false},
                                                        {"ad", {{"remote_id", {{"uas_id", "X"}}}}}}}}})}};
  const Json ids = si::api::derive_identity(f, "rc_link");
  CHECK(ids.dump() == R"({"identity_excluded":["*"]})");
  CHECK(si::identity_tokens(Json{{"identifiers", ids}}).empty());
}

TEST_CASE("identity: EmitterTracker joins a hopping link by its link id") {
  auto sig = [](int i, double mhz, const std::string& link) {
    return Json{{"id", i}, {"category", "emission"}, {"technology", "elrs"}, {"label", "ExpressLRS"},
                {"frequency", {{"center_hz", mhz * 1e6}, {"bandwidth_hz", 800e3}}}, {"time", {{"start_utc", nullptr}}},
                {"identifiers", {{"link_ids", Json::array({link})}}}};
  };
  si::EmitterTracker tr;
  Json r = {{"signals", Json::array({sig(0, 2410.4, "elrs.uid:23f0"), sig(1, 2470.4, "elrs.uid:23f0"),
                                     sig(2, 2440.4, "elrs.uid:1111")})}};
  tr.update(r);
  REQUIRE(r["tracks"].size() == 2);
  CHECK(r["tracks"][0]["signal_ids"] == Json::array({0, 1}));
  Json r2 = {{"signals", Json::array({sig(0, 2455.4, "elrs.uid:23f0")})}};
  tr.update(r2);
  CHECK(r2["tracks"][0]["track_id"] == r["tracks"][0]["track_id"]);
  CHECK(r2["tracks"][0]["match"] == "identity");
}

TEST_CASE("identity: implied_partials match the python vectors") {
  std::ifstream in(std::string(SI_TESTVEC) + "/identity_implied.json");
  REQUIRE(in.good());
  const Json vecs = Json::parse(in);
  REQUIRE(vecs.size() >= 20);
  int with = 0;
  for (const auto& v : vecs) {
    CAPTURE(v["name"].get<std::string>());
    CAPTURE(v["token"].get<std::string>());
    CHECK(Json(si::implied_partials(v["signal"], v["token"].get<std::string>())) == v["implies"]);
    with += !v["implies"].empty();
  }
  CHECK(with == 2);
}

TEST_CASE("identity: ADS-L and FANET give no token (excluded by design)") {
  for (const Json& f : {Json{{"adsl", {{"addresses", Json::array({"ICAO:4CA123"})}}}},
                        Json{{"fanet", {{"device_ids", Json::array({"11:2233"})}}}}}) {
    const Json ids = si::api::derive_identity(f, "rc_link");
    CHECK(ids.dump() == R"({"identity_excluded":["*"]})");
    CHECK(si::identity_tokens(Json{{"identifiers", ids}}).empty());
  }
}
