// ExpressLRS 2026-12-23 work (bench/elrs_20261223) vs python on tests/vectors/elrs_fsk2g4 (gen_elrs_fsk2g4.py):
// 2.4 GHz FSK layout (fec_encode, lr11xx_whitening, fsk2g4_decode, guided raster search + roles), soft LI decoding,
// LoRa slot-timing roles.
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>
#include <string>

#include "receivers/rc_link/detector.hpp"
#include "receivers/rc_link/elrs.hpp"
#include "receivers/rc_link/lora_phy.hpp"

using namespace si;
namespace E = si::rx::rc_link::elrs;

namespace {
std::vector<uint8_t> unhex(const std::string& h) {
  std::vector<uint8_t> b;
  for (size_t i = 0; i + 1 < h.size(); i += 2) b.push_back(static_cast<uint8_t>(std::stoi(h.substr(i, 2), nullptr, 16)));
  return b;
}
std::string tohex(const std::vector<uint8_t>& v) {
  std::string s;
  char b[3];
  for (uint8_t x : v) std::snprintf(b, sizeof b, "%02x", x), s += b;
  return s;
}
const Json& ref() {
  static const Json j = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/elrs_fsk2g4/cases.json");
    REQUIRE_MESSAGE(f.good(), "missing tests/vectors/elrs_fsk2g4/cases.json (run gen_elrs_fsk2g4.py)");
    return Json::parse(f);
  }();
  return j;
}
cfvec load(const std::string& file) {
  std::ifstream f(std::string(SI_TESTVEC) + "/elrs_fsk2g4/" + file, std::ios::binary | std::ios::ate);
  REQUIRE(f);
  const size_t n = static_cast<size_t>(f.tellg()) / sizeof(cf);
  cfvec x(n);
  f.seekg(0);
  f.read(reinterpret_cast<char*>(x.data()), static_cast<std::streamsize>(n * sizeof(cf)));
  return x;
}
// decoded dicts compare exactly except the soft-decision float margins (2 decimals, last digit may differ)
void same(Json a, Json b) {
  for (Json* j : {&a, &b})
    if (j->is_object() && j->contains("fec_margin")) (*j)["fec_margin"] = nullptr;
  CHECK(a.dump() == b.dump());
}
}  // namespace

TEST_CASE("elrs fsk2g4: whitening, FEC encode and air bits == python") {
  CHECK(Json(E::lr11xx_whitening(112)) == ref()["whitening"]);
  const std::vector<uint8_t> uid = {0x11, 0x22, 0x5C, 0x23, 0x7E, 0xF0};
  for (const auto& c : ref()["fec"]) {
    CHECK(tohex(E::fec_encode(unhex(c["hex"]))) == c["out"].get<std::string>());
    CHECK(Json(E::fsk2g4_air_bits(uid, unhex(c["hex"]))) == c["bits"]);
  }
}

TEST_CASE("elrs fsk2g4: burst decode (blind and guided) == python") {
  const cfvec all = load("bursts.cf32");
  for (const auto& c : ref()["decode"]) {
    const size_t o = c["offset"].get<size_t>(), n = c["n"].get<size_t>();
    const cfvec y(all.begin() + static_cast<long>(o), all.begin() + static_cast<long>(o + n));
    same(E::fsk2g4_decode(y, 2.4e6), c["blind"]);
    same(E::fsk2g4_decode(y, 2.4e6, E::kGfskRate, 0x7E, 0xF0), c["guided"]);
  }
}

TEST_CASE("elrs fsk2g4: soft long-interleaved decode == python") {
  for (const auto& c : ref()["soft_li"]) {
    std::vector<std::vector<float>> m;
    for (const auto& row : c["metrics"]) m.push_back(row.get<std::vector<float>>());
    const auto d = rx::rc_link::lora_phy::decode_li_soft(m, 7, 8, 8);
    REQUIRE(d);
    CHECK(tohex(d->payload) == c["out"]["payload"].get<std::string>());
    CHECK(d->soft_flips == c["out"]["flips"].get<int>());
    CHECK(std::fabs(d->soft_margin - c["out"]["margin"].get<double>()) <= 0.006);   // python rounds to 2 decimals
  }
}

TEST_CASE("elrs fsk2g4: FSK link capture (guided search, roles) == python") {
  const Json& c = ref()["capture_fsk"];
  Json got = Json::array(), labels = Json::array();
  for (const auto& e : rx::rc_link::detect(load("capture_fsk.cf32"), c["fs"], c["fc"]))
    if (e.label.rfind("elrs_gfsk", 0) == 0) got.push_back(e.decoded), labels.push_back(e.label);
  CHECK(labels == c["labels"]);
  REQUIRE(got.size() == c["decoded"].size());
  for (size_t i = 0; i < got.size(); ++i) same(got[i], c["decoded"][i]);
}

TEST_CASE("elrs fsk2g4: LoRa 150 Hz slot-timing roles == python") {
  const Json& c = ref()["capture_lora"];
  Json got = Json::array();
  for (const auto& e : rx::rc_link::detect(load("capture_lora.cf32"), c["fs"], c["fc"]))
    if (e.decoded.is_object() && e.decoded.value("protocol", std::string()) == "ExpressLRS") got.push_back(e.decoded);
  REQUIRE(got.size() == c["decoded"].size());
  for (size_t i = 0; i < got.size(); ++i) {
    Json a = got[i], b = c["decoded"][i];
    for (Json* j : {&a, &b})
      for (auto& r : (*j)["link"]["radios"]) r["carrier_ppm"] = nullptr;
    CHECK(a["role"] == b["role"]);
    CHECK(a["role_basis"] == b["role_basis"]);
    // key order differs (role_basis is set before / after the link dict): compare as unordered objects
    CHECK(nlohmann::json::parse(a.dump()) == nlohmann::json::parse(b.dump()));
  }
}
