// MAVLink at low SNR (rc_link/sik_lowsnr, ExpressLRS MAVLink link mode, MAVLink joined over LoRa packets): research
// capability vs python on synthetic vectors (tests/vectors/mavlink_lowsnr/gen_mavlink_lowsnr.py).
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>
#include <set>
#include <string>

#include "core/model.hpp"
#include "receivers/rc_link/detector.hpp"
#include "receivers/rc_link/elrs.hpp"
#include "receivers/rc_link/sik_lowsnr.hpp"

using namespace si;

namespace {
std::vector<uint8_t> unhex(const std::string& h) {
  std::vector<uint8_t> b;
  for (size_t i = 0; i + 1 < h.size(); i += 2) b.push_back(static_cast<uint8_t>(std::stoi(h.substr(i, 2), nullptr, 16)));
  return b;
}
std::string hex(const std::vector<uint8_t>& b) {
  static const char* d = "0123456789abcdef";
  std::string s;
  for (auto c : b) s += {d[c >> 4], d[c & 15]};
  return s;
}
cfvec load(const std::string& name) {
  std::ifstream f(std::string(SI_TESTVEC) + "/mavlink_lowsnr/" + name, std::ios::binary | std::ios::ate);
  const auto n = static_cast<size_t>(f.tellg()) / sizeof(cfvec::value_type);
  f.seekg(0);
  cfvec x(n);
  f.read(reinterpret_cast<char*>(x.data()), static_cast<std::streamsize>(n * sizeof(cfvec::value_type)));
  return x;
}
// same structure, strings / bools / integers exact, floats within a rounding step (sync_score has 3 decimals)
bool near(const Json& a, const Json& b, std::string path = "") {
  if (a.is_number_float() || b.is_number_float()) {
    if (!a.is_number() || !b.is_number()) return false;
    const double x = a.get<double>(), y = b.get<double>();
    const bool ok = std::fabs(x - y) <= 2e-3 + 1e-4 * std::fabs(y);
    if (!ok) MESSAGE(path << ": " << x << " vs " << y);
    return ok;
  }
  if (a.is_object() && b.is_object()) {
    if (a.size() != b.size()) {
      MESSAGE(path << ": keys " << a.size() << " vs " << b.size());
      return false;
    }
    for (auto it = b.begin(); it != b.end(); ++it)
      if (!a.contains(it.key()) || !near(a[it.key()], it.value(), path + "." + it.key())) return false;
    return true;
  }
  if (a.is_array() && b.is_array()) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
      if (!near(a[i], b[i], path + "[" + std::to_string(i) + "]")) return false;
    return true;
  }
  if (a != b) MESSAGE(path << ": " << a.dump() << " vs " << b.dump());
  return a == b;
}
}  // namespace

TEST_CASE("mavlink low SNR: SiK weak decode, ELRS MAVLink mode and LoRa join == python") {
  namespace SL = rx::rc_link::sik_lowsnr;
  std::ifstream jf(std::string(SI_TESTVEC) + "/mavlink_lowsnr/cases.json");
  REQUIRE(jf.good());
  const Json ref = Json::parse(jf);
  for (const auto& g : ref["golay"]) {
    const int v = g[0].get<int>();
    const uint8_t g3[3] = {static_cast<uint8_t>(v & 0xFF), static_cast<uint8_t>((v >> 8) & 0xF), 0};
    const auto e = SL::golay_encode(g3);
    CHECK(hex({e[0], e[1]}) == g[1].get<std::string>());
  }
  const cfvec all = load("slices.cf32");
  size_t off = 0;
  for (const auto& w : ref["weak"]) {
    const size_t n = w["n"].get<size_t>();
    const cfvec y(all.begin() + static_cast<ptrdiff_t>(off), all.begin() + static_cast<ptrdiff_t>(off + n));
    off += n;
    const auto r = SL::try_weak(y, 512e3, 64e3);
    if (w["out"].is_null()) {
      CHECK(!r);
      continue;
    }
    REQUIRE(r);
    CHECK(near(r->d, w["out"]["d"]));
    CHECK(std::fabs(r->start - w["out"]["start"].get<double>()) < 0.05);
    CHECK(std::fabs(r->cfo - w["out"]["cfo"].get<double>()) < 2.0);
  }
  const auto& cap = ref["capture"];
  const auto em = rx::rc_link::detect(load("capture.cf32"), cap["fs"], cap["fc"]);
  Json got = Json::array();
  for (const auto& e : em)
    if (e.label == "sik_telemetry")
      got.push_back({{"label", e.label}, {"start_us", e.start_us}, {"end_us", e.end_us}, {"center_mhz", e.center_mhz},
                     {"decoded", e.decoded}});
  REQUIRE(got.size() == cap["emissions"].size());
  for (size_t i = 0; i < got.size(); ++i) {
    const auto& p = cap["emissions"][i];
    CHECK(std::fabs(got[i]["start_us"].get<double>() - p["start_us"].get<double>()) < 1.0);
    CHECK(std::fabs(got[i]["end_us"].get<double>() - p["end_us"].get<double>()) < 1.0);
    CHECK(std::fabs(got[i]["center_mhz"].get<double>() - p["center_mhz"].get<double>()) < 1e-5);
    CHECK(near(got[i]["decoded"], p["decoded"]));
  }
  std::set<std::string> labels;
  for (const auto& e : em) labels.insert(e.label);
  CHECK(Json(labels) == cap["labels"]);

  std::vector<rx::rc_link::elrs::Chunk> ch;
  for (const auto& c : ref["elrs"]["chunks"]) ch.push_back({c[0].get<int>(), c[1].get<int>(), unhex(c[2])});
  const auto msgs = rx::rc_link::elrs::reassemble(ch, rx::rc_link::elrs::kMaxIndexTelemetry);
  CHECK(rx::rc_link::elrs::mavlink_from_messages(msgs, "telemetry").dump() == ref["elrs"]["out"].dump());

  std::vector<Emission> ems;
  int k = 0;
  for (const auto& p : ref["lora"]["payloads"]) {
    Emission e;
    e.family = "lora";
    e.label = "lora_sf9_bw125k";
    e.start_us = 1000.0 + 300 * k;
    e.end_us = 1250.0 + 300 * k++;
    e.f_lo_mhz = 433.1375;
    e.f_hi_mhz = 433.2625;
    e.center_mhz = 433.2;
    e.features = {{"modulation", "lora"}, {"sf", 9}, {"bw_hz", 125e3}};
    e.decoded = {{"complete", true}, {"crc_ok", true}, {"payload_hex", p}, {"sync_word", "0x12"}, {"implicit_header", false}};
    ems.push_back(e);
  }
  rx::rc_link::detail::lora_mavlink_streams(ems);
  Json out = Json::array();
  for (const auto& e : ems) out.push_back(e.decoded);
  CHECK(near(out, ref["lora"]["out"]));
}
