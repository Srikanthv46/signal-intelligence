// si::Engine::analyze_box against python Engine.analyze_box (tests/vectors/box_mode/gen_box_mode.py): a 28 us ACK, a
// box narrower than its channel, an 802.11 link at a 5 MHz clock, a beacon cut by the box (header only), noise, a BLE
// advert and an AFHDS 2A packet (rc_link on the noise-padded box). The whole response is compared (timing_ms, engine
// and coverage time_s aside), field order included; core/boxnoise against the Python samples.
#include <doctest/doctest.h>

#include <cmath>
#include <cstring>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include "core/boxnoise.hpp"
#include "spectrum_intel/spectrum_intel.hpp"

using si::Json;

namespace {
void same(const Json& a, const Json& b, const std::string& path) {
  CAPTURE(path);
  if (a.is_number() && b.is_number()) {
    const double x = a.get<double>(), y = b.get<double>();
    CHECK(std::fabs(x - y) <= 1e-6 * std::max(1.0, std::fabs(x)));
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

TEST_CASE("Engine::analyze_box == python on synthetic boxes") {
  const std::string dir = std::string(SI_TESTVEC) + "/box_mode/";
  std::ifstream f(dir + "ref.json");
  if (!f.good()) {
    MESSAGE("box_mode vectors missing: run tests/vectors/box_mode/gen_box_mode.py");
    return;
  }
  const Json all = Json::parse(f);
  const Json& ref = all["boxes"];
  for (const auto& r : ref) {
    si::EngineConfig cfg;
    cfg.enable = r["receivers"].get<std::vector<std::string>>();
    const si::Engine eng(cfg);
    const std::string name = r["name"].get<std::string>();
    CAPTURE(name);
    std::ifstream in(dir + name + ".cf32", std::ios::binary);
    REQUIRE(in.good());
    std::vector<char> bytes((std::istreambuf_iterator<char>(in)), {});
    si::IQBlock b;
    b.data = bytes.data();
    b.n_samples = bytes.size() / 8;
    b.format = si::IqFormat::CF32;
    b.sample_rate_hz = r["fs"].get<double>();
    b.center_frequency_hz = r["fc"].get<double>();
    b.source_id = name;
    Json got = eng.analyze_box(b, r["span_low_hz"].get<double>(), r["span_high_hz"].get<double>());
    got.erase("timing_ms");
    got.erase("engine");
    for (auto& c : got["coverage"]) c.erase("time_s");
    same(r["response"], got, name);
  }
}

TEST_CASE("Engine::analyze_box rejects a span outside the sampled band and clamps a wide one") {
  std::vector<float> z(2 * 4096, 0.0f);
  si::IQBlock b;
  b.data = z.data();
  b.n_samples = 4096;
  b.sample_rate_hz = 20e6;
  b.center_frequency_hz = 2437e6;
  si::EngineConfig cfg;
  cfg.enable = {"wifi", "lte"};
  const si::Engine eng(cfg);
  CHECK(eng.analyze_box(b, 2460e6, 2470e6)["status"] == "insufficient_input");
  const Json r = eng.analyze_box(b, 2400e6, 2470e6);
  CHECK(r["status"] == "ok");
  CHECK(r["input"]["box"]["span_low_hz"].get<double>() == 2427e6);
  CHECK(r["input"]["box"]["span_high_hz"].get<double>() == 2447e6);
  CHECK(r["input"]["box"]["receivers_skipped"] == Json::array({"lte"}));
  CHECK(r["signals"].empty());
}

TEST_CASE("boxnoise == python (pseudo-noise samples, box floor, padding)") {
  const std::string dir = std::string(SI_TESTVEC) + "/box_mode/";
  std::ifstream f(dir + "ref.json");
  if (!f.good()) return;
  const Json n = Json::parse(f)["noise"];
  const si::cdvec z = si::boxnoise::pseudo_normal(64);
  for (size_t i = 0; i < 64; ++i) {
    // splitmix64 / log / sqrt are bit-identical; numpy's vectorised sin / cos may differ from libm in the last bit
    // (1 sample in 64 here), which the float32 box samples never see
    CHECK(z[i].real() == doctest::Approx(n["pseudo_normal_64"][i][0].get<double>()).epsilon(1e-14));
    CHECK(z[i].imag() == doctest::Approx(n["pseudo_normal_64"][i][1].get<double>()).epsilon(1e-14));
  }
  std::ifstream in(dir + "ble_adv.cf32", std::ios::binary);
  std::vector<char> bytes((std::istreambuf_iterator<char>(in)), {});
  si::cfvec x(bytes.size() / 8);
  std::memcpy(x.data(), bytes.data(), x.size() * 8);
  const Json box = Json::parse(std::ifstream(dir + "ref.json"))["boxes"][5];
  const double fs = box["fs"].get<double>(), fc = box["fc"].get<double>();
  const double lo = box["span_low_hz"].get<double>(), hi = box["span_high_hz"].get<double>();
  CHECK(si::boxnoise::box_floor(x, fs, fc, lo, hi) == doctest::Approx(n["ble_floor"].get<double>()).epsilon(1e-12));
  const auto [y, fl] = si::boxnoise::noise_padded(x, fs, fc, lo, hi, 16);
  for (size_t i = 0; i < 16; ++i) {
    CHECK(y[i].real() == doctest::Approx(n["ble_padded_head"][i][0].get<double>()).epsilon(1e-6));
    CHECK(y[i].imag() == doctest::Approx(n["ble_padded_head"][i][1].get<double>()).epsilon(1e-6));
  }
}
