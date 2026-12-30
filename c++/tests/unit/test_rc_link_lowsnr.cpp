// rc_link LoRa at low SNR (bench/lowsnr 2026-12-23): weak packets walked by the blind LoRa search == python, on
// synthetic captures (tests/vectors/rc_link_lowsnr/gen_rc_link_lowsnr.py).
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>
#include <string>

#include "core/model.hpp"
#include "receivers/rc_link/afhds2a.hpp"
#include "receivers/rc_link/detector.hpp"
#include "receivers/rc_link/lora.hpp"

using namespace si;

namespace {
cfvec load_vec(const std::string& name) {
  std::ifstream f(std::string(SI_TESTVEC) + "/rc_link_lowsnr/" + name, std::ios::binary | std::ios::ate);
  const auto n = static_cast<size_t>(f.tellg()) / sizeof(cfvec::value_type);
  f.seekg(0);
  cfvec x(n);
  f.read(reinterpret_cast<char*>(x.data()), static_cast<std::streamsize>(n * sizeof(cfvec::value_type)));
  return x;
}
}  // namespace

TEST_CASE("rc_link low SNR: weak LoRa packets (SF5-SF7, 500 / 812.5 kHz) walked == python") {
  std::ifstream jf(std::string(SI_TESTVEC) + "/rc_link_lowsnr/cases.json");
  REQUIRE(jf.good());
  const Json ref = Json::parse(jf);
  for (const char* name : {"cap_2g4", "cap_915"}) {
    const auto& c = ref[name];
    const auto em = rx::rc_link::detect(load_vec(std::string(name) + ".cf32"), c["fs"], c["fc"]);
    std::vector<const Emission*> got;
    for (const auto& e : em)
      if (e.features.contains("modulation") && e.features["modulation"] == "lora") got.push_back(&e);
    CAPTURE(name);
    REQUIRE(got.size() == c["emissions"].size());
    for (size_t i = 0; i < got.size(); ++i) {
      const auto& p = c["emissions"][i];
      const Emission& e = *got[i];
      CHECK(e.label == p["label"].get<std::string>());
      CHECK(std::fabs(e.start_us - p["start_us"].get<double>()) < 1.0);
      CHECK(std::fabs(e.end_us - p["end_us"].get<double>()) < 1.0);
      CHECK(std::fabs(e.center_mhz - p["center_mhz"].get<double>()) < 1e-5);
      CHECK(e.features["sf"] == p["sf"]);
      CHECK(e.features["preamble_syms"] == p["preamble_syms"]);
      CHECK(e.features["payload_syms"] == p["payload_syms"]);
      CHECK(e.features["sync_syms"] == p["sync_syms"]);
      CHECK(e.features["iq_inverted"] == p["iq_inverted"]);
    }
  }
}

TEST_CASE("rc_link low SNR: FlySky AFHDS 2A soft ID search + soft FEC == python") {
  namespace AF = rx::rc_link::afhds2a;
  std::ifstream jf(std::string(SI_TESTVEC) + "/rc_link_lowsnr/cases.json");
  REQUIRE(jf.good());
  const Json ref = Json::parse(jf);
  const cfvec all = load_vec("af_slices.cf32");
  size_t off = 0;
  for (const auto& c : ref["af_slices"]) {
    const size_t n = c["n"].get<size_t>();
    const cfvec y(all.begin() + static_cast<std::ptrdiff_t>(off), all.begin() + static_cast<std::ptrdiff_t>(off + n));
    off += n;
    const Json got = AF::try_identify_soft(y, c["ofs"].get<double>());
    CHECK(got.dump() == c["out"].dump());
  }
  const auto& cap = ref["cap_af"];
  const auto em = rx::rc_link::detect(load_vec("cap_af.cf32"), cap["fs"], cap["fc"]);
  std::vector<const Emission*> got;
  for (const auto& e : em)
    if (e.label.rfind("afhds2a", 0) == 0) got.push_back(&e);
  REQUIRE(got.size() == cap["emissions"].size());
  for (size_t i = 0; i < got.size(); ++i) {
    const auto& p = cap["emissions"][i];
    CHECK(got[i]->label == p["label"].get<std::string>());
    CHECK(std::fabs(got[i]->start_us - p["start_us"].get<double>()) < 1.0);
    CHECK(std::fabs(got[i]->end_us - p["end_us"].get<double>()) < 1.0);
    CHECK(std::fabs(got[i]->center_mhz - p["center_mhz"].get<double>()) < 1e-4);
    CHECK(got[i]->decoded.dump() == p["decoded"].dump());
  }
}

TEST_CASE("rc_link low SNR: Pelikan on a narrow slice, packet pieces joined == python") {
  std::ifstream jf(std::string(SI_TESTVEC) + "/rc_link_lowsnr/cases.json");
  REQUIRE(jf.good());
  const Json ref = Json::parse(jf);
  const auto& cap = ref["cap_pk"];
  const auto em = rx::rc_link::detect(load_vec("cap_pk.cf32"), cap["fs"], cap["fc"]);
  std::vector<const Emission*> got;
  for (const auto& e : em)
    if (e.label == "pelikan") got.push_back(&e);
  REQUIRE(got.size() == cap["emissions"].size());
  for (size_t i = 0; i < got.size(); ++i) {
    const auto& p = cap["emissions"][i];
    CHECK(std::fabs(got[i]->start_us - p["start_us"].get<double>()) < 1.0);
    CHECK(std::fabs(got[i]->end_us - p["end_us"].get<double>()) < 1.0);
    CHECK(std::fabs(got[i]->center_mhz - p["center_mhz"].get<double>()) < 1e-4);
    CHECK(got[i]->decoded.dump() == p["decoded"].dump());
  }
}

namespace {
Emission lem(double f_mhz, double t0, double t1, double ratio, int sf, double bw, double snr) {
  Emission e;
  e.family = e.label = "lora";
  e.start_us = t0; e.end_us = t1;
  e.center_mhz = f_mhz; e.f_lo_mhz = f_mhz - bw / 2e6; e.f_hi_mhz = f_mhz + bw / 2e6;
  e.snr_db = snr;
  e.features = Json{{"modulation", "lora"}, {"sf", sf}, {"bw_hz", bw}, {"preamble_ratio", ratio}};
  return e;
}
}  // namespace

TEST_CASE("rc_link low SNR: slice-leak and squared-chirp LoRa copies dropped (python _dedup)") {
  using rx::rc_link::detail::dedup;
  auto a = dedup({lem(917.3062, 9056, 14208, 960, 6, 500e3, 11.8), lem(917.9232, 9957, 12421, 6.6, 6, 500e3, -10.6)});
  REQUIRE(a.size() == 1);
  CHECK(a[0].center_mhz == doctest::Approx(917.3062));
  auto b = dedup({lem(2429.4245, 13074, 20000, 2000, 7, 812.5e3, 14.3),
                  lem(2418.8491, 13074, 19000, 12, 8, 1625e3, -14.5)});
  REQUIRE(b.size() == 1);
  CHECK(b[0].center_mhz == doctest::Approx(2429.4245));
  auto c = dedup({lem(917.3062, 9056, 14208, 960, 6, 500e3, 11.8), lem(917.9232, 9957, 12421, 60, 6, 500e3, 0.0),
                  lem(2429.4245, 13074, 20000, 2000, 7, 812.5e3, 14.3), lem(2418.85, 13074, 19000, 12, 8, 1625e3, 4.3),
                  lem(2451.69, 14000, 19000, 12, 8, 1625e3, -14.5)});
  CHECK(c.size() == 5);
}
