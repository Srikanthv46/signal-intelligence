// Walksnail goggle / VRX uplink preamble search (digital_vtx/walksnail.cpp) vs python on the two Walksnail testdata
// captures (tests/vectors/walksnail/gen_walksnail.py), plus low SNR and noise only (capability, C++ noise).
#include <doctest/doctest.h>

#include <chrono>
#include <cmath>
#include <fstream>
#include <random>

#include "core/fft.hpp"
#include "core/model.hpp"
#include "io/sigmf.hpp"
#include "receivers/digital_vtx/detector.hpp"
#include "receivers/digital_vtx/walksnail.hpp"

using namespace si;
namespace WS = si::rx::digital_vtx::walksnail;

namespace {
Json ref() {
  std::ifstream f(std::string(SI_TESTVEC) + "/walksnail/cases.json");
  return Json::parse(f);
}
std::vector<WS::Link> run(const cfvec& x, double fs, double fc, double noise) {
  cdvec xd(x.size());
  for (size_t i = 0; i < x.size(); ++i) xd[i] = cd(x[i].real(), x[i].imag());
  const cdvec X = fft::fft(xd);
  return WS::search([&](double f, double h, double r, double* o) { return rx::digital_vtx::detail::slice32(X, fs, f, h, r, o); },
                    fs, fc, x.size(), noise);
}
}  // namespace

TEST_CASE("walksnail: template bytes = python") {
  const Json R = ref();
  int64_t s = 0, a = 0;
  for (size_t i = 0; i < 2 * WS::LENGTH; ++i) {
    s += WS::kPreambleIQ[i];
    a += std::abs(static_cast<int>(WS::kPreambleIQ[i]));
  }
  CHECK(s == R["template_sum"].get<int64_t>());
  CHECK(a == R["template_abs_sum"].get<int64_t>());
  for (size_t i = 0; i < 16; ++i) CHECK(WS::kPreambleIQ[i] == R["template_head"][i].get<int>());
  double n2 = 0;
  for (const auto& v : WS::tpl()) n2 += std::norm(v);
  CHECK(std::fabs(n2 - 1) < 1e-5);
}

TEST_CASE("walksnail: search on the testdata captures = python") {
  const Json R = ref();
  const Json& caps = R["captures"];
  REQUIRE(caps.size() == 2);
  for (const auto& it : caps.items()) {
    const std::string rel = it.key();
    const Json& c = it.value();
    CAPTURE(rel);
    const Capture cap = load_sigmf(std::string(SI_TESTDATA) + "/" + rel + ".sigmf-meta");
    const auto t0 = std::chrono::steady_clock::now();
    const auto links = run(cap.iq(), cap.fs, cap.fc, c["noise"].get<double>());
    MESSAGE("walksnail search " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s");
    REQUIRE(links.size() == c["links"].size());
    for (size_t i = 0; i < links.size(); ++i) {
      const Json& L = c["links"][i];
      CHECK(std::fabs(links[i].center_off - L["center_off"].get<double>()) < 1.0);
      CHECK(std::fabs(links[i].z - L["z"].get<double>()) < 0.05);
      CHECK(std::fabs(links[i].snr_db - L["snr_db"].get<double>()) < 0.05);
      REQUIRE(links[i].bursts.size() == L["bursts"].size());
      for (size_t k = 0; k < links[i].bursts.size(); ++k) {
        CHECK(std::fabs(links[i].bursts[k].t_s - L["bursts"][k][0].get<double>()) < 1e-9);
        CHECK(std::fabs(links[i].bursts[k].z - L["bursts"][k][1].get<double>()) < 0.05);
      }
      std::vector<double> t;
      for (const auto& b : links[i].bursts) t.push_back(b.t_s);
      CHECK(std::fabs(*WS::frame_period(t) - L["period"].get<double>()) < 1e-9);
    }
  }
}

TEST_CASE("walksnail: every burst at -8 dB in-band SNR, nothing in noise") {
  const Json R = ref();
  const std::string rel = "live/LIVE_WALKSNAIL_UPLINK_5770MHz/LIVE_WALKSNAIL_UPLINK_5770MHz";
  const Json& c = R["captures"][rel];
  const Capture cap = load_sigmf(std::string(SI_TESTDATA) + "/" + rel + ".sigmf-meta");
  const double nz = c["noise"].get<double>(), snr0 = c["links"][0]["snr_db"].get<double>();
  const double p_sig = nz * WS::BW_HZ / cap.fs * std::pow(10.0, snr0 / 10);
  const double n_add = p_sig / std::pow(10.0, -8.0 / 10) * cap.fs / WS::BW_HZ - nz;
  cfvec y = cap.iq();
  std::mt19937_64 g(7);
  std::normal_distribution<float> nd(0.0f, static_cast<float>(std::sqrt(n_add / 2)));
  for (auto& v : y) v += cf(nd(g), nd(g));
  const auto links = run(y, cap.fs, cap.fc, nz + n_add);
  REQUIRE(links.size() == 1);
  CHECK(links[0].bursts.size() == 5);
  CHECK(std::fabs(cap.fc + links[0].center_off - 5772.52e6) < 30e3);
  CHECK(links[0].snr_db > -11);
  CHECK(links[0].snr_db < -5);
  for (int s = 0; s < 2; ++s) {
    std::mt19937_64 r(100 + s);
    std::normal_distribution<float> n1(0.0f, 0.01f);
    cfvec w(size_t(1) << 21);
    for (auto& v : w) v = cf(n1(r), n1(r));
    CHECK(run(w, 61.44e6, 5800e6, 2e-4).empty());
  }
  cfvec w(size_t(1) << 18, cf(0.01f, 0.0f));
  CHECK(run(w, 61.44e6, 2440e6, 2e-4).empty());   // 2.4 GHz: not searched
  CHECK(run(w, 5e6, 5800e6, 2e-4).empty());       // too narrow for the 4.74 MHz burst
}
