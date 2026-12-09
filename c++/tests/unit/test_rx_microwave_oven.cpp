// receivers/microwave_oven: synthetic ovens and look-alikes (as python tests/receivers/test_det_microwave_oven.py),
// and the bench capture testdata/live/LIVE_MICROWAVE_OVEN_2469MHz. Python/C++ equality of the report is checked by
// tools/parity.py.
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>
#include <random>
#include <string>

#include "core/fft.hpp"
#include "io/sigmf.hpp"
#include "receivers/microwave_oven/detector.hpp"

using namespace si;
namespace mo = si::rx::microwave_oven;

namespace {

constexpr double kFs = 61.44e6, kFc = 2.45e9;
constexpr size_t kN = size_t(1) << 21;

// half-wave magnetron: on for on_s in each mains period, a sine arch of arch_hz on f_mid, random-walk phase noise,
// unit-variance complex noise
cfvec oven(double mains_hz, double f_mid, double arch_hz, double on_s, double snr_db, unsigned seed) {
  std::mt19937 g(seed);
  std::normal_distribution<double> n01(0.0, std::sqrt(0.5)), w(0.0, 1.0);
  const double a = std::pow(10.0, snr_db / 20), T = 1 / mains_hz, pn = std::sqrt(2 * kPi * 150e3 / kFs);
  cfvec x(kN);
  double ph = 0;
  for (size_t i = 0; i < kN; ++i) {
    const double t = i / kFs, p = std::fmod(t + T - 4e-3, T);
    const double u = std::min(1.0, p / on_s);
    const double f = f_mid - arch_hz / 2 + arch_hz * std::sin(kPi * u) + 0.4e6 * (u - 0.5);
    ph += 2 * kPi * f / kFs + w(g) * pn;
    const double amp = p < on_s ? a : 0.0;
    x[i] = cf(static_cast<float>(amp * std::cos(ph) + n01(g)), static_cast<float>(amp * std::sin(ph) + n01(g)));
  }
  return x;
}

// fixed-channel FSK bursts (Bluetooth BR / ESB-like): 5 ms every 20 ms, +-250 kHz, does not move
cfvec gfsk(unsigned seed) {
  std::mt19937 g(seed);
  std::normal_distribution<double> n01(0.0, std::sqrt(0.5));
  std::bernoulli_distribution bit(0.5);
  const double a = std::pow(10.0, 25.0 / 20);
  cfvec x(kN);
  double ph = 0, d = 1;
  for (size_t i = 0; i < kN; ++i) {
    if (i % 61 == 0) d = bit(g) ? 1 : -1;
    ph += 2 * kPi * (-12e6 + 250e3 * d) / kFs;
    const double amp = std::fmod(i / kFs, 20e-3) < 5e-3 ? a : 0.0;
    x[i] = cf(static_cast<float>(amp * std::cos(ph) + n01(g)), static_cast<float>(amp * std::sin(ph) + n01(g)));
  }
  return x;
}

// busy Wi-Fi channel: 18 MHz flat noise-like frames (random QPSK per 1024-sample OFDM-like chunk) on +8 MHz,
// 0.1-3 ms long at random times, ~30 % on, ~41 dB per 60 kHz bin: it holds the strongest bin of many frames
cfvec wifi_busy(unsigned seed) {
  std::mt19937 g(seed);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::exponential_distribution<double> ex(1.0);
  const size_t nf = 1024;
  const double a = std::pow(10.0, 40.0 / 20) / std::sqrt(18e6 / kFs * nf);
  cfvec x(kN, cf(0, 0));
  size_t s = 0;
  while (s < kN) {
    const size_t n = static_cast<size_t>((0.1e-3 + u(g) * 2.9e-3) * kFs);
    for (size_t c0 = s; c0 < std::min(kN, s + n); c0 += nf) {
      cfvec X(nf, cf(0, 0));
      for (size_t k = 0; k < nf; ++k) {
        const double f = (static_cast<double>(k) < nf / 2.0 ? k : static_cast<double>(k) - nf) * kFs / nf;
        if (std::fabs(f - 8e6) <= 9e6)
          X[k] = cf(static_cast<float>(u(g) < 0.5 ? a : -a), static_cast<float>(u(g) < 0.5 ? a : -a));
      }
      const cfvec y = fft::ifft(X);
      for (size_t k = 0; k < nf && c0 + k < kN; ++k) x[c0 + k] = y[k] * static_cast<float>(nf);
    }
    s += n + static_cast<size_t>(ex(g) * n * 0.7 / 0.3);
  }
  return x;
}

}  // namespace

TEST_CASE("microwave_oven: 50 Hz oven, 3 MHz arch") {
  const auto em = mo::detect(oven(50, 10e6, 3e6, 7e-3, 25, 1), kFs, kFc);
  REQUIRE(em.size() >= 2);
  const Json& F = em[0].features;
  CHECK(F["mains_gated"] == true);
  CHECK(F["mains_hz"] == 50.0);
  CHECK(em[0].confidence == doctest::Approx(0.8));
  for (const auto& e : em) {
    CHECK(e.label == "microwave_oven");
    if (!e.features["cut_by_block_edge"].get<bool>()) {
      CHECK(e.features["on_ms"].get<double>() > 4.5);
      CHECK(e.features["on_ms"].get<double>() < 9.5);
    }
  }
}

TEST_CASE("microwave_oven: 60 Hz oven, 6 ms on") {
  const auto em = mo::detect(oven(60, -15e6, 4e6, 6e-3, 20, 2), kFs, kFc);
  REQUIRE(em.size() >= 2);
  CHECK(em[0].features["mains_gated"] == true);
  CHECK(em[0].features["mains_hz"] == 60.0);
}

TEST_CASE("microwave_oven: weak oven beside a busy, much stronger Wi-Fi channel") {
  // every narrow peak is tracked, not only the strongest bin of each frame
  for (double f_mid : {-15e6, -4e6}) {
    cfvec x = oven(50, f_mid, 3e6, 7e-3, 0, 5), w = wifi_busy(6);
    for (size_t i = 0; i < kN; ++i) x[i] += w[i];
    const auto em = mo::detect(x, kFs, kFc);
    REQUIRE(em.size() >= 2);
    // spacings from the carrier starts: the Wi-Fi spill (10-15 dB) may lengthen the noisy edges, not the period
    CHECK(em[0].features["mains_hz"] == 50.0);
    for (const auto& e : em) CHECK(e.features["track_span_mhz"].get<double>() > 2.0);
  }
  cfvec w = wifi_busy(7);
  const cfvec g = gfsk(8);
  for (size_t i = 0; i < kN; ++i) w[i] += g[i];
  CHECK(mo::detect(w, kFs, kFc).empty());
}

TEST_CASE("microwave_oven: look-alikes and out of band") {
  CHECK(mo::detect(gfsk(3), kFs, kFc).empty());
  CHECK(mo::detect(oven(50, 10e6, 3e6, 7e-3, 25, 4), kFs, 2.70e9).empty());   // no 2400-2500 MHz bins
}

TEST_CASE("microwave_oven: bench capture LIVE_MICROWAVE_OVEN_2469MHz") {
  const std::string p =
      std::string(SI_TESTDATA) + "/live/LIVE_MICROWAVE_OVEN_2469MHz/LIVE_MICROWAVE_OVEN_2469MHz.sigmf-meta";
  if (!std::ifstream(p).good()) return;
  const auto cap = load_sigmf(p);
  const auto em = mo::detect(cap.iq(), cap.fs, cap.fc);
  REQUIRE(em.size() == 2);
  CHECK(em[0].features["mains_gated"] == true);
  CHECK(em[0].features["mains_hz"] == 50.0);
  for (const auto& e : em) {
    CHECK(e.center_mhz > 2455.0);
    CHECK(e.center_mhz < 2468.0);
  }
}
