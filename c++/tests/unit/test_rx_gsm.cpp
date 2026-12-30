// receivers/gsm against the Python receiver on synthetic FCCH + SCH bursts (tests/vectors/gsm/gen_gsm.py).
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>

#include "receivers/gsm/sch.hpp"

using namespace si;

namespace {

const Json& vec() {
  static const Json j = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/gsm/gsm.json");
    REQUIRE_MESSAGE(f.good(), "missing tests/vectors/gsm/gsm.json (run gen_gsm.py)");
    return Json::parse(f);
  }();
  return j;
}

template <class C>
std::vector<C> cvec(const Json& a) {
  std::vector<C> v;
  for (const auto& p : a) v.emplace_back(p[0].get<double>(), p[1].get<double>());
  return v;
}

}  // namespace

TEST_CASE("gsm: FCCH search, SCH demodulation, Viterbi, CRC-10 and fields equal Python") {
  int decoded = 0;
  for (const auto& c : vec()["cases"]) {
    const cfvec y = cvec<cf>(c["y"]);
    const auto fc = rx::gsm::find_fcch(y);
    REQUIRE(fc.has_value() == c.contains("fcch"));
    if (!fc) continue;
    CHECK(fc->start == c["fcch"][0].get<int64_t>());
    CHECK(std::fabs(fc->cfo - c["fcch"][1].get<double>()) < 1e-6);
    CHECK(std::fabs(fc->purity - c["fcch"][2].get<double>()) < 1e-9);
    const cdvec y2 = cvec<cd>(c["y2"]);
    const auto d = rx::gsm::demod_sch(y2, fc->start + 5000);
    REQUIRE(d.has_value() == c.contains("soft"));
    if (!d) continue;
    CHECK(d->ts_match == c["ts_match"].get<int>());
    CHECK(d->sample == c["sample"].get<int64_t>());
    const dvec ref = c["soft"].get<dvec>();
    REQUIRE(d->soft.size() == ref.size());
    for (size_t i = 0; i < ref.size(); ++i) CHECK(std::fabs(d->soft[i] - ref[i]) < 1e-12);
    const auto bits = rx::gsm::viterbi(d->soft);
    CHECK(bits == c["bits"].get<std::vector<int>>());
    const std::vector<int> b25(bits.begin(), bits.begin() + 25), p10(bits.begin() + 25, bits.begin() + 35);
    const bool ok = rx::gsm::crc10_ok(b25, p10);
    CHECK(ok == c["crc_ok"].get<bool>());
    if (ok) {
      CHECK(rx::gsm::sch_fields(b25) == c["fields"]);
      ++decoded;
    }
  }
  CHECK(decoded > 0);
  CHECK(rx::gsm::viterbi(vec()["vit_in"].get<dvec>()) == vec()["vit_out"].get<std::vector<int>>());
  CHECK(rx::gsm::sch_fields(vec()["fields_in"].get<std::vector<int>>()) == vec()["fields"]);
}

TEST_CASE("gsm: low-SNR FCCH (weak purity, burst-aligned start, refined CFO) and coherent SCH equal Python") {
  std::ifstream f(std::string(SI_TESTVEC) + "/gsm/gsm_lowsnr.json");
  REQUIRE_MESSAGE(f.good(), "missing tests/vectors/gsm/gsm_lowsnr.json (run gen_gsm_lowsnr.py)");
  const Json v = Json::parse(f);
  int decoded = 0;
  for (const auto& c : v["cases"]) {
    const cfvec y = cvec<cf>(c["y"]);
    const auto fc = rx::gsm::find_fcch_cfo(y, 6.7e3, rx::gsm::kFcchPurWeak);
    REQUIRE(fc.has_value() == c.contains("fcch"));
    if (!fc) continue;
    CHECK(fc->start == c["fcch"][0].get<int64_t>());
    CHECK(std::fabs(fc->cfo - c["fcch"][1].get<double>()) < 1e-3);
    CHECK(std::fabs(fc->purity - c["fcch"][2].get<double>()) < 1e-5);
    // CFO-correct exactly as the plugin does (python: y * exp(-2j pi f n / OFS))
    const double f0 = c["fcch"][1].get<double>();
    cdvec y2(y.size());
    for (size_t n = 0; n < y.size(); ++n) {
      const double ph = (-(2.0 * kPi) * f0 * static_cast<double>(n)) / rx::gsm::kOfs;
      y2[n] = cd(y[n].real(), y[n].imag()) * cd(std::cos(ph), std::sin(ph));
    }
    const int64_t a0 = c["fcch"][0].get<int64_t>();
    const auto sy = rx::gsm::sch_sync(y2, a0 + 5000);
    REQUIRE(sy.has_value());
    CHECK(sy->sample == c["sync"][0].get<int64_t>());
    CHECK(std::fabs(sy->corr - c["sync"][1].get<double>()) < 1e-9);
    const auto d = rx::gsm::demod_sch_mlse(y2, a0 + 5000);
    REQUIRE(d.has_value() == c.contains("soft"));
    if (!d) continue;
    const dvec ref = c["soft"].get<dvec>();
    REQUIRE(d->soft.size() == ref.size());
    for (size_t i = 0; i < ref.size(); ++i) CHECK(std::fabs(d->soft[i] - ref[i]) < 1e-6 * (1 + std::fabs(ref[i])));
    const auto bits = rx::gsm::viterbi(d->soft);
    CHECK(bits == c["bits"].get<std::vector<int>>());
    const std::vector<int> b25(bits.begin(), bits.begin() + 25), p10(bits.begin() + 25, bits.begin() + 35);
    CHECK(rx::gsm::crc10_ok(b25, p10) == c["crc_ok"].get<bool>());
    decoded += c["crc_ok"].get<bool>();
  }
  CHECK(decoded >= 3);  // 12, 3 and 0 dB in-band decode; -3 dB: sync only; -8 dB: no FCCH
}
