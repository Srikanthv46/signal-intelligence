// receivers/wifi low-SNR work (2026-12-23): channel smoothing, pilot CPE smoothing, the FFT-domain baseband plan,
// the 802.11b SYNC m-sequence metric, and the weak-preamble / 1 dB OFDM scenes, against vectors written by the
// Python receiver (tests/vectors/wifi_lowsnr/gen_wifi_lowsnr.py).
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>
#include <sstream>
#include <string>

#include "core/signal.hpp"
#include "receivers/wifi/dsss.hpp"
#include "receivers/wifi/ofdm_report.hpp"
#include "receivers/wifi/ofdm_rx.hpp"
#include "receivers/wifi/payload.hpp"

using namespace si;
using namespace si::rx::wifi;

namespace {

std::string vpath(const std::string& name) { return std::string(SI_TESTVEC) + "/wifi_lowsnr/" + name; }

Json ljson(const std::string& name) {
  std::ifstream f(vpath(name));
  REQUIRE_MESSAGE(f.good(), "missing vector " << name << " (run tests/vectors/wifi_lowsnr/gen_wifi_lowsnr.py)");
  std::stringstream ss;
  ss << f.rdbuf();
  return Json::parse(ss.str());
}

cfvec lcf32(const std::string& name) {
  std::ifstream f(vpath(name), std::ios::binary | std::ios::ate);
  REQUIRE_MESSAGE(f.good(), "missing vector " << name);
  const auto bytes = static_cast<size_t>(f.tellg());
  cfvec v(bytes / sizeof(cf));
  f.seekg(0);
  f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(cf)));
  return v;
}

cdvec cv(const Json& j) {
  cdvec v;
  for (const auto& p : j) v.push_back({p[0].get<double>(), p[1].get<double>()});
  return v;
}

std::vector<int> used_sc() {
  std::vector<int> sc;
  for (int k = -26; k <= 26; ++k)
    if (k != 0) sc.push_back(k);
  return sc;
}

size_t bin(int k) { return static_cast<size_t>((k + 64) % 64); }

void close(const cd& a, const cd& b, double tol = 1e-9) {
  CHECK(std::abs(a - b) <= tol * (1 + std::abs(b)));
}

}  // namespace

TEST_CASE("wifi lowsnr: smooth_h matches python") {
  const Json v = ljson("blocks.json");
  for (const auto& c : v["smooth_h"]) {
    const std::vector<int> sc = c.contains("sc") ? c["sc"].get<std::vector<int>>() : used_sc();
    const cdvec h = cv(c["H"]), exp = cv(c["out"]);
    cdvec H(64, cd(INFINITY, 0));
    for (size_t i = 0; i < sc.size(); ++i) H[bin(sc[i])] = h[i];
    const auto [Hs, w] = ofdm::smooth_h(H, sc, c["sigma2"].get<double>());
    CHECK(w == c["w"].get<int>());
    for (size_t i = 0; i < sc.size(); ++i) close(Hs[bin(sc[i])], exp[i]);
  }
}

TEST_CASE("wifi lowsnr: smooth_cpe matches python") {
  const Json v = ljson("blocks.json");
  for (const auto& c : v["smooth_cpe"]) {
    const cdvec got = payload::smooth_cpe(cv(c["c"]), c["snr_lin"].get<double>()), exp = cv(c["out"]);
    REQUIRE(got.size() == exp.size());
    for (size_t i = 0; i < got.size(); ++i) close(got[i], exp[i]);
  }
}

TEST_CASE("wifi lowsnr: fast_plan matches python") {
  const Json v = ljson("blocks.json");
  for (const auto& c : v["fast_plan"]) {
    const auto p = ofdm::fast_plan(c["n"].get<int64_t>(), c["fs"].get<double>());
    CAPTURE(c.dump());
    if (c["plan"].is_null()) {
      CHECK(!p);
      continue;
    }
    REQUIRE(p);
    CHECK(p->m1 == c["plan"][0].get<int64_t>());
    CHECK(p->u == c["plan"][1].get<int>());
    CHECK(p->d == c["plan"][2].get<int>());
  }
}

TEST_CASE("wifi lowsnr: DSSS SYNC metric matches python") {
  const Json v = ljson("blocks.json");
  for (const auto& c : v["sync_metric"]) {
    const auto h = dsss::sync_metric(cv(c["s"]));
    CHECK(h.metric == doctest::Approx(c["metric"].get<double>()).epsilon(1e-9));
    CHECK(h.w == c["w"].get<int>());
    CHECK(h.k == c["k"].get<int64_t>());
  }
}

TEST_CASE("wifi lowsnr: DSSS weak preambles at -12 dB") {
  const Json v = ljson("dsss_weak.json");
  const cfvec x = lcf32("dsss_weak.cf32");
  const double fs = v["fs"].get<double>(), fc = v["fc"].get<double>();
  const Channelizer chz(x, fs, fc);
  const auto wp = dsss::weak_preambles(chz.slice(2437e6, 11e6, dsss::kFs).y);
  REQUIRE(wp.size() == v["weak_ch6"].size());
  for (size_t i = 0; i < wp.size(); ++i) {
    const Json& e = v["weak_ch6"][i];
    CHECK(wp[i].a == e["a"].get<int64_t>());
    CHECK(wp[i].b == e["b"].get<int64_t>());
    CHECK(wp[i].ratio == doctest::Approx(e["ratio"].get<double>()).epsilon(1e-9));
    CHECK(wp[i].metric == doctest::Approx(e["metric"].get<double>()).epsilon(1e-12));
    CHECK(wp[i].w == e["w"].get<int>());
  }
  const auto res = dsss::scan(chz, fc, fs);
  CHECK(res.ppdus.size() == v["n_ppdus"].get<size_t>());
  const Json got = res.preambles;
  CHECK_MESSAGE(got == v["preambles"], got.dump() << " vs " << v["preambles"].dump());
  CHECK(res.preambles.size() >= 3u);
}

TEST_CASE("wifi lowsnr: OFDM 6 Mb/s at 1 dB") {
  const Json v = ljson("ofdm_weak.json");
  const cfvec x = lcf32("ofdm_weak.cf32");
  const double fs = v["fs"].get<double>(), fc = v["fc"].get<double>();
  std::vector<ofdm::Channel> chans;
  for (const auto& c : ofdm::channel_plan(fc, fs, 60e6))
    if (c.name == "2g6") chans.push_back(c);
  REQUIRE(chans.size() == 1);
  ofdm::WifiDetector det(fs, fc, {}, chans);
  const auto pk = det.run(x, 1);
  const Json& exp = v["packets"];
  REQUIRE(pk.size() == exp.size());
  CHECK(det.n_rejects() == v["n_rejects"].get<size_t>());
  for (size_t i = 0; i < pk.size(); ++i) {
    const Json& e = exp[i];
    CAPTURE(i);
    CHECK(pk[i].start_sample == e["start_sample"].get<int64_t>());
    CHECK(pk[i].lsig_rate_mbps == e["lsig_rate_mbps"].get<int>());
    CHECK(pk[i].lsig_length == e["lsig_length"].get<int>());
    CHECK(pk[i].snr_db == doctest::Approx(e["snr_db"].get<double>()).epsilon(1e-6));
    CHECK(pk[i].cfo_khz == doctest::Approx(e["cfo_khz"].get<double>()).epsilon(1e-6));
    CHECK(pk[i].lsig_bit_agreement == doctest::Approx(e["lsig_bit_agreement"].get<double>()).epsilon(1e-9));
  }
  const auto recs = ofdm_report::records(pk, fs, 20e6, false, 1);
  REQUIRE(recs.size() == v["fcs_ok"].size());
  for (size_t i = 0; i < recs.size(); ++i) CHECK(recs[i].value("fcs_ok", false) == v["fcs_ok"][i].get<bool>());
}

#include "io/sigmf.hpp"
// Real capture (testdata/D_20251119-183758, fc 2420 MHz): channel 2g8 is partial (erased subcarriers). Python finds one
// weak 6 Mb/s PPDU there (STF 0.47, 6.2 dB) and rejects a DSSS plateau decoding as "54 Mb/s, CFO 261 kHz" with the
// weak-plateau CFO gate. Guards two 2026-12-23 port bugs: an erased subcarrier must not end the candidate (inner-loop
// continue), and the gate must match Python.
TEST_CASE("wifi lowsnr: weak PPDU on a partial channel (D_20251119-183758, 2g8)") {
  const std::string path = std::string(SI_TESTDATA) + "/D_20251119-183758";
  std::ifstream probe(path + "/D_20251119-183758.sigmf-meta");
  if (!probe.good()) {
    MESSAGE("testdata D_20251119-183758 not present: skipped");
    return;
  }
  const auto cap = load_sigmf(path);
  const cfvec& x = cap.iq();
  std::vector<ofdm::Channel> chans;
  for (const auto& c : ofdm::channel_plan(cap.fc, cap.fs, 60e6))
    if (c.name == "2g8") chans.push_back(c);
  REQUIRE(chans.size() == 1);
  const Channelizer chz(x, cap.fs, cap.fc);
  ofdm::WifiDetector det(cap.fs, cap.fc, {}, chans);
  const auto pk = det.run(x, 1, &chz.X());
  REQUIRE(pk.size() == 1);
  CHECK(pk[0].start_us == doctest::Approx(7676.058).epsilon(1e-9));
  CHECK(pk[0].lsig_rate_mbps == 6);
  CHECK(pk[0].lsig_length == 14);
  CHECK(pk[0].cfo_khz == doctest::Approx(9.33).epsilon(1e-9));
  CHECK(det.n_rejects() == 2u);
}
