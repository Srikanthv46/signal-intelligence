// receivers/digital_vtx blind_hops (+ core ofdm15k_scan stats_exclude) against python (tests/vectors/digital_vtx/
// gen_hops.py): a strong 15 kHz CP-OFDM link beside weaker 15 kHz 4.4 MHz hops (the DJI O4+ video + RC uplink case,
// bench 2026-11-27, LIVE_DJI_O4PLUS_MINI5PRO_5770MHz).
#include <doctest/doctest.h>

#include <fstream>
#include <string>

#include "core/fft.hpp"
#include "core/ofdm15k.hpp"
#include "receivers/digital_vtx/blind.hpp"
#include "receivers/digital_vtx/detector.hpp"

using namespace si;
using namespace si::rx::digital_vtx;

namespace {

const Json& href() {
  static const Json r = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/digital_vtx/hops_ref.json");
    REQUIRE(f.good());
    return Json::parse(f);
  }();
  return r;
}

const cdvec& hspectrum() {
  static const cdvec X = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/digital_vtx/hops.cf32", std::ios::binary | std::ios::ate);
    REQUIRE(f.good());
    cfvec v(static_cast<size_t>(f.tellg()) / sizeof(cf));
    f.seekg(0);
    f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(cf)));
    cdvec xd(v.begin(), v.end());
    return fft::fft(xd);
  }();
  return X;
}

blind::Slicer hslicer() {
  return [](double f, double h, double r, double* o) { return detail::slice(hspectrum(), href()["fs"], f, h, r, o); };
}

}  // namespace

TEST_CASE("digital_vtx hops: scan statistics without the link bands == python") {
  const Json& s = href()["scan"];
  const double usable = href()["usable"];
  const ofdm15k::Slicer ch = [](double f, double h, double r) { return hslicer()(f, h, r, nullptr); };
  const ofdm15k::Profile prof{"hop", s["ofs"].get<double>(), s["N"].get<size_t>(), s["cp"].get<size_t>(),
                              s["W"].get<double>(), s["W"].get<double>() / 2};
  for (const char* name : {"none", "links", "all"}) {
    CAPTURE(name);
    std::vector<std::pair<double, double>> ex;
    for (const auto& e : s[name]["exclude"]) ex.emplace_back(e[0].get<double>(), e[1].get<double>());
    const auto sc = ofdm15k::ofdm15k_scan(ch, {prof}, 0.25e-3, 5.0, usable, ex);
    CHECK(sc.stats.at("hop").median == doctest::Approx(s[name]["median"].get<double>()).epsilon(1e-9));
    CHECK(sc.stats.at("hop").sigma == doctest::Approx(s[name]["sigma"].get<double>()).epsilon(1e-9));
    REQUIRE(sc.hits.size() == s[name]["hits"].size());
    for (size_t i = 0; i < sc.hits.size(); ++i) {
      CHECK(sc.hits[i].f_off == doctest::Approx(s[name]["hits"][i][0].get<double>()).epsilon(1e-12));
      CHECK(sc.hits[i].t0_s == doctest::Approx(s[name]["hits"][i][1].get<double>()).epsilon(1e-12));
      CHECK(sc.hits[i].score == doctest::Approx(s[name]["hits"][i][2].get<double>()).epsilon(1e-9));
    }
  }
  // the exclusion lowers the threshold here; with nothing left outside it the whole grid is used
  CHECK(s["links"]["median"].get<double>() < s["none"]["median"].get<double>());
  CHECK(s["all"]["median"].get<double>() == s["none"]["median"].get<double>());
}

TEST_CASE("digital_vtx hops: blind_links + blind_hops beside a same-numerology link == python") {
  const Json& r = href();
  const double fs = r["fs"], fc = r["fc"], usable = r["usable"];
  const auto links = blind::blind_links(hslicer(), fs, fc, usable, r["noise"].get<double>());
  REQUIRE(links.size() == r["links"].size());
  for (size_t i = 0; i < links.size(); ++i) {
    CHECK(links[i].tu == doctest::Approx(r["links"][i]["tu"].get<double>()).epsilon(1e-9));
    CHECK(links[i].lo == doctest::Approx(r["links"][i]["lo"].get<double>()).epsilon(1e-9));
    CHECK(links[i].hi == doctest::Approx(r["links"][i]["hi"].get<double>()).epsilon(1e-9));
  }
  const auto hl = blind::blind_hops(hslicer(), fs, fc, usable, links);
  REQUIRE(hl.size() == r["hops"].size());
  for (size_t i = 0; i < hl.size(); ++i) {
    const Json& w = r["hops"][i];
    CHECK(hl[i].tu == doctest::Approx(w["tu"].get<double>()).epsilon(1e-9));
    CHECK(hl[i].n_channels == w["n_channels"].get<int64_t>());
    REQUIRE(hl[i].frame_s.has_value() == !w["frame_s"].is_null());
    if (hl[i].frame_s) CHECK(*hl[i].frame_s == doctest::Approx(w["frame_s"].get<double>()).epsilon(1e-9));
    CHECK(hl[i].dur_s == doctest::Approx(w["dur_s"].get<double>()).epsilon(1e-9));
    CHECK(hl[i].bw == doctest::Approx(w["bw"].get<double>()).epsilon(1e-9));
    REQUIRE(hl[i].hops.size() == w["hops"].size());
    for (size_t j = 0; j < hl[i].hops.size(); ++j) {
      const auto& h = hl[i].hops[j];
      const Json& wh = w["hops"][j];
      CAPTURE(j);
      CHECK(h.t0 == doctest::Approx(wh["t0"].get<double>()).epsilon(1e-9));
      CHECK(h.t1 == doctest::Approx(wh["t1"].get<double>()).epsilon(1e-9));
      CHECK(h.lo == doctest::Approx(wh["lo"].get<double>()).epsilon(1e-9));
      CHECK(h.hi == doctest::Approx(wh["hi"].get<double>()).epsilon(1e-9));
      CHECK(h.z == doctest::Approx(wh["z"].get<double>()).epsilon(1e-6));
      CHECK(h.contrast == doctest::Approx(wh["contrast"].get<double>()).epsilon(1e-6));
      CHECK(h.tracked == wh["tracked"].get<bool>());
    }
  }
  // the hops themselves: 3, each the whole 4.4 MHz (python test_hops_o4plus asserts the same)
  REQUIRE(hl.size() == 1);
  CHECK(hl[0].hops.size() == 3);
  for (const auto& h : hl[0].hops) CHECK(h.hi - h.lo == doctest::Approx(4.4e6).epsilon(0.12));
}
