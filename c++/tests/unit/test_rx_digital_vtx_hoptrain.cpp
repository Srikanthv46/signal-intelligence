// receivers/digital_vtx/hoptrain against python receivers.digital_vtx.hoptrain
// (tests/vectors/digital_vtx/gen_hoptrain.py): gate, refine, refine_all, _period and hop_trains.
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>
#include <string>

#include "receivers/digital_vtx/hoptrain.hpp"

using namespace si;
using namespace si::rx::digital_vtx::hoptrain;

namespace {

const Json& ref() {
  static const Json r = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/digital_vtx/hoptrain_ref.json");
    REQUIRE(f.good());
    return Json::parse(f);
  }();
  return r;
}

const cfvec& crop() {
  static const cfvec x = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/digital_vtx/hoptrain.cf32", std::ios::binary | std::ios::ate);
    REQUIRE(f.good());
    cfvec v(static_cast<size_t>(f.tellg()) / sizeof(cf));
    f.seekg(0);
    f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(cf)));
    return v;
  }();
  return x;
}

HBox box(const Json& j) { return {j[0], j[1], j[2], j[3], j[4]}; }
std::vector<HBox> boxes(const Json& j) {
  std::vector<HBox> v;
  for (const auto& b : j) v.push_back(box(b));
  return v;
}

// times to 0.5 us, edges to 1 kHz, SNR to 0.05 dB: single-precision envelope vs python's
void same(const std::vector<HBox>& got, const Json& want) {
  REQUIRE(got.size() == want.size());
  for (size_t i = 0; i < got.size(); ++i) {
    CHECK(std::fabs(got[i].t0 - want[i][0].get<double>()) < 0.5e-6);
    CHECK(std::fabs(got[i].t1 - want[i][1].get<double>()) < 0.5e-6);
    CHECK(std::fabs(got[i].f0 - want[i][2].get<double>()) < 1e3);
    CHECK(std::fabs(got[i].f1 - want[i][3].get<double>()) < 1e3);
    CHECK(std::fabs(got[i].snr - want[i][4].get<double>()) < 0.05);
  }
}

}  // namespace

TEST_CASE("hoptrain: gate") { same(gate(boxes(ref()["coarse"])), ref()["gated"]); }

TEST_CASE("hoptrain: refine splits merged boxes") {
  const double fs = ref()["fs"], fc = ref()["fc"];
  for (const auto& c : ref()["refine"]) {
    CAPTURE(c["box"].dump());
    same(refine(crop(), fs, fc, box(c["box"])), c["out"]);
  }
  std::vector<HBox> bs;
  for (const auto& c : ref()["refine"]) bs.push_back(box(c["box"]));
  same(refine_all(crop(), fs, fc, bs), ref()["refine_all"]);
}

TEST_CASE("hoptrain: period lattice") {
  for (const auto& c : ref()["period"]) {
    const auto [T, fit] = period(c["starts"].get<dvec>());
    CHECK(fit == doctest::Approx(c["out"][1].get<double>()));
    REQUIRE(T.has_value() == !c["out"][0].is_null());
    if (T) CHECK(*T == doctest::Approx(c["out"][0].get<double>()).epsilon(1e-12));
  }
}

TEST_CASE("hoptrain: trains") {
  const auto tr = hop_trains(boxes(ref()["refined_full"]), ref()["duration"]);
  const Json& want = ref()["trains"];
  REQUIRE(tr.size() == want.size());
  for (size_t i = 0; i < tr.size(); ++i) {
    CHECK(tr[i].bw_mhz == want[i]["bw_mhz"].get<double>());
    CHECK(tr[i].on_us == want[i]["on_us"].get<double>());
    CHECK(tr[i].period_ms.has_value() == !want[i]["period_ms"].is_null());
    if (tr[i].period_ms) CHECK(*tr[i].period_ms == want[i]["period_ms"].get<double>());
    CHECK(tr[i].lattice_fit == want[i]["lattice_fit"].get<double>());
    CHECK(tr[i].n_channels == want[i]["n_channels"].get<int>());
    CHECK(tr[i].channels_mhz == want[i]["channels_mhz"].get<dvec>());
    CHECK(tr[i].bursts.size() == want[i]["bursts"].size());
  }
}

TEST_CASE("hoptrain: unknown_train_ok (PLAN I3) == python") {
  Train t;
  t.bursts.assign(8, HBox{});
  t.n_channels = 4;
  t.lattice_fit = 0.9;
  t.bw_mhz = 2.0;
  t.period_ms = 3.7;
  CHECK(unknown_train_ok(t));
  Train a = t;
  a.bursts.assign(5, HBox{});
  CHECK_FALSE(unknown_train_ok(a));            // too few hops
  a = t;
  a.n_channels = 2;
  CHECK_FALSE(unknown_train_ok(a));            // two channels: may be two bursty carriers
  a = t;
  a.lattice_fit = 0.75;
  CHECK_FALSE(unknown_train_ok(a));
  a = t;
  a.period_ms.reset();
  CHECK_FALSE(unknown_train_ok(a));
  a = t;
  a.bw_mhz = 1.0;
  a.period_ms = 1.25;
  CHECK_FALSE(unknown_train_ok(a));            // Bluetooth slot lattice
  a.bw_mhz = 2.0;
  CHECK(unknown_train_ok(a));                  // wider than Bluetooth
}
