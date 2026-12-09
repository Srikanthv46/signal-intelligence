// receivers/digital_vtx sync fingerprint against python receivers.digital_vtx.sync / catalog.sync_match
// (tests/vectors/digital_vtx/gen_sync.py): DJI O4, O4 cut by the capture edge, O2, O4+, O4 at 0 dB and O4 through a
// frame-timing jump (synthetic links).
#include <doctest/doctest.h>

#include <fstream>
#include <string>

#include "receivers/digital_vtx/blind.hpp"
#include "receivers/digital_vtx/catalog.hpp"
#include "receivers/digital_vtx/sync.hpp"

using namespace si;
using namespace si::rx::digital_vtx;

namespace {

const Json& sync_ref() {
  static const Json r = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/digital_vtx/sync_ref.json");
    REQUIRE(f.good());
    return Json::parse(f);
  }();
  return r;
}

cdvec load(const std::string& name) {
  std::ifstream f(std::string(SI_TESTVEC) + "/digital_vtx/sync_" + name + ".cf32", std::ios::binary | std::ios::ate);
  REQUIRE(f.good());
  cfvec v(static_cast<size_t>(f.tellg()) / sizeof(cf));
  f.seekg(0);
  f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(cf)));
  cdvec y(v.size());
  for (size_t i = 0; i < v.size(); ++i) y[i] = cd(v[i].real(), v[i].imag());
  return y;
}

}  // namespace

TEST_CASE("digital_vtx sync: fingerprint and sync_match match python on synthetic DJI links") {
  for (const char* name : {"o4", "o4_cut", "o2", "o4plus", "o4_low", "o4_jump"}) {
    CAPTURE(name);
    const Json& R = sync_ref()[name];
    std::vector<blind::Run> runs;
    for (const auto& r : R["runs"]) runs.push_back({r[0].get<double>(), r[1].get<double>(), r[2].get<int64_t>()});
    const std::optional<double> frame = R["frame_s"].is_null() ? std::nullopt : std::optional<double>(R["frame_s"].get<double>());
    const Json fp = sync::fingerprint(load(name), R["fs"].get<double>(), R["tu"].get<double>(), R["ts"].get<double>(),
                                      R["bw"].get<double>(), runs, frame);
    INFO("c++ " << fp.dump() << "\npython " << R["fingerprint"].dump());
    CHECK(fp == R["fingerprint"]);
    const Json sid = catalog::sync_match(fp["sequences"], 1e-3 / R["tu"].get<double>());
    INFO("c++ " << sid.dump() << "\npython " << R["system_id"].dump());
    CHECK(sid == R["system_id"]);
  }
}

TEST_CASE("digital_vtx sync: sync_match cadence rules match python (weak O2 slots, O4+ lead, no cadence)") {
  for (const auto& [name, C] : sync_ref()["catalog_cases"].items()) {
    CAPTURE(name);
    const Json sid = catalog::sync_match(C["sequences"], C["scs_khz"].get<double>());
    INFO("c++ " << sid.dump() << "\npython " << C["system_id"].dump());
    CHECK(sid == C["system_id"]);
  }
}
