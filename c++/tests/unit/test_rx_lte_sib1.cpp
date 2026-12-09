// receivers/lte PBCH / MIB and SIB1 against the Python receiver (tests/vectors/lte/gen_sib1.py): stage checks
// on fixed inputs (CRC, tail-biting Viterbi, rate recovery, turbo, resource allocation, DCI, REGs, UPER, network
// checks) and end to end on synthetic LTE downlinks (MIB + SIB1, 1 / 2 / 4 ports, FDD / TDD, DCI 1A / 1C).
#include <doctest/doctest.h>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>

#include "core/dsp.hpp"
#include "receivers/lte/cellsearch.hpp"
#include "receivers/lte/network.hpp"
#include "receivers/lte/pbch.hpp"
#include "receivers/lte/sib1.hpp"

using namespace si;
using namespace si::rx::lte;

namespace {

const Json& vec() {
  static const Json j = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/lte/sib1.json");
    REQUIRE_MESSAGE(f.good(), "missing tests/vectors/lte/sib1.json (run gen_sib1.py)");
    return Json::parse(f);
  }();
  return j;
}

std::shared_ptr<const cfvec> load_ci16(const std::string& name) {
  std::ifstream f(std::string(SI_TESTVEC) + "/lte/sib1_" + name + ".ci16", std::ios::binary | std::ios::ate);
  REQUIRE(f.good());
  const auto n = static_cast<size_t>(f.tellg()) / 4;
  std::vector<int16_t> q(2 * n);
  f.seekg(0);
  f.read(reinterpret_cast<char*>(q.data()), static_cast<std::streamsize>(q.size() * 2));
  auto v = std::make_shared<cfvec>(n);
  for (size_t i = 0; i < n; ++i) (*v)[i] = cf(static_cast<float>(q[2 * i]), static_cast<float>(q[2 * i + 1]));
  return v;
}

pbch::Bits bits_of(const Json& j) {
  pbch::Bits b;
  for (const auto& x : j) b.push_back(static_cast<int8_t>(x.get<int>()));
  return b;
}
dvec dvec_of(const Json& j) {
  dvec v;
  for (const auto& x : j) v.push_back(x.get<double>());
  return v;
}
template <class T>
std::vector<int64_t> ivec_of(const T& v) {
  return std::vector<int64_t>(v.begin(), v.end());
}

bool close(double a, double b, double rel) { return std::fabs(a - b) <= rel * std::max(1.0, std::fabs(b)); }

Cell cell_of(const Json& c) {
  Cell out;
  out.raster_hz = c["raster_hz"];
  out.carrier_hz = c["carrier_hz"];
  out.pss_z = c["pss_z"];
  out.pss_isolation = c["pss_isolation"];
  out.nid2 = c["nid2"];
  for (const auto& x : c["inst"]) out.inst.emplace_back(x[0].get<int64_t>(), x[1].get<int64_t>());
  out.sss_ok = c["sss_ok"];
  out.phase = c["phase"];
  out.err_hz = c["err_hz"];
  SssResult s;
  s.duplex = c["sss"]["duplex"];
  s.cp = c["sss"]["cp"];
  s.nid1 = c["sss"]["nid1"];
  s.parity = c["sss"]["parity"];
  s.n = c["sss"]["n"];
  s.z = c["sss"]["z"];
  s.z2 = c["sss"]["z2"];
  out.sss = s;
  return out;
}

void check_grid(pbch::Grid& g, const Json& r, const std::string& what) {
  INFO(what);
  CHECK(close(g.tim.t_frame0, r["t_frame0"].get<double>(), 1e-9));
  CHECK(close(g.tim.clock, r["clock"].get<double>(), 1e-12));
  CHECK(std::fabs(g.tim.cfo_hz - r["cfo_hz"].get<double>()) < 1e-3);
  CHECK(g.f0 == r["f0"].get<int>());
  CHECK(g.nF == r["nF"].get<int>());
  const auto vs = g.subframes({0, 5});
  REQUIRE(vs.size() == r["valid"].size());
  for (size_t i = 0; i < vs.size(); ++i) {
    CHECK(vs[i].first == r["valid"][i][0].get<int>());
    CHECK(vs[i].second == r["valid"][i][1].get<int>());
    double e = 0;
    for (int l = 0; l < g.nsym; ++l)
      for (int k = 0; k < g.n_sc; ++k) {
        const cf y = g.Yp(vs[i].first, vs[i].second, l)[k];
        e += static_cast<double>(y.real()) * y.real() + static_cast<double>(y.imag()) * y.imag();
      }
    CHECK(close(e, r["energy"][std::to_string(vs[i].first) + "," + std::to_string(vs[i].second)].get<double>(), 1e-5));
  }
  const cf* y0 = g.Yp(vs[0].first, vs[0].second, 0);
  double worst = 0, mx = 0;
  for (int k = 0; k < 24; ++k) {
    const cd ref(r["Y_first"][k][0].get<double>(), r["Y_first"][k][1].get<double>());
    worst = std::max(worst, std::abs(cd(y0[k].real(), y0[k].imag()) - ref));
    mx = std::max(mx, std::abs(ref));
  }
  CHECK(worst <= 1e-5 * mx);
}

}  // namespace

TEST_CASE("lte sib1: CRC, tail-biting Viterbi, rate recovery and BCH equal Python") {
  const auto& st = vec()["stages"];
  for (const auto& c : st["crc"]) CHECK(pbch::crc_bits(bits_of(c["bits"]), c["name"]) == bits_of(c["crc"]));
  for (const auto& v : st["viterbi"]) {
    const int K = v["K"];
    CHECK(ivec_of(pbch::subblock_perm(K)) == v["perm"].get<std::vector<int64_t>>());
    const auto enc = pbch::cc_encode(bits_of(v["a"]));
    CHECK(ivec_of(enc.data) == v["enc"].get<std::vector<int64_t>>());
    const dvec llr = dvec_of(v["llr"]);
    const dmat d3 = pbch::cc_rate_recover(llr.data(), llr.size(), K);
    const dvec ref = dvec_of(v["d3"]);
    double worst = 0;
    for (size_t i = 0; i < ref.size(); ++i) worst = std::max(worst, std::fabs(d3.data[i] - ref[i]));
    CHECK(worst == 0.0);
    CHECK(pbch::viterbi_tb(d3) == bits_of(v["dec"]));
  }
  for (const auto& b : st["bch"]) {
    dmat d3(3, 40);
    d3.data = dvec_of(b["d3"]);
    const auto res = pbch::try_bch_soft(d3, b["P"]);
    if (b["res"].is_null()) {
      CHECK(!res);
      continue;
    }
    REQUIRE(res);
    CHECK(res->mib_bits == b["res"]["mib_bits"].get<std::string>());
    CHECK(res->phich_resource == b["res"]["phich_resource"].get<std::string>());
    CHECK(res->phich_duration == b["res"]["phich_duration"].get<std::string>());
    CHECK(res->sfn_msb8 == b["res"]["sfn_msb8"].get<int>());
    CHECK(res->coded_bit_agreement == b["res"]["coded_bit_agreement"].get<double>());
  }
}

TEST_CASE("lte sib1: turbo max-log-MAP, decoder and rate matching equal Python") {
  const auto& st = vec()["stages"];
  for (const auto& m : st["maxlog"]) {
    const dvec ts = dvec_of(m["ts"]), tp = dvec_of(m["tp"]);
    const dvec out = sib1::maxlog_map(dvec_of(m["ls"]), dvec_of(m["lp"]), dvec_of(m["la"]), ts.data(), tp.data());
    const dvec ref = dvec_of(m["out"]);
    REQUIRE(out.size() == ref.size());
    double worst = 0;
    for (size_t i = 0; i < ref.size(); ++i) worst = std::max(worst, std::fabs(out[i] - ref[i]));
    CHECK(worst == 0.0);
  }
  for (const auto& t : st["turbo"]) {
    const int K = t["K"], F = t["F"], tbs = t["tbs"];
    CHECK(sib1::code_block_params(tbs) == std::make_pair(K, F));
    CHECK(ivec_of(sib1::qpp(K)) == t["qpp"].get<std::vector<int64_t>>());
    CHECK(ivec_of(sib1::turbo_rm_index(K, t["E"], t["rv"], F)) == t["idx"].get<std::vector<int64_t>>());
    dmat d(3, K + 4);
    d.data = dvec_of(t["d"]);
    auto crc = [&](const pbch::Bits& b) {
      const auto c = pbch::crc_bits(b.data() + F, tbs, "24A");
      return std::equal(c.begin(), c.end(), b.begin() + F + tbs);
    };
    const auto o = sib1::turbo_decode(d, K, F, 8, crc);
    CHECK(o.bits == bits_of(t["bits"]));
    CHECK(o.iterations == t["it"].get<int>());
    CHECK(o.crc_ok == t["ok"].get<bool>());
    CHECK(sib1::turbo_decode(d, K, F, 2).bits == bits_of(t["bits_nc"]));
  }
  for (const auto& r : st["rm"])
    CHECK(ivec_of(sib1::turbo_rm_index(r["K"], r["E"], r["rv"], r["F"])) == r["idx"].get<std::vector<int64_t>>());
  for (int s = 0; s < 40; ++s) CHECK(sib1::sib1_rv(s) == st["sib1_rv"][s].get<int>());
}

TEST_CASE("lte sib1: resource allocation, DCI parsing and REG maps equal Python") {
  const auto& st = vec()["stages"];
  for (const auto& r : st["ra"]) {
    const int n = r["n_rb"];
    const bool gap2 = r["gap2"];
    CHECK(sib1::vrb_count(n, 1, gap2) == r["nvrb"].get<int>());
    std::vector<int64_t> v;
    for (int i = 0; i < r["nvrb"].get<int>(); ++i) v.push_back(i);
    const auto [p0, p1] = sib1::vrb_to_prb(v, n, 1, gap2);
    CHECK(p0 == r["p0"].get<std::vector<int64_t>>());
    CHECK(p1 == r["p1"].get<std::vector<int64_t>>());
    for (const char* d : {"FDD", "TDD"}) {
      const auto s = sib1::dci_sizes(n, d);
      CHECK(s.first == r["dci_sizes"][d][0].get<int>());
      CHECK(s.second == r["dci_sizes"][d][1].get<int>());
    }
  }
  for (const auto& d : st["dci"]) {
    const Json f = d["fmt"] == "1A" ? sib1::parse_1a(bits_of(d["bits"]), d["n_rb"], d["duplex"])
                                    : sib1::parse_1c(bits_of(d["bits"]), d["n_rb"]);
    CHECK(f.dump() == d["f"].dump());
  }
  for (const auto& r : st["regs"]) {
    const int n = r["n_rb"], pci = r["pci"], P = r["P"];
    CHECK(sib1::pcfich_regs(n, pci) == r["pcfich"].get<std::vector<int>>());
    const auto ph = sib1::phich_regs(n, pci, r["ng"], r["duration"], "normal", P, 1);
    Json phj = Json::array();
    for (const auto& [l, k] : ph) phj.push_back({l, k});
    CHECK(phj == r["phich"]);
    Json pd = Json::array();
    for (const auto& [l, k] : sib1::pdcch_regs(n, pci, r["n_sym"], P, "normal", ph)) pd.push_back({l, k});
    CHECK(pd == r["pdcch"]);
  }
}

TEST_CASE("lte sib1: UPER SIB1 parser and network checks equal Python") {
  const auto& st = vec()["stages"];
  for (const auto& p : st["parse_sib1"]) {
    INFO(p["hex"].get<std::string>());
    if (p.contains("error")) {
      bool threw = false;
      try {
        sib1::parse_sib1(bits_of(p["bits"]));
      } catch (const std::exception& e) {
        threw = true;
        CHECK(std::string(e.what()) == p["error"].get<std::string>());
      }
      CHECK(threw);
    } else {
      CHECK(sib1::parse_sib1(bits_of(p["bits"])).dump() == p["out"].dump());
    }
  }
  CHECK(sib1::parse_sib1(bits_of(st["encode_parse"]["bits"])).dump() == st["encode_parse"]["out"].dump());
  for (const auto& n : st["network"]) {
    const std::optional<std::string> band =
        n["band"].is_null() ? std::nullopt : std::optional<std::string>(n["band"].get<std::string>());
    CHECK(network::checks(n["sib1"], band).dump() == n["checks"].dump());
    const Json& pl = n["sib1"].contains("plmn_identity_list") ? n["sib1"]["plmn_identity_list"] : Json();
    const Json p0 = pl.is_array() && !pl.empty() ? pl[0] : Json::object();
    const auto op = network::operator_of(p0.contains("mcc") ? p0["mcc"] : Json(), p0.contains("mnc") ? p0["mnc"] : Json());
    CHECK((op ? Json(*op) : Json(nullptr)) == n["operator"]);
  }
}

TEST_CASE("lte sib1: MIB and SIB1 end to end on synthetic downlinks equal Python") {
  using Clk = std::chrono::steady_clock;
  for (const auto& cs : vec()["cases"]) {
    const std::string name = cs["name"];
    INFO(name);
    const auto x = load_ci16(name);
    REQUIRE(x->size() == cs["n"].get<size_t>());
    const double fs = cs["fs"], fc = cs["fc"];
    const Channelizer ch(*x, fs, fc);
    // cell search gives the same cell as Python
    Signal sig;
    sig.f0 = cs["sig"][0];
    sig.f1 = cs["sig"][1];
    const auto cells = search_cells(ch, sig, cs["ppm_rx"].get<double>(), nullptr, true, true);
    const Cell cell = cell_of(cs["cell"]);
    bool found = false;
    for (const auto& c : cells)
      if (c.sss && 3 * c.sss->nid1 + c.nid2 == cs["truth"]["pci"].get<int>()) {
        found = true;
        CHECK(c.carrier_hz == cell.carrier_hz);
        CHECK(c.inst == cell.inst);
        CHECK(c.sss->parity == cell.sss->parity);
      }
    CHECK(found);
    // MIB
    auto t = Clk::now();
    pbch::Grid g6 = pbch::front_end(ch, cell);
    const double t_fe6 = std::chrono::duration<double, std::milli>(Clk::now() - t).count();
    check_grid(g6, cs["grid6"], "grid6");
    t = Clk::now();
    const auto mib = pbch::decode_mib(g6);
    const double t_mib = std::chrono::duration<double, std::milli>(Clk::now() - t).count();
    REQUIRE(mib);
    const auto& rm = cs["mib"];
    CHECK(mib->dl_bandwidth_n_rb == rm["dl_bandwidth_n_rb"].get<int>());
    CHECK(mib->n_ports == rm["n_ports"].get<int>());
    CHECK(mib->sfn == rm["sfn"].get<int>());
    CHECK(mib->frame_index == rm["frame_index"].get<int>());
    CHECK(mib->frames_combined == rm["frames_combined"].get<int>());
    CHECK(mib->sfn_frame0 == rm["sfn_frame0"].get<int>());
    CHECK(mib->phich_resource == rm["phich_resource"].get<std::string>());
    CHECK(mib->phich_duration == rm["phich_duration"].get<std::string>());
    CHECK(mib->mib_bits == rm["mib_bits"].get<std::string>());
    CHECK(mib->coded_bit_agreement == rm["coded_bit_agreement"].get<double>());
    REQUIRE(mib->frames_ok.size() == rm["frames_ok"].size());
    for (size_t i = 0; i < mib->frames_ok.size(); ++i) {
      CHECK(mib->frames_ok[i].first == rm["frames_ok"][i][0].get<int>());
      CHECK(mib->frames_ok[i].second == rm["frames_ok"][i][1].get<int>());
    }
    // SIB1 grid and per-stage values
    const bool raw = cs["raw"];
    const sib1::RawIq iq{x, fs, fc};
    pbch::Grid gs = raw ? pbch::front_end_raw(x, fs, fc, cell, mib->dl_bandwidth_n_rb, g6.tim)
                        : pbch::front_end(ch, cell, mib->dl_bandwidth_n_rb);
    check_grid(gs, cs["grid_sib"], "grid_sib");
    const auto sub = gs.subframes({5});
    REQUIRE(sub.size() == cs["stages"].size());
    for (size_t i = 0; i < sub.size(); ++i) {
      const auto& sr = cs["stages"][i];
      const auto [fi, sf] = sub[i];
      std::vector<cfmat> Hs;
      for (int p = 0; p < mib->n_ports; ++p) Hs.push_back(gs.channel(fi, sf, p));
      double worst = 0, mx = 0;
      for (int k = 0; k < 12; ++k) {
        const cd ref(sr["H0_first"][k][0].get<double>(), sr["H0_first"][k][1].get<double>());
        worst = std::max(worst, std::abs(cd(Hs[0](0, k).real(), Hs[0](0, k).imag()) - ref));
        mx = std::max(mx, std::abs(ref));
      }
      CHECK(worst <= 1e-5 * mx);
      CHECK(std::fabs(gs.crs_snr_db(fi, sf) - sr["crs_snr_db"].get<double>()) < 1e-6);
      const auto c = sib1::cfi(gs, fi, sf, Hs, mib->n_ports);
      CHECK(c.cfi == sr["cfi"].get<int>());
      for (int q = 0; q < 3; ++q) CHECK(close(c.scores[q], sr["scores"][q].get<double>(), 1e-6));
      CHECK(close(c.margin, sr["margin"].get<double>(), 1e-6));
      const auto ph = sib1::phich_regs(gs.n_rb, gs.tim.pci, mib->phich_resource, mib->phich_duration, gs.cp,
                                       mib->n_ports, 1);
      const auto [llr, n_cce] =
          sib1::pdcch_llr(gs, fi, sf, Hs, mib->n_ports, c.cfi + (gs.n_rb <= 10 ? 1 : 0), ph);
      CHECK(n_cce == sr["n_cce"].get<int>());
      double wl = 0, as = 0, ml = 0;
      for (size_t k = 0; k < 64; ++k) {
        wl = std::max(wl, std::fabs(llr[k] - sr["pdcch_llr_head"][k].get<double>()));
        ml = std::max(ml, std::fabs(sr["pdcch_llr_head"][k].get<double>()));
      }
      for (double v : llr) as += std::fabs(v);
      CHECK(wl <= 1e-5 * ml);
      CHECK(close(as, sr["pdcch_llr_abs_sum"].get<double>(), 1e-6));
    }
    // decode_sib1 as the plugin calls it
    t = Clk::now();
    const auto r = sib1::decode_sib1(ch, cell, *mib, &g6, nullptr, raw ? &iq : nullptr);
    const double t_sib = std::chrono::duration<double, std::milli>(Clk::now() - t).count();
    const auto& rr = cs["sib1_result"];
    REQUIRE(r.occasions.size() == rr["occasions"].size());
    for (size_t i = 0; i < r.occasions.size(); ++i) {
      Json a = r.occasions[i].f, b = rr["occasions"][i];
      // floats printed to 1-3 decimals in Python: compare the rest exactly
      for (const char* k : {"crs_snr_db", "cfi_margin", "repeat_corr"}) {
        if (a.contains(k) && b.contains(k)) CHECK(std::fabs(a[k].get<double>() - b[k].get<double>()) <= 1.5e-3);
        a.erase(k);
        b.erase(k);
      }
      if (a.contains("dci") && b.contains("dci")) {
        CHECK(std::fabs(a["dci"]["dci_agreement"].get<double>() - b["dci"]["dci_agreement"].get<double>()) <= 1e-3);
        a["dci"].erase("dci_agreement");
        b["dci"].erase("dci_agreement");
      }
      CHECK(a.dump() == b.dump());
    }
    CHECK(r.combined.has_value() == rr.contains("combined"));
    REQUIRE(r.sib1);
    CHECK(r.sib1->dump() == rr["sib1"].dump());
    std::printf("[lte sib1] %-16s front end (slice, timing, grid, CFO) %.2f ms, MIB %.2f ms, SIB1 %.2f ms "
                "(grid %.2f, chest %.2f, PCFICH %.2f, PDCCH %.2f, PDSCH %.2f)\n",
                name.c_str(), t_fe6, t_mib, t_sib, r.t_fe_ms, r.t_chest_ms, r.t_pcfich_ms, r.t_pdcch_ms, r.t_pdsch_ms);
  }
}
