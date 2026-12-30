// ExpressLRS link-level CRC check (rc_link/elrs crc_init / link_check / ota4_fields, detector elrs_link; bench
// 2026-12-08) vs python on tests/vectors/elrs_link (gen_elrs_link.py).
#include <doctest/doctest.h>

#include <cstdio>
#include <fstream>
#include <string>

#include "receivers/rc_link/detector.hpp"
#include "receivers/rc_link/elrs.hpp"
#include "receivers/rc_link/lora_phy.hpp"

using namespace si;
namespace E = si::rx::rc_link::elrs;

namespace {
std::vector<uint8_t> unhex(const std::string& h) {
  std::vector<uint8_t> b;
  for (size_t i = 0; i + 1 < h.size(); i += 2) b.push_back(static_cast<uint8_t>(std::stoi(h.substr(i, 2), nullptr, 16)));
  return b;
}
const Json& ref() {
  static const Json j = [] {
    std::ifstream f(std::string(SI_TESTVEC) + "/elrs_link/cases.json");
    REQUIRE_MESSAGE(f.good(), "missing tests/vectors/elrs_link/cases.json (run gen_elrs_link.py)");
    return Json::parse(f);
  }();
  return j;
}
}  // namespace

TEST_CASE("elrs link: crc_init is unique and round-trips build_packet") {
  const std::vector<uint8_t> uid = {0x9A, 0x01, 0x5C, 0x7E, 0x33, 0xC4};
  for (int nonce : {0, 7, 41, 200, 255}) {
    const auto p = E::build_packet({0x00, 0xC2, 0xC2, 0xE4, 0x24, 0x00}, nonce & 1, uid, nonce);
    const auto ci = E::crc_init(p);
    REQUIRE(ci);
    CHECK(ci->second == 14);
    CHECK(ci->first == ((((uid[4] << 8) | uid[5]) ^ (4 << 8) ^ nonce) & 0x3FFF));
  }
  for (const auto& c : ref()["crc_init"]) {
    const auto ci = E::crc_init(unhex(c["hex"]));
    REQUIRE(ci);
    CHECK(ci->first == c["out"][0].get<int>());
    CHECK(ci->second == c["out"][1].get<int>());
  }
}

TEST_CASE("elrs link: link_check and OTA4 fields == python") {
  for (const auto& c : ref()["link"]) {
    std::vector<E::LinkPacket> pk;
    for (const auto& p : c["packets"]) pk.push_back({p[0].get<double>(), p[1].get<int>(), p[2].get<int>()});
    const auto r = E::link_check(pk, 6666);
    if (c["out"].is_null()) {
      CHECK(!r);
      continue;
    }
    REQUIRE(r);
    CHECK(r->members == c["out"]["members"].get<std::vector<int>>());
    CHECK(r->nonce_offsets == c["out"]["nonce_offsets"].get<std::vector<int>>());
    CHECK(r->high == c["out"]["high"].get<int>());
    CHECK(r->bits == c["out"]["bits"].get<int>());
  }
  for (const auto& c : ref()["fields"]) CHECK(E::ota4_fields(unhex(c["hex"]), c["uplink"]).dump() == c["out"].dump());
}

namespace {
Json link_decodes(const std::string& file, const Json& cap, Json* labels, const std::string& basis = "link") {
  std::ifstream f(std::string(SI_TESTVEC) + "/elrs_link/" + file, std::ios::binary | std::ios::ate);
  REQUIRE(f);
  const size_t n = static_cast<size_t>(f.tellg()) / sizeof(cf);
  cfvec x(n);
  f.seekg(0);
  f.read(reinterpret_cast<char*>(x.data()), static_cast<std::streamsize>(n * sizeof(cf)));
  Json got = Json::array();
  for (const auto& e : rx::rc_link::detect(x, cap["fs"], cap["fc"]))
    if (e.decoded.is_object() && e.decoded.value("crc_basis", std::string()) == basis) {
      got.push_back(e.decoded);
      if (labels) labels->push_back(e.label);
    }
  return got;
}
void compare_decodes(Json got, Json want) {
  REQUIRE(got.size() == want.size());
  for (size_t i = 0; i < got.size(); ++i) {
    Json a = got[i], b = want[i];
    // carrier ppm is a float estimate: compare it within 1e-3 and the rest exactly
    auto& ra = a["link"]["radios"];
    auto& rb = b["link"]["radios"];
    REQUIRE(ra.size() == rb.size());
    for (size_t k = 0; k < ra.size(); ++k) {
      CHECK(ra[k]["carrier_ppm"].get<double>() == doctest::Approx(rb[k]["carrier_ppm"].get<double>()).epsilon(1e-3));
      ra[k]["carrier_ppm"] = nullptr;
      rb[k]["carrier_ppm"] = nullptr;
    }
    CHECK(a.dump() == b.dump());
  }
}
}  // namespace

TEST_CASE("elrs link: control / telemetry roles from the slot schedule == python") {
  for (const auto& c : ref()["roles"]) {
    const auto [roles, dens] = E::slot_roles(c["lo"].get<std::vector<int>>(), c["off"].get<std::vector<int>>(),
                                             c["groups"].get<std::vector<int>>());
    CHECK(Json(roles) == c["out"][0]);
    CHECK(Json(dens) == c["out"][1]);
  }
  CHECK(E::tlm_denom(0) == 1);
  CHECK(E::tlm_denom(7) == 2);
  CHECK(E::tlm_denom(6) == 4);
}

TEST_CASE("elrs link: dual-band 150 Hz packets in a capture are link-verified == python") {
  Json labels = Json::array();
  const Json got = link_decodes("capture.cf32", ref()["capture"], &labels);
  CHECK(labels == ref()["capture"]["labels"]);
  compare_decodes(got, ref()["capture"]["decoded"]);
}

TEST_CASE("elrs link: a SYNC packet verifies single packets and gives their roles == python") {
  compare_decodes(link_decodes("capture_sync.cf32", ref()["capture_sync"], nullptr), ref()["capture_sync"]["decoded"]);
}

TEST_CASE("elrs link: stream reassembly and CRSF frames == python") {
  for (const auto& c : ref()["crsf"]) CHECK(E::crsf_frames(unhex(c["hex"].get<std::string>())) == c["out"]);
  for (const auto& c : ref()["reassemble"]) {
    std::vector<E::Chunk> ch;
    for (const auto& x : c["chunks"]) ch.push_back({x[0].get<int>(), x[1].get<int>(), unhex(x[2].get<std::string>())});
    Json got = Json::array();
    for (const auto& m : E::reassemble(ch, 127)) {
      std::string h;
      for (uint8_t b : m.data) {
        char t[3];
        std::snprintf(t, sizeof t, "%02x", b);
        h += t;
      }
      Json o = Json::object();
      o["slot_offsets"] = m.slot_offsets;
      o["indices"] = m.indices;
      o["data"] = h;
      o["complete"] = m.complete;
      got.push_back(o);
    }
    CHECK(got == c["out"]);
  }
}

TEST_CASE("elrs link: SX1280 long-interleaving decode (lora_phy::decode_li) == python") {
  namespace LP = si::rx::rc_link::lora_phy;
  for (const auto& c : ref()["li"]) {
    const int sf = c["sf"], cw = c["cw"], n = c["n"];
    CHECK(LP::n_symbols_li(sf, n, cw) == c["n_symbols"].get<int64_t>());
    const auto d = LP::decode_li(c["vals"].get<std::vector<int64_t>>(), sf, cw, n);
    REQUIRE(d.has_value() == !c["out"].is_null());
    if (!d) continue;
    std::string h;
    for (auto b : d->payload) {
      char s[3];
      std::snprintf(s, sizeof s, "%02x", b);
      h += s;
    }
    CHECK(h == c["out"]["payload"].get<std::string>());
    CHECK(d->cr == c["out"]["cr"].get<std::string>());
    CHECK(d->fec_corrected == c["out"]["fec_corrected"].get<int>());
    CHECK(d->fec_detected_errors == c["out"]["fec_detected_errors"].get<int>());
  }
}

TEST_CASE("elrs link: 2.4 GHz dual-band 150 Hz packets (long interleaving) link-verified with roles == python") {
  Json labels = Json::array();
  const Json got = link_decodes("capture_li.cf32", ref()["capture_li"], &labels);
  CHECK(labels == ref()["capture_li"]["labels"]);
  compare_decodes(got, ref()["capture_li"]["decoded"]);
}

TEST_CASE("elrs single packets: UID5 bit 0 from the IQ polarity, slot parity + content roles == python") {
  for (const auto& c : ref()["uid5_bit0"]) {
    const Json want = c["out"];
    CHECK(E::uid5_bit0(c["mode"].get<std::string>(), c["inv"].get<bool>()) == (want.is_null() ? -1 : want.get<int>()));
  }
  for (const auto& c : ref()["single_role"]) {
    const auto p = unhex(c["hex"]);
    CHECK(E::link_stats_shaped(p) == c["ls"].get<bool>());
    const auto r = E::single_role(p, c["init"].get<int>(), c["bit0"].get<int>());
    if (c["out"].is_null()) {
      CHECK(!r);
      continue;
    }
    REQUIRE(r);
    CHECK(r->first == c["out"][0].get<std::string>());
    CHECK(r->second == c["out"][1].get<std::string>());
  }
  Json labels = Json::array();
  const Json got = link_decodes("capture_single.cf32", ref()["capture_single"], &labels, "single");
  CHECK(labels == ref()["capture_single"]["labels"]);
  compare_decodes(got, ref()["capture_single"]["decoded"]);
}

TEST_CASE("elrs: Gemini pair decoded, single-packet role and marked (python test_elrs_gemini, bench/elrs_gemini)") {
  Json labels = Json::array();
  // SF8 50 Hz is an SX1280 rate: its IQ-polarity sign is measured (bench 2026-12-21), so each copy gets its role
  const Json got = link_decodes("capture_gemini.cf32", ref()["capture_gemini"], &labels, "single");
  REQUIRE(got.size() == 2);
  CHECK(labels == ref()["capture_gemini"]["labels"]);
  compare_decodes(got, ref()["capture_gemini"]["decoded"]);
  for (const auto& d : got) {
    CHECK(d["crc_ok"].is_null());
    CHECK(d["gemini"]["payload_match"] == true);
  }
}

TEST_CASE("elrs OTA8 + cut packets: partial LI decode, OTA8 fields / roles, capture == python (bench 2026-12-21)") {
  namespace LP = si::rx::rc_link::lora_phy;
  for (const auto& c : ref()["li_partial"]) {
    std::vector<int64_t> vals;
    for (const auto& v : c["vals"]) vals.push_back(v.get<int64_t>());
    const auto d = LP::decode_li_partial(vals, c["sf"], c["cw"], c["n"]);
    if (c["out"].is_null()) {
      CHECK(!d);
      continue;
    }
    REQUIRE(d);
    const auto& o = c["out"];
    std::string hx;
    for (uint8_t b : d->payload) {
      char t[3];
      std::snprintf(t, sizeof t, "%02x", b);
      hx += t;
    }
    CHECK(hx == o["payload"].get<std::string>());
    CHECK(d->fec_detected_errors == o["errs"].get<int>());
    CHECK(d->parity_checked == o["checked"].get<int>());
    CHECK(d->data_bits_unchecked == o["unchecked"].get<int>());
    CHECK(d->codewords_partly_checked == o["weak"].get<int>());
    CHECK(d->symbols_present == o["present"].get<int64_t>());
    CHECK(d->symbols_needed == o["needed"].get<int64_t>());
  }
  const std::vector<uint8_t> uid8{0x11, 0x22, 0x33, 0x44, 0x27 ^ 4, 0x9C};
  for (const auto& c : ref()["ota8"]) {
    const auto p = unhex(c["hex"]);
    CHECK(E::build_packet8(unhex(c["body"]), c["typ"], uid8, c["nonce"], 4, c["hi"]) == p);
    const auto ci = E::crc_init(p);
    REQUIRE(ci);
    CHECK(ci->first == c["init"].get<int>());
    CHECK(E::ota8_fields(p, true).dump() == c["up"].dump());
    CHECK(E::ota8_fields(p, false).dump() == c["down"].dump());
    for (int b = 0; b < 2; ++b) {
      const auto r = E::single_role(p, ci->first, b);
      const auto& want = c["role"][static_cast<size_t>(b)];
      if (want.is_null()) {
        CHECK(!r);
        continue;
      }
      REQUIRE(r);
      CHECK(r->first == want[0].get<std::string>());
      CHECK(r->second == want[1].get<std::string>());
    }
  }
  Json labels = Json::array();
  const Json got = link_decodes("capture_ota8.cf32", ref()["capture_ota8"], &labels, "single");
  CHECK(labels == ref()["capture_ota8"]["labels"]);
  compare_decodes(got, ref()["capture_ota8"]["decoded"]);
}
