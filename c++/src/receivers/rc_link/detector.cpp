#include "receivers/rc_link/detector.hpp"
#include "receivers/rc_link/elrs.hpp"
#include "receivers/rc_link/tables.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <optional>
#include <set>
#include <string>
#include <tuple>

#include "core/fft.hpp"
#include "core/npcompat.hpp"
#include "core/parallel.hpp"
#include "core/pyfmt.hpp"
#include "receivers/rc_link/dsp_util.hpp"
#include "receivers/rc_link/fsk.hpp"
#include "receivers/rc_link/lora.hpp"

namespace si::rx::rc_link {
namespace detail {

namespace {
// python (e.snr_db or -99): None and 0.0 are falsy
double snr_or(const Emission& e) { return (e.snr_db && *e.snr_db != 0.0) ? *e.snr_db : -99.0; }
}  // namespace

std::vector<Emission> suppress_images(const std::vector<Emission>& ems, double fc, double min_db) {
  std::vector<Emission> keep;
  for (size_t i = 0; i < ems.size(); ++i) {
    const Emission& e = ems[i];
    const double fm = 2 * fc / 1e6 - e.center_mhz;
    const double bw = std::max(e.f_hi_mhz - e.f_lo_mhz, 0.2);
    bool img = false;
    for (size_t j = 0; j < ems.size() && !img; ++j) {
      if (!(std::fabs(ems[j].center_mhz - fm) <= bw / 2 + 0.1) || j == i) continue;
      const Emission& o = ems[j];
      const double ov = std::min(o.end_us, e.end_us) - std::max(o.start_us, e.start_us);
      if (ov > 0.5 * (e.end_us - e.start_us) && snr_or(o) > snr_or(e) + min_db &&
          (e.end_us - e.start_us) <= 1.3 * (o.end_us - o.start_us))
        img = true;
    }
    if (!img) keep.push_back(e);
  }
  return keep;
}

bool is_raw_image(const cfvec& x, double fs, double fc, const Emission& e, double min_db) {
  // python _is_raw_image: a walked LoRa packet is not tested (its parent would itself be a LoRa detection; raw power
  // at the mirror is often another signal, e.g. Wi-Fi at the mirror of ExpressLRS 2.4 GHz packets)
  if (e.features.contains("modulation") && e.features["modulation"] == "lora" && e.features.contains("payload_syms") &&
      !e.features["payload_syms"].is_null())
    return false;
  const double bw = std::max((e.f_hi_mhz - e.f_lo_mhz) * 1e6, 200e3);
  const double ofs = std::min({std::max(2 * bw, 1e6), 8e6, fs});
  const auto [X, off] = local_fft(x, fs, e.start_us, e.end_us, 50.0);
  if (X.empty()) return false;
  const double a = (e.start_us - off) * 1e-6, b = (e.end_us - off) * 1e-6;
  float p[2];
  int k = 0;
  for (double f : {e.center_mhz * 1e6, 2 * fc - e.center_mhz * 1e6}) {
    const SliceOut s = slice(X, fs, FOff{f - fc, false}, bw / 2, ofs);
    const int64_t n = static_cast<int64_t>(s.y.size());
    const int64_t i0 = static_cast<int64_t>(a * s.ofs);
    const int64_t i1 = std::max(static_cast<int64_t>(b * s.ofs), i0 + 1);
    const int64_t lo = std::clamp<int64_t>(i0, 0, n), hi = std::clamp<int64_t>(i1, 0, n);
    fvec v;
    for (int64_t i = lo; i < hi; ++i) v.push_back(np::cabs2(s.y[i]));
    p[k++] = v.empty() ? std::nanf("") : mean_f(v);
  }
  const float den = (1e-30 > static_cast<double>(p[0])) ? static_cast<float>(1e-30) : p[0];
  return 10.0f * std::log10(p[1] / den) > static_cast<float>(min_db);
}

// python _elrs_hops(ems): ExpressLRS hop recovery (research, PLAN R2d) from a CRC-verified SYNC packet and the link's
// other packets in the block; every domain whose grid holds the SYNC packet is tried with the packets on its grid
void elrs_hops(std::vector<Emission>& ems) {
  for (auto& s : ems) {
    Json& d = s.decoded;
    if (!d.is_object() || d.value("protocol", Json(nullptr)) != "ExpressLRS" || d.value("packet_type", Json(nullptr)) != "SYNC" ||
        !(d.contains("crc_ok") && d["crc_ok"].is_boolean() && d["crc_ok"].get<bool>()))
      continue;
    const Json modes = s.features.value("elrs_modes", Json(nullptr));
    if (!modes.is_array() || modes.empty()) continue;
    const ElrsMode* mode = nullptr;
    for (const auto& m : elrs_lora())
      if (modes[0] == m.name) mode = &m;
    if (!mode) continue;
    std::vector<const Emission*> link;
    for (const auto& e : ems)
      if (&e != &s && e.features.value("modulation", Json(nullptr)) == "lora" &&
          e.features.value("sf", Json(nullptr)) == s.features.value("sf", Json(nullptr)) &&
          e.features.value("bw_hz", Json(nullptr)) == s.features.value("bw_hz", Json(nullptr)))
        link.push_back(&e);
    const Json fsj = s.features.value("f_carrier_hz", Json(nullptr));
    if (!fsj.is_number()) continue;
    std::vector<Json> fits;
    for (const auto& dom : elrs_domains()) {
      const double sp = (dom.f1 - dom.f0) / (dom.n - 1);
      auto idx = [&](double f) { return py_round_int((f - dom.f0) / sp); };
      auto ok = [&](double f) {
        const int64_t i = idx(f);
        return 0 <= i && i < dom.n && std::fabs(f - (dom.f0 + static_cast<double>(i) * sp)) < 150e3;
      };
      if (!ok(fsj.get<double>())) continue;
      std::vector<std::pair<double, int>> pk;
      for (const Emission* e : link) {
        const double f = e->features["f_carrier_hz"].get<double>();
        if (ok(f)) pk.push_back({e->start_us, static_cast<int>(idx(f))});
      }
      Json r = elrs::recover_hops(d, s.start_us, static_cast<int>(idx(fsj.get<double>())), mode->interval_us,
                                  mode->hop_every, dom.n, pk);
      if (r.is_object() && r["uid23_candidates"].get<int64_t>() > 0) {
        r["mode"] = mode->name;
        r["domain"] = dom.name;
        fits.push_back(r);
      }
    }
    if (!fits.empty()) {
      Json h = fits[0];
      Json others = Json::array();
      for (size_t i = 1; i < fits.size(); ++i) others.push_back(fits[i]["domain"]);
      h["other_domains"] = others;
      d["hop_recovery"] = h;
    }
  }
}

// python _osc_groups(ppm): oscillator group per packet; -1 for all (unknown) when a ppm is missing or the largest
// gap is not > kLinkPpmSplit and > twice the spread inside either side. A small spread does NOT mean one oscillator:
// the ExpressLRS receiver corrects its frequency to the handset's (~0.25 ppm apart, bench 2026-12-08)
constexpr double kLinkPpmSplit = 0.3;
std::vector<int> osc_groups(const std::vector<std::optional<double>>& ppm) {
  const size_t n = ppm.size();
  if (n < 2) return std::vector<int>(n, -1);
  for (const auto& p : ppm)
    if (!p) return std::vector<int>(n, -1);
  std::vector<size_t> order(n);
  for (size_t i = 0; i < n; ++i) order[i] = i;
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return *ppm[a] < *ppm[b]; });
  size_t k = 0;
  double g = -1;
  for (size_t i = 0; i + 1 < n; ++i) {
    const double d = *ppm[order[i + 1]] - *ppm[order[i]];
    if (d > g) g = d, k = i;
  }
  const double in_lo = *ppm[order[k]] - *ppm[order[0]], in_hi = *ppm[order[n - 1]] - *ppm[order[k + 1]];
  if (g <= kLinkPpmSplit || g <= 2 * std::max(in_lo, in_hi)) return std::vector<int>(n, -1);
  std::vector<int> out(n, 0);
  for (size_t i = k + 1; i < n; ++i) out[order[i]] = 1;
  return out;
}

// python _elrs_bit0: UID5 bit 0 from the packets' IQ polarity when all agree and the mode's sign is measured
int elrs_bit0(const std::string& mode, const std::vector<const Emission*>& es) {
  std::set<int> inv;
  for (const Emission* e : es) {
    const Json v = e->features.value("iq_inverted", Json(nullptr));
    inv.insert(v.is_boolean() ? static_cast<int>(v.get<bool>()) : -1);
  }
  if (inv.size() != 1 || *inv.begin() < 0) return -1;
  return elrs::uid5_bit0(mode, *inv.begin() == 1);
}

std::vector<uint8_t> hex_bytes(const std::string& hx) {
  std::vector<uint8_t> p;
  for (size_t k = 0; k + 1 < hx.size(); k += 2) p.push_back(static_cast<uint8_t>(std::stoi(hx.substr(k, 2), nullptr, 16)));
  return p;
}

// python _elrs_single(ems, used): packets no link verified (research file 24): one FEC-clean OTA4 packet of a mode
// whose IQ polarity gives UID5 bit 0 gets its role from its slot parity and content (certainty "high"); its CRC
// cannot be checked alone (crc_ok null, crc_basis "single")
void elrs_single(std::vector<Emission>& ems, const std::vector<const Emission*>& used) {
  struct One {
    Emission* e;
    Json c;
    std::vector<uint8_t> p;
    std::pair<std::string, std::string> r;
  };
  std::vector<std::pair<std::string, std::vector<One>>> by_mode;
  for (auto& e : ems) {
    if (std::find(used.begin(), used.end(), &e) != used.end()) continue;
    if (e.decoded.is_object() && e.decoded.contains("crc_ok") && !e.decoded["crc_ok"].is_null()) continue;
    if (!e.features.contains("elrs_ota_candidates")) continue;
    std::vector<const Json*> cs;
    for (const auto& c : e.features["elrs_ota_candidates"])
      if (c["modes"].size() == 1 && c["bits"].get<int>() == 14) cs.push_back(&c);
    if (cs.size() != 1) continue;
    const Json c = *cs[0];
    const std::string mode = c["modes"][0].get<std::string>();
    const Json iv = e.features.value("iq_inverted", Json(nullptr));
    const int bit0 = elrs::uid5_bit0(mode, iv.is_boolean() ? std::optional<bool>(iv.get<bool>()) : std::nullopt);
    if (bit0 < 0) continue;
    const std::vector<uint8_t> p = hex_bytes(c["payload_hex"].get<std::string>());
    const auto r = elrs::single_role(p, c["init"].get<int>(), bit0);
    if (!r) continue;
    auto it = std::find_if(by_mode.begin(), by_mode.end(), [&](const auto& kv) { return kv.first == mode; });
    if (it == by_mode.end()) by_mode.push_back({mode, {One{&e, c, p, *r}}});
    else it->second.push_back(One{&e, c, p, *r});
  }
  for (auto& [mode, items] : by_mode) {
    const ElrsMode* em = nullptr;
    for (const auto& m : elrs_lora())
      if (mode == m.name) em = &m;
    if (!em) continue;
    Json link = Json::object();
    link["mode"] = mode;
    link["interval_us"] = em->interval_us;
    link["ota"] = "OTA4";
    link["packets"] = items.size();
    link["verified_by"] = nullptr;
    char hb[8];
    std::snprintf(hb, sizeof hb, "0x%02X", items[0].c["init"].get<int>() >> 8);
    link["crc_seed_uid4_xor_version"] = std::string(hb) + " (low 6 bits, unverified)";
    link["role_basis"] = "single packets (fewer than 3 in the block, CRC not checkable alone): slot parity from the "
                         "CRC seed and UID5 bit 0 from the IQ polarity, then the packet's content";
    for (auto& o : items) {
      Json d = elrs::parse(o.p);
      d["crc_ok"] = nullptr;
      d["crc_basis"] = "single";
      d["cr"] = o.c["cr"];
      d["ldro"] = false;
      d["sync_word"] = nullptr;
      d["implicit_header"] = true;
      d["fec_corrected"] = o.c["fec_corrected"];
      d["fec_detected_errors"] = 0;
      d["nonce_offset"] = nullptr;
      d["nonce"] = nullptr;
      d["role"] = o.r.first;
      d["role_certainty"] = "high";
      d["role_basis"] = o.r.second;
      d["direction"] = o.r.first == "control" ? "uplink" : "downlink";
      d["air_mode"] = mode;
      d["link"] = link;
      d["fields"] = elrs::ota4_fields(o.p, o.r.first == "control");
      o.e->decoded = d;
      o.e->features["elrs_modes"] = Json::array({mode});
      if (o.e->label.rfind("elrs_like_", 0) == 0) o.e->label = "elrs_" + o.e->label.substr(10);
    }
  }
}

// python _elrs_link(ems): ExpressLRS non-SYNC packets verified, and each one's role (control / telemetry), by the
// slot schedule (research/drone_transmitters/23_control_vs_telemetry.md Part A): with a CRC-verified SYNC packet of
// the air mode, its UID + slot nonce predict each packet's CRC seed and the ratio gives the role; else >= 3 packets
// verify one another (link_check) and slot_roles keeps the roles every UID5 / TlmDenom hypothesis agrees on.
void elrs_link(std::vector<Emission>& ems) {
  struct Item {
    Emission* e;
    const Json* c;
  };
  std::vector<std::pair<std::string, std::vector<Item>>> pool;   // insertion order (python dict)
  for (auto& e : ems) {
    if (e.decoded.is_object() && e.decoded.contains("crc_ok") && e.decoded["crc_ok"].is_boolean() &&
        e.decoded["crc_ok"].get<bool>())
      continue;
    if (!e.features.contains("elrs_ota_candidates")) continue;
    for (const auto& c : e.features["elrs_ota_candidates"])
      for (const auto& m : c["modes"]) {
        const std::string mode = m.get<std::string>();
        auto it = std::find_if(pool.begin(), pool.end(), [&](const auto& kv) { return kv.first == mode; });
        if (it == pool.end()) pool.push_back({mode, {Item{&e, &c}}});
        else it->second.push_back(Item{&e, &c});
      }
  }
  std::vector<const Emission*> syncs;
  for (const auto& e : ems)
    if (e.decoded.is_object() && e.decoded.value("packet_type", std::string()) == "SYNC" &&
        e.decoded.contains("crc_ok") && e.decoded["crc_ok"] == true && !(e.decoded.value("binding", false)))
      syncs.push_back(&e);
  std::stable_sort(pool.begin(), pool.end(), [](const auto& a, const auto& b) { return a.second.size() > b.second.size(); });
  std::vector<const Emission*> used;
  for (auto& [mode, all] : pool) {
    std::vector<Item> items;
    for (const auto& it : all)
      if (std::find(used.begin(), used.end(), it.e) == used.end()) items.push_back(it);
    if (items.empty()) continue;
    const ElrsMode* em = nullptr;
    for (const auto& m : elrs_lora())
      if (mode == m.name) em = &m;
    if (!em) continue;
    const double ival = em->interval_us;
    std::vector<std::pair<Item, int>> mem;
    std::vector<int> slots;
    int den = 0;
    std::string verified_by;
    const Emission* s = nullptr;
    for (const Emission* x : syncs) {
      const Json md = x->features.value("elrs_modes", Json::array());
      if (md.is_array() && std::find(md.begin(), md.end(), Json(mode)) != md.end()) {
        s = x;
        break;
      }
    }
    if (s) {
      const Json& sy = s->decoded["sync"];
      const int ver = s->decoded["ota_version"].get<int>(), ns = sy["nonce"].get<int>();
      std::vector<std::pair<Item, int>> hit;
      for (const auto& it : items) {
        const int k0 = static_cast<int>(py_round_int((it.e->start_us - s->start_us) / ival));
        for (int k : {k0, k0 - 1, k0 + 1})
          if (elrs::sync_match((*it.c)["init"].get<int>(), (*it.c)["bits"].get<int>(), sy, ver, ns + k)) {
            hit.push_back({it, k});
            break;
          }
      }
      if (!hit.empty()) {
        std::stable_sort(hit.begin(), hit.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
        for (const auto& [it, k] : hit) {
          mem.push_back({it, k - hit[0].second});
          slots.push_back(((ns + k) % 256 + 256) % 256);
        }
        den = elrs::tlm_denom(sy["tlm_ratio_code"].get<int>());
        verified_by = fmt("SYNC packet at %.3f ms (UID4 / UID5 + slot nonce predict the CRC seed)", s->start_us / 1e3);
      }
    }
    if (mem.empty()) {
      if (static_cast<int>(items.size()) < elrs::kLinkMinPackets) continue;
      std::vector<elrs::LinkPacket> pk;
      for (const auto& it : items) pk.push_back({it.e->start_us, (*it.c)["init"].get<int>(), (*it.c)["bits"].get<int>()});
      const auto r = elrs::link_check(pk, ival);
      if (!r) continue;
      for (size_t i = 0; i < r->members.size(); ++i)
        mem.push_back({items[static_cast<size_t>(r->members[i])], r->nonce_offsets[i]});
      std::stable_sort(mem.begin(), mem.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
      verified_by = std::to_string(mem.size()) + " packets share the CRC seed's UID byte and their nonces step with the slots";
    }
    std::vector<std::optional<double>> ppm;
    for (const auto& m : mem) {
      const Json p = m.first.e->features.value("cfo_ppm", Json(nullptr));
      ppm.push_back(p.is_number() ? std::optional<double>(p.get<double>()) : std::nullopt);
    }
    const std::vector<int> groups = osc_groups(ppm);
    std::vector<const Emission*> mem_e;
    for (const auto& m : mem) mem_e.push_back(m.first.e);
    const int bit0 = elrs_bit0(mode, mem_e);
    std::vector<std::string> roles;
    std::vector<int> dens;
    std::string basis;
    if (den) {
      for (int n : slots) roles.push_back(den != 1 && n % den == 0 ? "telemetry" : "control");
      dens = {den};
      basis = std::string("SYNC: slot nonces and telemetry ratio ") + (den == 1 ? "off" : "1:" + std::to_string(den)) +
              " known; the receiver transmits only in slots N % TlmDenom == 0, the handset in the others";
    } else {
      std::vector<int> lo, off;
      for (const auto& m : mem) {
        lo.push_back((*m.first.c)["init"].get<int>() & 0xFF);
        off.push_back(m.second);
      }
      std::tie(roles, dens) = elrs::slot_roles(lo, off, groups, bit0);
      std::string osc;
      if (groups[0] >= 0) {
        const bool two = std::find(groups.begin(), groups.end(), 1) != groups.end();
        osc = std::string(" and one role per oscillator (") +
              (two ? "two oscillators: handset and receiver" : "one oscillator") + ")";
      }
      basis = "slot schedule: the receiver transmits only in slots N % TlmDenom == 0 and the handset is silent then; "
              "every UID5 / TlmDenom hypothesis that fits the packets' slot spacing" + osc +
              (bit0 < 0 ? std::string() : " and UID5 bit 0 = " + std::to_string(bit0) + " from the IQ polarity") +
              " agrees" +
              (std::find(roles.begin(), roles.end(), "unknown") != roles.end() ? "; packets marked unknown fit both roles"
                                                                               : "");
    }
    // python: the slot schedule left it open -> the packet's own slot parity and content (single_role, "high")
    std::vector<std::string> certs, why(roles.size());
    for (const auto& ro : roles) certs.push_back(ro != "unknown" ? "certain" : "unknown");
    if (bit0 >= 0)
      for (size_t i = 0; i < mem.size(); ++i) {
        if (roles[i] != "unknown") continue;
        const auto r = elrs::single_role(hex_bytes((*mem[i].first.c)["payload_hex"].get<std::string>()),
                                         (*mem[i].first.c)["init"].get<int>(), bit0);
        if (r) roles[i] = r->first, certs[i] = "high", why[i] = r->second;
      }
    std::vector<std::pair<std::string, std::vector<std::optional<double>>>> radios;
    for (size_t i = 0; i < mem.size(); ++i) {
      auto it = std::find_if(radios.begin(), radios.end(), [&](const auto& kv) { return kv.first == roles[i]; });
      if (it == radios.end()) radios.push_back({roles[i], {ppm[i]}});
      else it->second.push_back(ppm[i]);
    }
    const int bits0 = (*mem[0].first.c)["bits"].get<int>(), init0 = (*mem[0].first.c)["init"].get<int>();
    Json link = Json::object();
    link["mode"] = mode;
    link["interval_us"] = em->interval_us;
    link["ota"] = bits0 == 14 ? "OTA4" : "OTA8";
    link["packets"] = mem.size();
    link["verified_by"] = verified_by;
    char hb[8];
    std::snprintf(hb, sizeof hb, "0x%02X", init0 >> 8);
    link["crc_seed_uid4_xor_version"] = std::string(hb) + (bits0 == 14 ? " (low 6 bits)" : "");
    link["nonce_span"] = mem.back().second - mem.front().second;
    Json tr = Json::array();
    for (int d : dens) tr.push_back(d == 1 ? std::string("off") : "1:" + std::to_string(d));
    link["tlm_ratio"] = tr;
    link["role_basis"] = basis;
    Json rj = Json::array();
    for (const auto& [ro, v] : radios) {
      Json o = Json::object();
      o["role"] = ro;
      o["packets"] = v.size();
      bool ok = true;
      double sum = 0;
      for (const auto& x : v) ok = ok && x.has_value(), sum += x.value_or(0.0);
      o["carrier_ppm"] = ok ? Json(np::round(sum / static_cast<double>(v.size()), 3)) : Json(nullptr);
      rj.push_back(o);
    }
    link["radios"] = rj;
    // python _elrs_streams(mem, roles): each direction's stubborn-sender stream and its CRSF frames (OTA4 only)
    if (bits0 == 14) {
      Json streams = Json::array();
      for (const std::string role : {"telemetry", "control"}) {
        std::vector<elrs::Chunk> ch;
        for (size_t i = 0; i < mem.size(); ++i) {
          if (roles[i] != role) continue;
          const auto x = elrs::ota4_chunk(hex_bytes((*mem[i].first.c)["payload_hex"].get<std::string>()), role);
          if (x) ch.push_back({mem[i].second, x->first, x->second});
        }
        if (ch.empty()) continue;
        Json msgs = Json::array();
        for (const auto& m : elrs::reassemble(ch, role == "telemetry" ? elrs::kMaxIndexTelemetry : elrs::kMaxIndexControl)) {
          Json frames = elrs::crsf_frames(m.data);
          for (auto& f : frames)
            if (f.contains("role") && f["role"] != "unknown") f["agrees_with_slot_role"] = f["role"] == role;
          std::string h;
          for (uint8_t b : m.data) {
            char t[3];
            std::snprintf(t, sizeof t, "%02x", b);
            h += t;
          }
          Json o = Json::object();
          o["slot_offsets"] = m.slot_offsets;
          o["package_indices"] = m.indices;
          o["data_hex"] = h;
          o["complete"] = m.complete;
          o["crsf_frames"] = frames;
          msgs.push_back(o);
        }
        Json o = Json::object();
        o["role"] = role;
        o["chunks"] = ch.size();
        o["messages"] = msgs;
        streams.push_back(o);
      }
      if (!streams.empty()) link["streams"] = streams;
    }
    for (size_t i = 0; i < mem.size(); ++i) {
      Emission& e = *mem[i].first.e;
      const Json c = *mem[i].first.c;   // copy: e.features is rewritten below
      std::vector<uint8_t> p;
      const std::string hx = c["payload_hex"].get<std::string>();
      for (size_t k = 0; k + 1 < hx.size(); k += 2) p.push_back(static_cast<uint8_t>(std::stoi(hx.substr(k, 2), nullptr, 16)));
      const std::string& ro = roles[i];
      Json d = elrs::parse(p);
      d["crc_ok"] = true;
      d["crc_basis"] = "link";
      d["cr"] = c["cr"];
      d["ldro"] = false;
      d["sync_word"] = nullptr;
      d["implicit_header"] = true;
      d["fec_corrected"] = c["fec_corrected"];
      d["fec_detected_errors"] = 0;
      d["nonce_offset"] = mem[i].second;
      d["nonce"] = slots.empty() ? Json(nullptr) : Json(slots[i]);
      d["role"] = ro;
      d["role_certainty"] = certs[i];
      if (!why[i].empty()) d["role_basis"] = why[i];
      d["direction"] = ro == "control" ? "uplink" : (ro == "telemetry" ? "downlink" : "unknown");
      d["air_mode"] = mode;
      d["link"] = link;
      if (c["bits"].get<int>() == 14 && ro != "unknown") d["fields"] = elrs::ota4_fields(p, ro == "control");
      e.decoded = d;
      e.confidence = std::max(e.confidence, 0.97);
      e.features["elrs_modes"] = Json::array({mode});
      if (e.label.rfind("elrs_like_", 0) == 0) e.label = "elrs_" + e.label.substr(10);
      used.push_back(&e);
    }
  }
  elrs_single(ems, used);
}

}  // namespace detail

std::vector<Emission> detect(const cfvec& x, double fs, double fc, const cfvec* X,
                             const std::pair<double, double>* lora_only) {
  using namespace detail;
  cfvec own;
  if (!X || X->size() != x.size()) {
    own = fft::fft(x);
    X = &own;
  }
  std::vector<Emission> ems = detect_lora(*X, fs, fc, lora_only);
  std::vector<Emission> fsk = lora_only ? std::vector<Emission>{} : detect_fsk(x, fs, fc);
  // an FSK candidate covering a LoRa packet is the same burst seen by energy
  std::vector<Emission> all = ems;
  for (auto& e : fsk) {
    bool cov = false;
    for (const auto& l : ems)
      if (std::fabs(e.center_mhz - l.center_mhz) < 0.6 * (l.f_hi_mhz - l.f_lo_mhz) &&
          std::min(e.end_us, l.end_us) - std::max(e.start_us, l.start_us) > 0) {
        cov = true;
        break;
      }
    if (!cov) all.push_back(std::move(e));
  }
  all = suppress_images(all, fc);
  const auto img = pmap(all, [&](const Emission& e) { return is_raw_image(x, fs, fc, e) ? 1 : 0; });
  std::vector<Emission> out;
  for (size_t i = 0; i < all.size(); ++i)
    if (!img[i]) out.push_back(std::move(all[i]));
  std::stable_sort(out.begin(), out.end(), [](const Emission& a, const Emission& b) { return a.start_us < b.start_us; });
  elrs_hops(out);
  elrs_link(out);
  return out;
}

}  // namespace si::rx::rc_link
