#include "receivers/rc_link/detector.hpp"
#include "receivers/rc_link/elrs.hpp"
#include "receivers/rc_link/tables.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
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
#include "receivers/rc_link/sik_lowsnr.hpp"
#include "core/mavlink.hpp"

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
      // the mirror conjugates the signal: a LoRa chirp's image has the opposite IQ polarity, so two LoRa packets of
      // the same polarity are not image and parent (bench 2026-12-09: an ExpressLRS Gemini twin at the mirror)
      const Json pe = e.features.value("iq_inverted", Json(nullptr)), po = o.features.value("iq_inverted", Json(nullptr));
      if (e.features.value("modulation", Json(nullptr)) == "lora" && o.features.value("modulation", Json(nullptr)) == "lora" &&
          !pe.is_null() && pe == po)
        continue;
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
      // preamble-only detections carry no carrier (only the sub-band, +-BW/4): not usable for the channel index
      if (&e != &s && e.features.value("modulation", Json(nullptr)) == "lora" &&
          e.features.value("f_carrier_hz", Json(nullptr)).is_number() &&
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

// python _both_readings(p): a type-0 packet whose direction is unknown, both readings
Json both_readings(const std::vector<uint8_t>& p) {
  return Json{{"kind", "RC data or link statistics (direction unknown)"},
              {"as_rc_data", elrs::ota_fields(p, true)},
              {"as_link_statistics", elrs::ota_fields(p, false)}};
}

// python _LI_PARTIAL_KEYS copied from a candidate
void copy_partial(Json& d, const Json& c) {
  for (const char* k : {"truncated", "parity_checked", "data_bits_unchecked", "codewords_partly_checked",
                        "symbols_present", "symbols_needed"})
    if (c.contains(k)) d[k] = c[k];
}

// python _one_candidate(e): the single FEC-clean OTA candidate (OTA8 preferred when OTA4 and OTA8 readings are both
// clean); several air modes may share it when they agree on the UID5 bit-0 sign. nullptr = none
const Json* one_candidate(const Emission& e) {
  if (!e.features.contains("elrs_ota_candidates")) return nullptr;
  std::vector<const Json*> cs;
  for (const auto& c : e.features["elrs_ota_candidates"])
    if (!c.value("soft", false)) cs.push_back(&c);   // soft-decision candidates: only a link verifies them
  if (cs.size() > 1) {
    std::vector<const Json*> o8;
    for (const Json* c : cs)
      if ((*c)["bits"].get<int>() == 16) o8.push_back(c);
    if (!o8.empty()) cs = o8;
  }
  if (cs.size() != 1) return nullptr;
  std::set<int> signs;
  for (const auto& m : (*cs[0])["modes"]) signs.insert(elrs::uid5_bit0(m.get<std::string>(), true));
  return signs.size() == 1 ? cs[0] : nullptr;
}

std::string join_modes(const Json& modes) {
  std::string out;
  for (const auto& m : modes) out += (out.empty() ? "" : " or ") + m.get<std::string>();
  return out;
}

const ElrsMode* find_mode(const std::string& name) {
  for (const auto& m : elrs_lora())
    if (name == m.name) return &m;
  return nullptr;
}

// python _elrs_unverified(ems, used): an FEC-clean packet no rule verifies is shown unverified (crc_ok null,
// crc_basis "unverified", role unknown); then each decoded ExpressLRS packet with a Gemini twin carries
// decoded["gemini"]
void elrs_unverified(std::vector<Emission>& ems, const std::vector<const Emission*>& used) {
  for (auto& e : ems) {
    if (std::find(used.begin(), used.end(), &e) != used.end()) continue;
    if (e.decoded.is_object() ? !e.decoded.empty() : (!e.decoded.is_null())) continue;
    const Json* cp = one_candidate(e);
    if (!cp) continue;
    const Json c = *cp;
    const std::string mode = join_modes(c["modes"]);
    const std::vector<uint8_t> p = hex_bytes(c["payload_hex"].get<std::string>());
    Json d = elrs::parse(p);
    if (!d.is_object()) continue;
    const ElrsMode* em = find_mode(c["modes"][0].get<std::string>());
    if (!em) continue;
    const bool o8 = c["bits"].get<int>() == 16;
    Json link = Json::object();
    link["mode"] = mode;
    link["interval_us"] = em->interval_us;
    link["ota"] = o8 ? "OTA8" : "OTA4";
    link["packets"] = 1;
    link["verified_by"] = nullptr;
    char hb[8];
    std::snprintf(hb, sizeof hb, "0x%02X", c["init"].get<int>() >> 8);
    link["crc_seed_uid4_xor_version"] = std::string(hb) + (o8 ? " (unverified)" : " (low 6 bits, unverified)");
    link["role_basis"] = "unverified packet: no link in the block and no measured IQ-polarity sign for this mode";
    d["crc_ok"] = nullptr;
    d["crc_basis"] = "unverified";
    d["cr"] = c["cr"];
    d["ldro"] = false;
    d["sync_word"] = nullptr;
    d["implicit_header"] = true;
    d["fec_corrected"] = c["fec_corrected"];
    d["fec_detected_errors"] = 0;
    d["nonce_offset"] = nullptr;
    d["nonce"] = nullptr;
    d["role"] = nullptr;
    d["role_certainty"] = nullptr;
    d["role_basis"] = nullptr;
    d["direction"] = nullptr;
    d["air_mode"] = mode;
    d["link"] = link;
    // type 0 is RC data (handset) or link statistics (receiver): the direction is unknown, both readings given
    d["fields"] = (p[0] & 3) == 0 ? both_readings(p) : elrs::ota_fields(p, true);
    copy_partial(d, c);
    e.decoded = d;
    e.features["elrs_modes"] = c["modes"];
  }
  for (auto& e : ems) {
    if (!e.decoded.is_object() || e.decoded.value("protocol", Json(nullptr)) != "ExpressLRS" ||
        !e.features.contains("gemini_pair_channel"))
      continue;
    e.decoded["gemini"] = Json{{"pair_channel", e.features["gemini_pair_channel"]},
                               {"pair_mhz", e.features["gemini_pair_mhz"]},
                               {"payload_match", e.features["gemini_payload_match"]},
                               {"note", "the same packet sent at the same instant half the band away: a two-radio "
                                        "(Gemini) transmitter"}};
  }
}

// python _elrs_single(ems, used): packets no link verified (research file 24): one FEC-clean OTA4 / OTA8 packet of a
// mode whose IQ polarity gives UID5 bit 0 gets its role from its slot parity and content (certainty "high", "medium"
// when a cut packet left data bits without parity, "unknown" for an OTA8 type-0 packet in an even slot); its CRC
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
    const Json* cp = one_candidate(e);
    if (!cp) continue;
    const Json c = *cp;
    const Json iv = e.features.value("iq_inverted", Json(nullptr));
    const int bit0 = elrs::uid5_bit0(c["modes"][0].get<std::string>(),
                                     iv.is_boolean() ? std::optional<bool>(iv.get<bool>()) : std::nullopt);
    if (bit0 < 0) continue;
    const std::vector<uint8_t> p = hex_bytes(c["payload_hex"].get<std::string>());
    const auto r = elrs::single_role(p, c["init"].get<int>(), bit0);
    if (!r) continue;
    const std::string mode = join_modes(c["modes"]);
    auto it = std::find_if(by_mode.begin(), by_mode.end(), [&](const auto& kv) { return kv.first == mode; });
    if (it == by_mode.end()) by_mode.push_back({mode, {One{&e, c, p, *r}}});
    else it->second.push_back(One{&e, c, p, *r});
  }
  for (auto& [mode, items] : by_mode) {
    const ElrsMode* em = find_mode(items[0].c["modes"][0].get<std::string>());
    if (!em) continue;
    const bool o8 = items[0].c["bits"].get<int>() == 16;
    Json link = Json::object();
    link["mode"] = mode;
    link["interval_us"] = em->interval_us;
    link["ota"] = o8 ? "OTA8" : "OTA4";
    link["packets"] = items.size();
    link["verified_by"] = nullptr;
    char hb[8];
    std::snprintf(hb, sizeof hb, "0x%02X", items[0].c["init"].get<int>() >> 8);
    link["crc_seed_uid4_xor_version"] = std::string(hb) + (o8 ? " (unverified)" : " (low 6 bits, unverified)");
    link["role_basis"] = "single packets (fewer than 3 in the block, CRC not checkable alone): slot parity from the "
                         "CRC seed and UID5 bit 0 from the IQ polarity, then the packet's content";
    for (auto& o : items) {
      const std::string& ro = o.r.first;
      const int unchecked = o.c.value("data_bits_unchecked", 0), weak = o.c.value("codewords_partly_checked", 0);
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
      d["role"] = ro;
      d["role_certainty"] = ro == "unknown" ? "unknown" : weak ? "medium" : "high";
      d["role_basis"] = o.r.second + (weak ? "; packet cut by the capture end: " + std::to_string(weak) + " of " +
                                                 std::to_string(2 * o.p.size()) + " codewords lack some parity bits (" +
                                                 std::to_string(unchecked) +
                                                 " data bits unchecked), so bit errors there could go unseen"
                                           : std::string());
      d["direction"] = ro == "control" ? "uplink" : ro == "telemetry" ? "downlink" : "unknown";
      d["air_mode"] = mode;
      d["link"] = link;
      d["fields"] = ro != "unknown" ? elrs::ota_fields(o.p, ro == "control") : both_readings(o.p);
      copy_partial(d, o.c);
      o.e->decoded = d;
      o.e->features["elrs_modes"] = o.c["modes"];
      if (o.e->label.rfind("elrs_like_", 0) == 0) o.e->label = "elrs_" + o.e->label.substr(10);
    }
  }
  elrs_unverified(ems, used);
}

// python ELRS_GRID_TOL_US / ELRS_RX_OFFSET_US (bench 2026-12-23): the handset's packets sit within +-2 us of its slot
// grid; the receiver's arrive >= 54 us off it at every LoRa rate
constexpr double kElrsGridTolUs = 10.0, kElrsRxOffsetUs = 40.0;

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
        if (r && r->first != "unknown") roles[i] = r->first, certs[i] = "high", why[i] = r->second;
      }
    {
      // python _elrs_timing_roles (bench 2026-12-23): roles the schedule left open (or gave from the content only) from
      // the packet's SFD time against the handset's slot grid, fixed by the certain-control packets
      const double ivx = 1e6 / static_cast<double>(py_round_int(1e6 / em->interval_us));
      std::vector<std::optional<double>> sfd;
      for (const auto& m : mem) {
        const Json lw = m.first.e->features.value("lora_walk", Json(nullptr));
        sfd.push_back(lw.is_object() && lw.contains("sfd_us") ? std::optional<double>(lw["sfd_us"].get<double>())
                                                              : std::nullopt);
      }
      std::vector<double> ph;
      for (size_t i = 0; i < mem.size(); ++i)
        if (roles[i] == "control" && certs[i] == "certain" && sfd[i])
          ph.push_back(*sfd[i] - static_cast<double>(mem[i].second) * ivx);
      if (!ph.empty()) {
        const double p0 = np::median(ph);
        for (size_t i = 0; i < mem.size(); ++i) {
          if (certs[i] == "certain" || !sfd[i]) continue;
          const double r = *sfd[i] - static_cast<double>(mem[i].second) * ivx - p0;
          std::string ro, basis;
          if (std::fabs(r) >= kElrsRxOffsetUs) {
            ro = "telemetry";
            basis = fmt("timed %+.0f us off the handset's slot grid (the handset's packets sit within +-2 us of it): "
                        "the receiver's timer", r);
          } else if (std::fabs(r) <= kElrsGridTolUs) {
            ro = "control";
            basis = fmt("on the handset's slot grid (%+.1f us): the handset's timer", r);
          } else {
            continue;
          }
          if (roles[i] != "unknown" && roles[i] != ro) basis += "; overrides the content reading (" + roles[i] + ")";
          roles[i] = ro, certs[i] = "high", why[i] = basis;
        }
      }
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
        const auto rejoined = elrs::reassemble(ch, role == "telemetry" ? elrs::kMaxIndexTelemetry : elrs::kMaxIndexControl);
        for (const auto& m : rejoined) {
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
        const Json mv = elrs::mavlink_from_messages(rejoined, role);
        if (!mv.is_null()) o["mavlink_mode"] = mv;   // MAVLink link mode: raw MAVLink instead of CRSF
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
      if (ro != "unknown") d["fields"] = elrs::ota_fields(p, ro == "control");
      else if ((p[0] & 3) == 0) d["fields"] = both_readings(p);
      else d["fields"] = elrs::ota_fields(p, true);
      copy_partial(d, c);
      if (c.value("soft", false)) {
        d["fec"] = "soft-decision (no FEC check; the link's shared CRC seed verifies it)";
        d["soft_margin"] = c["soft_margin"];
      }
      e.decoded = d;
      e.confidence = std::max(e.confidence, 0.97);
      e.features["elrs_modes"] = Json::array({mode});
      if (e.label.rfind("elrs_like_", 0) == 0) e.label = "elrs_" + e.label.substr(10);
      used.push_back(&e);
    }
  }
  elrs_single(ems, used);
}

// python _elrs_fsk_guided(X, fs, fc, ems) (bench 2026-12-23): ExpressLRS 2.4 GHz FSK packets the energy scan missed,
// searched on every ISM2G4 raster channel with the 32 known bits (preamble + the sync word of a decoded packet).
// Returns (new emissions, indices of undecoded emissions they replace).
constexpr double kFskGuidedRho = 0.6;
constexpr size_t kFskGuidedMaxPeaks = 24;

bool is_fsk2g4(const Emission& e) {
  return e.label == "elrs_gfsk" && e.decoded.is_object() && e.decoded.value("phy", std::string()) == "FSK 2.4 GHz (LR1121)";
}

std::pair<std::vector<Emission>, std::set<size_t>> elrs_fsk_guided(const cfvec& X, double fs, double fc,
                                                                   const std::vector<Emission>& ems) {
  std::map<std::pair<int, int>, int> cnt;
  for (const auto& e : ems)
    if (is_fsk2g4(e)) ++cnt[{e.decoded["uid4"].get<int>(), e.decoded["uid5"].get<int>()}];
  std::vector<std::pair<int, int>> seeds;
  std::set<int> u4s;
  for (const auto& [k, n] : cnt) u4s.insert(k.first);
  for (int u4 : u4s) {   // per UID4 the UID5 most packets read (first in sorted order on ties)
    std::pair<int, int> best{-1, -1};
    int bn = -1;
    for (const auto& [k, n] : cnt)
      if (k.first == u4 && n > bn) best = k, bn = n;
    seeds.push_back(best);
  }
  std::vector<Emission> out;
  std::set<size_t> drop;
  if (seeds.empty()) return {out, drop};
  const ElrsDomain* dom = nullptr;
  for (const auto& d : elrs_domains())
    if (std::string(d.name) == "ISM2G4") dom = &d;
  const double sp = (dom->f1 - dom->f0) / (dom->n - 1);
  const double rate = elrs::kGfskRate, half = elrs::kGfskDev + elrs::kGfskRate;
  struct Have { double f, a, b; };
  std::vector<Have> have;
  for (const auto& e : ems)
    if (!e.decoded.is_null()) have.push_back({e.center_mhz * 1e6, e.start_us, e.end_us});
  for (const auto& [uid4, uid5] : seeds) {
    std::vector<double> bits;
    for (int i = 0; i < elrs::kFsk2g4PreambleBits; ++i) bits.push_back(i % 2 == 0 ? 1.0 : 0.0);
    for (int b : {uid5, uid4})
      for (int i = 7; i >= 0; --i) bits.push_back(static_cast<double>((b >> i) & 1));
    for (int k = 0; k < dom->n; ++k) {
      const double f = dom->f0 + k * sp;
      if (std::fabs(f - fc) > fs / 2 - 0.6e6) continue;
      const SliceOut so = slice(X, fs, FOff{f - fc, false}, half, 8 * rate);
      const cfvec& y = so.y;
      const double oe = so.ofs, sps = oe / rate;
      const int64_t rep = static_cast<int64_t>(std::nearbyint(sps));
      std::vector<double> t;
      for (double b : bits)
        for (int64_t q = 0; q < rep; ++q) t.push_back(b * 2 - 1);
      double tm = 0, tt = 0;
      for (double v : t) tm += v;
      tm /= static_cast<double>(t.size());
      for (auto& v : t) v -= tm, tt += v * v;
      if (y.size() < 2) continue;
      const size_t nd = y.size() - 1, L = t.size();
      if (nd < L + 1) continue;
      dvec d(nd);
      for (size_t i = 0; i < nd; ++i) {
        const cf pr = np::cmul(y[i + 1], std::conj(y[i]));
        d[i] = static_cast<double>(std::atan2(pr.imag(), pr.real()));
      }
      size_t nf = 1;
      while (nf < nd + L) nf <<= 1;
      const cdvec D = fft::rfft(d, nf);
      const cdvec T = fft::rfft(dvec(t.begin(), t.end()), nf);
      cdvec P(D.size());
      for (size_t i = 0; i < D.size(); ++i) P[i] = D[i] * std::conj(T[i]);
      const dvec num = fft::irfft(P.data(), P.size(), nf);
      std::vector<double> c1(nd + 1, 0.0), c2(nd + 1, 0.0);
      for (size_t i = 0; i < nd; ++i) c1[i + 1] = c1[i] + d[i], c2[i + 1] = c2[i] + d[i] * d[i];
      const size_t nr = nd - L + 1;
      std::vector<int64_t> pk;
      std::vector<double> rho(nr);
      for (size_t i = 0; i < nr; ++i) {
        const double s1 = c1[i + L] - c1[i], s2 = c2[i + L] - c2[i];
        const double var = std::max(s2 - s1 * s1 / static_cast<double>(L), 1e-12);
        rho[i] = num[i] / std::sqrt(var * tt);
        if (rho[i] > kFskGuidedRho) pk.push_back(static_cast<int64_t>(i));
      }
      if (pk.empty()) continue;
      std::vector<double> neg;
      for (int64_t i : pk) neg.push_back(-rho[static_cast<size_t>(i)]);
      std::vector<int64_t> taken;
      double noise = -1;
      for (int64_t oi : np::argsort_quick(neg)) {
        const int64_t i = pk[static_cast<size_t>(oi)];
        if (taken.size() >= kFskGuidedMaxPeaks) break;
        bool near = false;
        for (int64_t j : taken) near = near || std::fabs(static_cast<double>(i - j)) < 140 * sps;
        if (near) continue;
        taken.push_back(i);
        const double t0 = static_cast<double>(i) / oe * 1e6;
        bool cov = false;
        for (const auto& h : have) cov = cov || (std::fabs(h.f - f) < 0.4e6 && h.a - 60 <= t0 && t0 <= h.b);
        if (cov) continue;
        const int64_t a = std::max<int64_t>(0, static_cast<int64_t>(static_cast<double>(i) - 4 * sps));
        const int64_t b = std::min<int64_t>(static_cast<int64_t>(y.size()), static_cast<int64_t>(static_cast<double>(i) + 150 * sps));
        if (b <= a) continue;
        Json dec = elrs::fsk2g4_decode(cfvec(y.begin() + a, y.begin() + b), oe, rate, uid4, uid5);
        if (!dec.is_object()) continue;
        const double t1 = t0 + 144 / rate * 1e6;
        if (noise < 0) {
          std::vector<float> pw(y.size());
          for (size_t q = 0; q < y.size(); ++q) pw[q] = np::cabs2(y[q]);
          noise = static_cast<double>(np::median(pw)) / std::log(2.0);
        }
        const int64_t e1 = std::min<int64_t>(static_cast<int64_t>(y.size()), static_cast<int64_t>(static_cast<double>(i) + 144 * sps));
        double sm = 0;
        for (int64_t q = i; q < e1; ++q) sm += static_cast<double>(np::cabs2(y[static_cast<size_t>(q)]));
        const double segm = e1 > i ? sm / static_cast<double>(e1 - i) : 0.0;
        const double snr = 10 * std::log10(std::max(segm / std::max(noise, 1e-30) - 1, 1e-3));
        Emission e;
        e.family = "rc_fhss";
        e.label = "elrs_gfsk";
        e.start_us = t0;
        e.end_us = t1;
        e.f_lo_mhz = (f - half) / 1e6;
        e.f_hi_mhz = (f + half) / 1e6;
        e.center_mhz = f / 1e6;
        e.snr_db = snr;
        e.confidence = 0.9;
        const double dev = dec["dev_hz"].get<double>();
        e.features = Json{{"modulation", "gfsk"}, {"bw_hz", 2 * half}, {"bw_mhz", 2 * half / 1e6}, {"burst_us", t1 - t0},
                          {"symbol_rate", rate}, {"dev_hz", dec["dev_hz"]}, {"mod_index", 2 * dev / rate},
                          {"const_env_rho", nullptr}, {"sym_conc", nullptr}, {"symbol_us", 1e6 / rate},
                          {"elrs_guided", true}};
        e.decoded = dec;
        for (size_t q = 0; q < ems.size(); ++q) {
          const Emission& o = ems[q];
          if (o.decoded.is_null() && std::fabs(o.center_mhz * 1e6 - f) < 0.4e6 &&
              std::min(o.end_us, t1) - std::max(o.start_us, t0) > 0)
            drop.insert(q);
        }
        have.push_back({f, t0, t1});
        out.push_back(std::move(e));
      }
    }
  }
  return {out, drop};
}

// python _elrs_fsk_link(ems): ExpressLRS 2.4 GHz FSK packets: one link per UID4 (UID5 = the sync-word byte most packets
// read), verification by >= 2 packets whose nonces step with their times (1 ms), roles from the SYNC ratio or the
// slot parity + content (elrs.single_role with UID5 bit 0 known)
void elrs_fsk_link(std::vector<Emission>& ems) {
  std::map<int, std::vector<Emission*>> by4;
  std::vector<int> order4;
  for (auto& e : ems)
    if (is_fsk2g4(e)) {
      const int u4 = e.decoded["uid4"].get<int>();
      if (!by4.count(u4)) order4.push_back(u4);
      by4[u4].push_back(&e);
    }
  for (int uid4 : order4) {
    auto& es = by4[uid4];
    std::map<int, int> cnt;
    for (auto* e : es) ++cnt[e->decoded["uid5"].get<int>()];
    int uid5 = -1, bn = -1;
    for (const auto& [u, n] : cnt)
      if (n > bn) uid5 = u, bn = n;
    char swb[8];
    std::snprintf(swb, sizeof swb, "0x%02X%02X", uid5, uid4);
    for (auto* e : es) {
      Json& d = e->decoded;
      const int u = d["uid5"].get<int>();
      if (u != uid5) {
        if (!d["nonce"].is_null()) d["nonce"] = d["nonce"].get<int>() ^ u ^ uid5;
        d["sync_word_read"] = d["sync_word"];
        d["uid5"] = uid5;
        d["sync_word"] = swb;
      }
    }
    std::stable_sort(es.begin(), es.end(), [](const Emission* a, const Emission* b) { return a->start_us < b->start_us; });
    const Json* sync = nullptr;
    for (auto* e : es)
      if (e->decoded.value("packet_type", std::string()) == "SYNC" && e->decoded["crc_ok"] == true &&
          !e->decoded.value("binding", false)) {
        sync = &e->decoded;
        break;
      }
    int den = 0;
    std::string mode = elrs::kFsk2g4Mode;
    if (sync) {
      den = elrs::tlm_denom((*sync)["sync"]["tlm_ratio_code"].get<int>());
      const char* nm = elrs::fsk2g4_rate_name((*sync)["sync"].value("rate_enum", -1));
      if (nm) mode = nm;
    }
    std::map<int, std::vector<Emission*>> walk;
    std::vector<int> worder;
    for (auto* e : es) {
      if (e->decoded["nonce"].is_null()) continue;
      const int k = (((e->decoded["nonce"].get<int>() -
                       static_cast<int>(py_round_int(e->start_us / elrs::kFsk2g4IntervalUs))) % 256) + 256) % 256;
      if (!walk.count(k)) worder.push_back(k);
      walk[k].push_back(e);
    }
    std::set<const Emission*> linked;
    for (int k : worder) {
      std::set<int> ns;
      for (auto* e : walk[k]) ns.insert(e->decoded["nonce"].get<int>());
      if (ns.size() >= 2)
        for (auto* e : walk[k]) linked.insert(e);
    }
    std::vector<Emission*> keep;
    for (auto* e : es) {
      const Json& d = e->decoded;
      if (!d["nonce"].is_null() && !linked.count(e) && d["fec_corrected"].get<int>() > elrs::kFsk2g4MaxCorr) {
        e->decoded = nullptr;
        e->label = "elrs_gfsk_like";
        e->confidence = std::min(e->confidence, 0.6);
        continue;
      }
      keep.push_back(e);
    }
    size_t n_link = 0;
    for (auto* e : keep) n_link += linked.count(e);
    Json link = Json::object();
    link["mode"] = mode;
    link["interval_us"] = elrs::kFsk2g4IntervalUs;
    link["ota"] = "OTA4";
    link["packets"] = keep.size();
    link["verified_by"] = n_link ? Json(std::to_string(n_link) + " packets: CRC-14 seed high bits = the sync word's UID4, "
                                        "slot nonces stepping with their times")
                                 : Json(nullptr);
    link["sync_word"] = swb;
    char hb[8];
    std::snprintf(hb, sizeof hb, "0x%02X", uid4);
    link["uid4"] = hb;
    std::snprintf(hb, sizeof hb, "0x%02X", uid5);
    link["uid5"] = hb;
    link["tlm_ratio"] = den ? Json::array({den == 1 ? std::string("off") : "1:" + std::to_string(den)}) : Json(nullptr);
    link["role_basis"] = den ? "SYNC: slot nonces and telemetry ratio known"
                             : "slot nonce from the CRC seed and UID5 (sync word): odd slots are the handset's, even "
                               "slots by the packet's content";
    int n_first = -1;
    for (auto* e : keep)
      if (!e->decoded["nonce"].is_null()) {
        const int n = e->decoded["nonce"].get<int>();
        if (n_first < 0 || n < n_first) n_first = n;
      }
    for (auto* e : keep) {
      Json& d = e->decoded;
      const std::vector<uint8_t> p = hex_bytes(d["payload_hex"].get<std::string>());
      const bool has_n = !d["nonce"].is_null();
      const int n = has_n ? d["nonce"].get<int>() : 0;
      d["air_mode"] = mode;
      d["link"] = link;
      d["nonce_offset"] = (!has_n || n_first < 0) ? Json(nullptr) : Json(((n - n_first) % 256 + 256) % 256);
      if (d.value("packet_type", std::string()) == "SYNC") {
        d["role"] = "control";
        d["role_certainty"] = "certain";
        d["direction"] = "uplink";
        d["role_basis"] = "SYNC packets are sent only by the handset (tx_main SendSyncPacket)";
        continue;
      }
      if (linked.count(e)) {
        d["crc_ok"] = true;
        d["crc_basis"] = "link";
        d["link_note"] = "CRC-14 seed high bits = the sync word's UID4 and the slot nonces of >= 2 packets step with "
                         "their times (1 ms)";
      }
      std::string ro;
      if (den) {
        ro = (den != 1 && n % den == 0) ? "telemetry" : "control";
        d["role"] = ro;
        d["role_certainty"] = "certain";
        d["role_basis"] = "slot nonce " + std::to_string(n) + " and telemetry ratio " +
                          (den == 1 ? std::string("off") : "1:" + std::to_string(den)) +
                          " from the SYNC packet: the receiver sends only in slots N % TlmDenom == 0";
      } else {
        const auto r = elrs::single_role(p, uid5 ^ n, uid5 & 1);
        ro = r ? r->first : "unknown";
        const std::string why = r ? r->second : "packet type not covered";
        d["role"] = ro;
        d["role_certainty"] = ro != "unknown" ? (n % 2 ? "certain" : "high") : "unknown";
        d["role_basis"] = "slot nonce " + std::to_string(n) + " (CRC seed ^ UID5 from the sync word): " + why;
      }
      d["direction"] = ro == "control" ? "uplink" : (ro == "telemetry" ? "downlink" : "unknown");
      d["fields"] = ro != "unknown" ? elrs::ota4_fields(p, ro == "control") : both_readings(p);
      if (d["crc_ok"] == true) e->confidence = std::max(e->confidence, 0.97);
    }
  }
}

namespace {

// python _SIK_PIECES / _sik_weak: SiK packets below the FSK path's reach (sik_lowsnr), verified by the radio CRC /
// Golay + SiK CRC / MAVLink CRCs; regions another receiver decoded are skipped. Returns (emissions, indices of the
// undecoded pieces (and FSK-path SiK decodes) the packets cover).
bool sik_piece(const std::string& l) {
  return l == "nb_burst" || l == "sik_like" || l == "fsk_unknown" || l == "nb_nonconst_envelope" || l == "unknown";
}

std::pair<std::vector<Emission>, std::set<size_t>> sik_weak(const cfvec& X, double fs, double fc,
                                                             const std::vector<Emission>& ems, int max_packets = 4) {
  namespace SL = sik_lowsnr;
  std::vector<Emission> out;
  std::set<size_t> drop;
  const double lo_c = fc - 0.48 * fs, hi_c = fc + 0.48 * fs;
  std::vector<const Emission*> known;
  for (const auto& e : ems)
    if (!sik_piece(e.label) && e.label != "sik_telemetry") known.push_back(&e);
  for (const auto& [blo, bhi] : SL::kBands) {
    const double a = std::max(lo_c, blo), b = std::min(hi_c, bhi);
    if (b - a < 200e3) continue;
    const double half = (b - a) / 2;
    const SliceOut band = slice(X, fs, FOff{(a + b) / 2 - fc, false}, half, std::min(fs, 2 * half + 400e3));
    for (const auto& bu : SL::find_bursts(band.y, band.ofs)) {
      const double fa = fc + band.f_act + bu.f_off;
      const double r = bu.rates[0];
      auto hit = [&](const Emission& e) {
        return std::fabs(e.center_mhz * 1e6 - fa) < SL::dev_hz(r) + r && e.start_us <= bu.t1 * 1e6 &&
               e.end_us >= bu.t0 * 1e6;
      };
      bool skip = false;
      for (const auto* e : known) skip = skip || hit(*e);
      for (const auto& e : out) skip = skip || hit(e);
      if (skip) continue;
      for (const double rr : bu.rates) {
        const SliceOut sl = slice(X, fs, FOff{fa - fc, false}, SL::dev_hz(rr) + rr, 8 * rr);
        const cfvec& ys = sl.y;
        const double os = sl.ofs, sps = os / SL::exact_rate(rr);
        const int64_t n = static_cast<int64_t>(ys.size());
        int64_t w0 = std::max<int64_t>(0, static_cast<int64_t>((bu.t0 - 1e-3) * os));
        const int64_t w1 = std::min<int64_t>(n, static_cast<int64_t>((bu.t1 + 1e-3) * os) +
                                                    static_cast<int64_t>(8 * 260 * sps));
        const int64_t se = static_cast<int64_t>((bu.t1 + 1e-3) * os);   // a packet's sync lies inside the burst
        int got = 0;
        while (got < max_packets && static_cast<double>(w1 - w0) > 200 * sps && se - w0 > 0) {
          const auto res = SL::try_weak(cfvec(ys.begin() + w0, ys.begin() + w1), os, rr, se - w0);
          if (!res) break;
          Json d = res->d;
          const double st = res->start, cfo = res->cfo;
          ++got;
          const bool has_len = d.contains("length") && !d["length"].is_null();
          const double s0 = static_cast<double>(w0) + st - 80 * sps;
          const double s1 = static_cast<double>(w0) + st +
                            (has_len ? static_cast<double>(SL::packet_bits(d)) : 64.0) * sps;
          const int64_t i0 = static_cast<int64_t>(std::max(0.0, s0)), i1 = std::min<int64_t>(n, static_cast<int64_t>(s1));
          double ps = 0, pr = 0;
          int64_t ns = 0, nr = 0;
          for (int64_t i = i0; i < i1; ++i, ++ns) ps += np::cabs2(ys[i]);
          const int64_t g = static_cast<int64_t>(400 * sps);
          for (int64_t i = std::max<int64_t>(0, i0 - g); i < i0; ++i, ++nr) pr += np::cabs2(ys[i]);
          for (int64_t i = std::max<int64_t>(0, static_cast<int64_t>(s1)); i < std::min<int64_t>(n, static_cast<int64_t>(s1) + g); ++i, ++nr)
            pr += np::cabs2(ys[i]);
          std::optional<double> snr;
          if (nr > 16 && ns > 0 && pr > 0) {
            const double pn = pr / static_cast<double>(nr);
            snr = 10 * std::log10(std::max(ps / static_cast<double>(ns) / pn - 1, 1e-3));
          }
          auto truthy = [&](const char* k) { return d.contains(k) && d[k].is_boolean() && d[k].get<bool>(); };
          const bool full = truthy("hw_crc_ok") || truthy("sik_crc_ok");
          d["crc_ok"] = full || truthy("mavlink_crc_ok");
          if (!full) d["netid"] = nullptr;   // header bytes not verified
          const double fcar = sl.f_act + fc + cfo;
          const double dv = SL::dev_hz(rr), er = SL::exact_rate(rr);
          Emission e;
          e.family = "telemetry";
          e.label = "sik_telemetry";
          e.start_us = std::max(0.0, s0) / os * 1e6;
          e.end_us = s1 / os * 1e6;
          e.f_lo_mhz = (fcar - dv - rr / 2) / 1e6;
          e.f_hi_mhz = (fcar + dv + rr / 2) / 1e6;
          e.center_mhz = fcar / 1e6;
          e.snr_db = snr;
          e.confidence = full ? 0.9 : 0.8;
          e.decoded = d;
          e.features = {{"modulation", "gfsk"}, {"symbol_rate", er}, {"dev_hz", dv}, {"mod_index", 2 * dv / er},
                        {"sik_lowsnr", true}, {"search_z", np::round(bu.z, 1)}};
          for (size_t qi = 0; qi < ems.size(); ++qi) {
            const auto& q = ems[qi];
            if ((sik_piece(q.label) || q.label == "sik_telemetry") && e.f_lo_mhz <= q.center_mhz &&
                q.center_mhz <= e.f_hi_mhz && q.start_us < e.end_us && q.end_us > e.start_us)
              drop.insert(qi);
          }
          out.push_back(std::move(e));
          if (!has_len) break;
          w0 = static_cast<int64_t>(s1);   // the next packet of the same run (TDM: both ends)
        }
        if (got) break;
      }
    }
  }
  return {out, drop};
}

}  // namespace

// python _lora_mavlink_streams: MAVLink frames split over consecutive explicit-header LoRa packets of one
// transparent serial link (E22 / E32 / E220 class), joined per (SF, BW, sync word, channel within BW / 4)
const char* const kMavlinkLora = "MAVLink over LoRa (transparent serial link)";
void lora_mavlink_streams(std::vector<Emission>& ems) {
  std::map<std::tuple<int64_t, double, std::string, int64_t>, std::vector<Emission*>> groups;
  std::vector<std::tuple<int64_t, double, std::string, int64_t>> order;
  for (auto& e : ems) {
    const Json& d = e.decoded;
    if (!d.is_object() || !e.features.contains("modulation") || e.features["modulation"] != "lora") continue;
    auto truthy = [&](const char* k) { return d.contains(k) && !d[k].is_null() && d[k] != false; };
    if (!truthy("complete") || truthy("implicit_header") || !d.contains("payload_hex")) continue;
    if (d.contains("protocol") && !d["protocol"].is_null() && d["protocol"] != kMavlinkLora) continue;
    const double bw = e.features["bw_hz"].get<double>();
    const auto key = std::make_tuple(e.features["sf"].get<int64_t>(), bw,
                                     d.contains("sync_word") ? d["sync_word"].dump() : std::string("null"),
                                     static_cast<int64_t>(std::nearbyint(e.center_mhz * 1e6 / (bw / 4))));
    if (!groups.count(key)) order.push_back(key);
    groups[key].push_back(&e);
  }
  for (const auto& k : order) {
    auto& g = groups[k];
    if (g.size() < 2) continue;
    std::stable_sort(g.begin(), g.end(), [](const Emission* a, const Emission* b) { return a->start_us < b->start_us; });
    std::vector<uint8_t> buf;
    int64_t single = 0;
    for (const auto* e : g) {
      const auto b = hex_bytes(e->decoded["payload_hex"].get<std::string>());
      buf.insert(buf.end(), b.begin(), b.end());
      const Json& d = e->decoded;
      if (d.contains("fields") && d["fields"].is_object() && d["fields"].contains("mavlink_frames"))
        single += d["fields"]["mavlink_frames"].get<int64_t>();
    }
    Json frames = Json::array();
    for (const auto& f : mavlink::scan(buf))
      if (f.contains("crc_ok") && f["crc_ok"] == true) frames.push_back(f);
    if (static_cast<int64_t>(frames.size()) > single) {
      Json starts = Json::array();
      for (const auto* e : g) starts.push_back(np::round(e->start_us, 1));
      Json ms = {{"packets", g.size()}, {"packet_starts_us", starts}, {"mavlink_frames", frames.size()}};
      const Json sm = mavlink::summary(frames);
      for (auto it = sm.begin(); it != sm.end(); ++it) ms[it.key()] = it.value();
      g[0]->decoded["mavlink_stream"] = ms;
      for (auto* e : g)
        if (!e->decoded.contains("protocol")) e->decoded["protocol"] = kMavlinkLora;
    }
  }
}

}  // namespace detail

namespace {
constexpr double kBoxLoraFill = 0.8;  // python BOX_LORA_FILL
// python _lora_fills_box(ems, box)
bool lora_fills_box(const std::vector<Emission>& ems, const detail::FskCand& box) {
  const double mid = 0.5 * (box.f_lo + box.f_hi) / 1e6;
  for (const auto& e : ems) {
    const double ov = std::min(e.end_us, box.t1_us) - std::max(e.start_us, box.t0_us);
    if (ov >= kBoxLoraFill * (box.t1_us - box.t0_us) && e.f_lo_mhz <= mid && mid <= e.f_hi_mhz) return true;
  }
  return false;
}
}  // namespace

std::vector<Emission> detect(const cfvec& x, double fs, double fc, const cfvec* X,
                             const std::pair<double, double>* lora_only, const detail::FskCand* box) {
  using namespace detail;
  const LocalFftScope fft_scope(x);  // segment transforms shared by every burst measure of this run
  cfvec own;
  if (!X || X->size() != x.size()) {
    own = fft::fft(x);
    X = &own;
  }
  std::pair<double, double> bb;
  if (box) bb = {box->f_lo - fc, box->f_hi - fc};
  std::vector<Emission> ems, fsk;
  if (box) {
    // box mode (python): LoRa first; a LoRa packet filling the box (>= kBoxLoraFill of its time, the box centre in its
    // band) makes the FSK path moot (its pieces of the chirp would all be dropped below)
    ems = elrs_gemini(detect_lora(*X, fs, fc, lora_only, &bb), *X, fs, fc);
    if (!lora_only && !lora_fills_box(ems, *box)) fsk = detect_fsk(x, fs, fc, box);
  } else {
    // LoRa and FSK are independent (one reads X, the other x): run together
    parallel_for(2, [&](size_t k) {
      if (k == 0) ems = elrs_gemini(detect_lora(*X, fs, fc, lora_only, nullptr), *X, fs, fc);
      else if (!lora_only) fsk = detect_fsk(x, fs, fc, nullptr);
    });
  }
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
  if (!lora_only) {
    auto [sw, drop] = sik_weak(*X, fs, fc, all);
    std::vector<Emission> kept;
    for (size_t i = 0; i < all.size(); ++i)
      if (i < ems.size() || !drop.count(i)) kept.push_back(std::move(all[i]));
    for (auto& e : sw) kept.push_back(std::move(e));
    all = std::move(kept);
  }
  all = suppress_images(all, fc);
  const auto img = pmap(all, [&](const Emission& e) { return is_raw_image(x, fs, fc, e) ? 1 : 0; });
  std::vector<Emission> out;
  for (size_t i = 0; i < all.size(); ++i)
    if (!img[i]) out.push_back(std::move(all[i]));
  std::stable_sort(out.begin(), out.end(), [](const Emission& a, const Emission& b) { return a.start_us < b.start_us; });
  if (!lora_only) {
    auto [nw, drop] = elrs_fsk_guided(*X, fs, fc, out);
    std::vector<Emission> kept;
    for (size_t i = 0; i < out.size(); ++i)
      if (!drop.count(i)) kept.push_back(std::move(out[i]));
    for (auto& e : nw) kept.push_back(std::move(e));
    out = std::move(kept);
  }
  std::stable_sort(out.begin(), out.end(), [](const Emission& a, const Emission& b) { return a.start_us < b.start_us; });
  elrs_hops(out);
  elrs_link(out);
  elrs_fsk_link(out);
  lora_mavlink_streams(out);
  return out;
}

}  // namespace si::rx::rc_link
