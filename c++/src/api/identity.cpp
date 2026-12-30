// Transmitter / link identity from decoded, integrity-checked fields (schema 1.8.0). Port of
// python/spectrum_intel/api/identity.py (derive) and tracker.identity_tokens: same tokens, scopes and order.
// Scopes, gates and per-protocol evidence: python/spectrum_intel/receivers/rc_link/README.md ("Identity").
#include "api/identity.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdio>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "spectrum_intel/spectrum_intel.hpp"

namespace si {
namespace {

const std::array<const char*, 4> kScopes = {"unit", "link", "partial", "configured"};
const std::array<const char*, 4> kKeys = {"unit_ids", "link_ids", "partial_ids", "configured_ids"};

int rank(const std::string& scope) {
  for (size_t i = 0; i < kScopes.size(); ++i)
    if (scope == kScopes[i]) return static_cast<int>(i);
  return 99;
}

const Json& get(const Json& j, const char* k) {
  static const Json null;
  return j.is_object() && j.contains(k) ? j[k] : null;
}

const Json& list(const Json& v) {
  static const Json empty = Json::array();
  return v.is_array() ? v : empty;
}

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return s;
}

bool is_hex_digit(char c) { return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'); }

// Python bool(v)
bool truthy(const Json& v) {
  if (v.is_null()) return false;
  if (v.is_boolean()) return v.get<bool>();
  if (v.is_number()) return v.get<double>() != 0.0;
  if (v.is_string() || v.is_array() || v.is_object()) return !v.empty() && !(v.is_string() && v.get<std::string>().empty());
  return true;
}

bool is_int(const Json& v) { return v.is_number_integer(); }

double num(const Json& v) { return v.is_number() ? v.get<double>() : 0.0; }

// python _hex: lower-case hex digits (':' allowed) without 0x; non-negative ints as two digits
std::optional<std::string> hexid(const Json& v) {
  if (v.is_number_integer()) {
    const int64_t x = v.get<int64_t>();
    if (x < 0) return std::nullopt;
    char b[24];
    std::snprintf(b, sizeof b, "%02llx", static_cast<long long>(x));
    return std::string(b);
  }
  if (!v.is_string()) return std::nullopt;
  std::string s = v.get<std::string>();
  const auto a = s.find_first_not_of(" \t\n\r\f\v");
  if (a == std::string::npos) return std::nullopt;
  s = lower(s.substr(a, s.find_last_not_of(" \t\n\r\f\v") - a + 1));
  if (s.rfind("0x", 0) == 0) s = s.substr(2);
  if (s.empty()) return std::nullopt;
  for (char c : s)
    if (!is_hex_digit(c) && c != ':') return std::nullopt;
  return s;
}

std::optional<int> hex_byte(const std::string& s) {
  const std::string h = lower(s.substr(0, 2));
  if (h.size() != 2 || !is_hex_digit(h[0]) || !is_hex_digit(h[1])) return std::nullopt;
  return std::stoi(h, nullptr, 16);
}

std::optional<std::string> ble_addr_scope(const std::string& addr, bool random) {
  const auto b = hex_byte(addr);
  if (!b) return std::nullopt;
  if (!random) {
    if (*b & 1) return std::nullopt;  // group bit set: not a valid public address
    return std::string("unit");
  }
  if ((*b >> 6) == 3) return std::string("link");
  return std::nullopt;
}

std::optional<std::string> mac_scope(const std::string& mac) {
  const auto b = hex_byte(mac);
  if (!b || (*b & 1)) return std::nullopt;
  return std::string((*b & 2) ? "link" : "unit");
}

// python str(v) of a JSON scalar
std::string pystr(const Json& v) {
  if (v.is_string()) return v.get<std::string>();
  if (v.is_boolean()) return v.get<bool>() ? "True" : "False";
  return v.dump();
}

// python: value not in (None, "", [], {})
bool filled(const Json& v) {
  return !(v.is_null() || ((v.is_string() || v.is_array() || v.is_object()) && v.empty()) ||
           (v.is_string() && v.get<std::string>().empty()));
}

std::set<std::string> remote_id_macs(const Json& f) {
  static const char* const kMacKeys[] = {"ta", "sa", "addr2", "addr2_ta", "bssid", "addr3"};
  std::set<std::string> out;
  for (const auto& v : list(get(f, "remote_id_macs"))) {
    const auto h = hexid(v);
    if (h) out.insert(*h);
  }
  for (const auto& p : list(get(f, "ppdus"))) {
    if (!p.is_object()) continue;
    const Json ms = get(p, "macs").is_array() ? p["macs"] : Json::array({get(p, "mac")});
    for (const auto& m : ms)
      if (m.is_object() && truthy(get(m, "remote_id")))
        for (const char* k : kMacKeys) {
          const auto h = hexid(get(m, k));
          if (h) out.insert(*h);
        }
  }
  for (const auto& b : list(get(f, "bursts"))) {
    const Json& d = get(b, "decoded");
    const Json& ad = get(d, "ad");
    if (ad.is_object() && truthy(get(ad, "remote_id"))) {
      const auto h = hexid(get(d, "adv_addr"));
      if (h) out.insert(*h);
    }
  }
  return out;
}

bool present(const Json& ids, const char* k) {
  if (!ids.contains(k)) return false;
  const Json& v = ids[k];
  return !(v.is_null() || (v.is_array() && v.empty()) || (v.is_string() && v.get<std::string>().empty()));
}

// python _elrs_seeds: elrs.uid:<UID4><UID5> sent with OTA version v -> elrs.seed8:<UID4 ^ v>, elrs.seed6:<low 6 bits>
std::vector<std::string> elrs_seeds(const std::string& token, int64_t version) {
  static const std::string kPre = "elrs.uid:";
  if (version != 3 && version != 4) return {};
  if (token.size() != kPre.size() + 4 || token.compare(0, kPre.size(), kPre) != 0) return {};
  for (size_t i = kPre.size(); i < token.size(); ++i)
    if (!is_hex_digit(token[i])) return {};
  const int x = std::stoi(token.substr(kPre.size(), 2), nullptr, 16) ^ static_cast<int>(version);
  char a[32], b[32];
  std::snprintf(a, sizeof a, "elrs.seed6:%02x", x & 0x3F);
  std::snprintf(b, sizeof b, "elrs.seed8:%02x", x & 0xFF);
  std::set<std::string> out = {a, b};
  return {out.begin(), out.end()};
}

// python _elrs_version: the OTA version of the signal's SYNC / FSK packets, or none when unknown or mixed
std::optional<int64_t> elrs_version(const Json& f) {
  std::set<int64_t> vs;
  for (const char* k : {"elrs_sync", "elrs_gfsk"}) {
    const Json& d = get(f, k);
    if (d.is_object() && is_int(get(d, "ota_version"))) vs.insert(d["ota_version"].get<int64_t>());
  }
  if (vs.size() != 1) return std::nullopt;
  return *vs.begin();
}

}  // namespace

namespace api {

Json derive_identity(const Json& f, const std::string& decoder) {
  // broadcasters excluded by design: Remote ID, DJI DroneID, ADS-L, FANET
  for (const char* k : {"remote_id", "uas_id", "serial", "droneid_frame", "droneid_payload_state", "adsl", "fanet"})
    if (filled(get(f, k))) return Json{{"identity_excluded", Json::array({"*"})}};
  const std::set<std::string> excluded = remote_id_macs(f);
  std::map<std::string, std::set<std::string>> out;
  auto add = [&](const char* scope, const std::string& prefix, const std::optional<std::string>& h) {
    if (h) out[scope].insert(prefix + ":" + *h);
  };
  auto uid = [&](const Json& a, const Json& b) -> std::optional<std::string> {
    const auto x = hexid(a), y = hexid(b);
    if (!x || !y) return std::nullopt;
    return hexid(Json(*x + *y));
  };

  // ExpressLRS
  const Json& es = get(f, "elrs_sync");
  if (es.is_object() && !truthy(get(es, "binding")) && !get(es, "uid4").is_null() && !get(es, "uid5").is_null())
    add("link", "elrs.uid", uid(es["uid4"], es["uid5"]));
  const Json& el = get(f, "elrs_link");
  if (el.is_object()) {
    if (truthy(get(el, "verified_by")) && !get(el, "uid4").is_null() && !get(el, "uid5").is_null())
      add("link", "elrs.uid", uid(el["uid4"], el["uid5"]));
    const Json& sv = get(el, "crc_seed_uid4_xor_version");
    if (sv.is_string()) {
      const std::string s = sv.get<std::string>();
      // python _ELRS_SEED: "0xNN" + optional " (" [low 6 bits] [", "] [unverified] ")"
      bool six = false, ok = false;
      if (s.size() >= 4 && s[0] == '0' && s[1] == 'x' && std::isxdigit(static_cast<unsigned char>(s[2])) &&
          std::isxdigit(static_cast<unsigned char>(s[3]))) {
        const std::string rest = s.substr(4);
        if (rest.empty()) ok = true;
        for (const char* a6 : {"", "low 6 bits"})
          for (const char* sep : {"", ", "})
            for (const char* un : {"", "unverified"})
              if (rest == std::string(" (") + a6 + sep + un + ")") {
                ok = true;
                six = std::string(a6).size() > 0;
              }
      }
      if (ok) {
        const int v = std::stoi(s.substr(2, 2), nullptr, 16);
        char b[8];
        if (six) {
          std::snprintf(b, sizeof b, "%02x", v & 0x3F);
          out["partial"].insert(std::string("elrs.seed6:") + b);
        } else {
          out["partial"].insert("elrs.seed8:" + lower(s.substr(2, 2)));
        }
      }
    }
  }
  const Json& eg = get(f, "elrs_gfsk");
  if (eg.is_object() && !truthy(get(eg, "binding")) && !get(eg, "uid4").is_null() && !get(eg, "uid5").is_null()) {
    if (num(get(eg, "sync_packets")) > 0) add("link", "elrs.uid", uid(eg["uid4"], eg["uid5"]));
    // every decoded FSK packet passed the CRC with the seed bits of the sync word's UID4
    const auto u = hexid(eg["uid4"]);
    const Json& ver = get(eg, "ota_version");
    if (u && u->size() == 2 && is_int(ver)) {
      const int64_t x = std::stoi(*u, nullptr, 16) ^ ver.get<int64_t>();
      char b[8];
      if (get(eg, "ota") == "OTA8") {
        std::snprintf(b, sizeof b, "%02llx", static_cast<long long>(x & 0xFF));
        out["partial"].insert(std::string("elrs.seed8:") + b);
      } else {
        std::snprintf(b, sizeof b, "%02llx", static_cast<long long>(x & 0x3F));
        out["partial"].insert(std::string("elrs.seed6:") + b);
      }
    }
  }
  // RC transmitter IDs
  const std::pair<const char*, const char*> txs[] = {{"frsky", "frsky.tx"},         {"afhds2a", "afhds2a.tx"},
                                                     {"radiolink", "radiolink.tx"}, {"cc2500_rc", "cc2500rc.tx"},
                                                     {"pelikan", "pelikan.tx"},     {"xn297", "bayang.tx"}};
  for (const auto& [key, prefix] : txs) {
    const Json& d = get(f, key);
    if (d.is_object())
      for (const auto& v : list(get(d, "tx_ids"))) add("link", prefix, hexid(v));
  }
  const Json& a1 = get(f, "afhds1");
  if (a1.is_object() && num(get(a1, "crc_ok")) > 0)
    for (const auto& v : list(get(a1, "tx_ids"))) add("link", "afhds1.tx", hexid(v));
  const Json& hb = get(f, "hubsan");
  if (hb.is_object())
    for (const auto& v : list(get(hb, "id_codes"))) {
      const auto h = hexid(v);
      if (h && *h != "55201041" && *h != "aa201041") add("link", "hubsan.id", h);
    }
  const Json& ml = get(f, "mlrs");
  if (ml.is_object())
    for (const auto& v : list(get(ml, "frame_sync_words"))) add("link", "mlrs.sync", hexid(v));
  // Bluetooth
  const Json& bc = get(f, "ble_connection");
  if (bc.is_object())
    for (const auto& v : list(get(bc, "access_addresses"))) add("link", "ble.aa", hexid(v));
  const Json& br = get(f, "bredr");
  if (br.is_object())
    for (const auto& v : list(get(br, "laps"))) {
      const auto h = hexid(v);
      if (h && !(h->size() == 6 && h->compare(0, 4, "9e8b") == 0 && h->substr(4) < "40")) add("link", "bt.lap", h);
    }
  if (decoder == "rc_link")
    for (const auto& b : list(get(f, "bursts"))) {
      const Json& d = get(b, "decoded");
      if (!(d.is_object() && get(d, "crc_ok").is_boolean() && d["crc_ok"].get<bool>() && get(d, "adv_addr").is_string()))
        continue;
      const std::string addr = d["adv_addr"].get<std::string>();
      const auto ah = hexid(Json(addr));
      if (ah && excluded.count(*ah)) continue;  // a Remote ID broadcaster: excluded by design
      const Json& pt = get(d, "pdu_type");
      if (pt.is_number() && pt.get<double>() == 7.0 && !truthy(get(d, "adv_data_hex")))
        continue;  // ADV_EXT_IND: the AdvData (maybe Remote ID) is elsewhere
      const auto sc = ble_addr_scope(addr, truthy(get(d, "tx_addr_random")));
      if (sc) add(sc->c_str(), "ble.addr", hexid(Json(addr)));
    }
  const Json& zb = get(f, "ieee802154");
  if (zb.is_object()) {
    for (const auto& v : list(get(zb, "addresses"))) {
      const auto h = hexid(v);
      if (h && h->size() == 16) add("link", "802154.ext", h);
    }
    for (const auto& v : list(get(zb, "pan_ids"))) add("configured", "802154.pan", hexid(v));
  }
  // configured values
  const Json& sk = get(f, "sik");
  if (sk.is_object() && num(get(sk, "packets_radio_crc_ok")) > 0 && is_int(get(sk, "netid")))
    out["configured"].insert("sik.netid:" + sk["netid"].dump());
  const Json& mv = get(f, "mavlink");
  if (mv.is_object() && is_int(get(mv, "sysid"))) out["configured"].insert("mavlink.sysid:" + mv["sysid"].dump());
  const Json& fl = get(f, "flrc_link");
  if (fl.is_object())
    for (const auto& n : list(get(fl, "nodes"))) {
      const auto sh = hexid(get(n, "sync_hex"));
      if (!n.is_object() || !sh) continue;
      for (const auto& ci : list(get(n, "crc_inits"))) {
        const auto c = hexid(ci);
        if (c) out["configured"].insert("flrc.link:" + *sh + "/" + *c);
      }
    }
  // DJI OcuSync 2 ZC roots
  if (decoder == "dji")
    for (const auto& b : list(get(f, "bursts"))) {
      if (!b.is_object()) continue;
      const Json& lab_j = get(b, "label");
      const std::string lab = lab_j.is_string() ? lab_j.get<std::string>() : std::string();
      const Json& r = get(get(b, "features"), "zc_root");
      if (!is_int(r)) continue;
      if (lab.rfind("video_", 0) == 0 && lab.rfind("video_o4", 0) != 0)
        out["partial"].insert("dji.o2.video_root:" + r.dump());
      else if (lab == "uplink")
        out["partial"].insert("dji.o2.uplink_root:" + r.dump());
    }

  Json res = Json::object();
  for (size_t i = 0; i < kScopes.size(); ++i) {
    const auto it = out.find(kScopes[i]);
    if (it != out.end() && !it->second.empty())
      res[kKeys[i]] = Json(std::vector<std::string>(it->second.begin(), it->second.end()));
  }
  if (!excluded.empty()) res["identity_excluded"] = Json(std::vector<std::string>(excluded.begin(), excluded.end()));
  const auto ver = elrs_version(f);
  if (ver && out.count("link")) {
    Json imp = Json::object();
    for (const auto& t : out["link"]) {
      const auto seeds = elrs_seeds(t, *ver);
      if (!seeds.empty()) imp[t] = seeds;
    }
    if (!imp.empty()) res["implied_ids"] = imp;
  }
  return res;
}

}  // namespace api

std::vector<std::string> implied_partials(const Json& signal, const std::string& token) {
  const Json& v = get(get(get(signal, "identifiers"), "implied_ids"), token.c_str());
  std::vector<std::string> out;
  for (const auto& x : list(v))
    if (x.is_string()) out.push_back(x.get<std::string>());
  std::sort(out.begin(), out.end());
  return out;
}

std::vector<IdentityToken> identity_tokens(const Json& sig) {
  const Json ids = sig.is_object() && sig.contains("identifiers") && sig["identifiers"].is_object() ? sig["identifiers"]
                                                                                                     : Json::object();
  std::set<std::string> excl;
  for (const auto& v : list(get(ids, "identity_excluded")))
    if (v.is_string()) excl.insert(lower(v.get<std::string>()));
  if (excl.count("*")) return {};
  std::map<std::string, std::string> out;
  auto put = [&](const std::string& tok, const std::string& scope) {
    auto it = out.find(tok);
    if (it == out.end() || rank(scope) < rank(it->second)) out[tok] = scope;
  };
  const std::pair<const char*, const char*> macs[] = {{"bssids", "wifi.bssid"}, {"device_macs", "wifi.mac"}};
  for (const auto& [key, prefix] : macs)
    for (const auto& m : list(get(ids, key))) {
      const std::string s = pystr(m);
      const auto sc = mac_scope(s);
      if (sc && !excl.count(lower(s))) put(std::string(prefix) + ":" + lower(s), *sc);
    }
  const Json& icao = get(ids, "icao");
  if (icao.is_array()) {
    for (const auto& a : icao) put("icao:" + lower(pystr(a)), "unit");
  } else if (truthy(icao)) {
    put("icao:" + lower(pystr(icao)), "unit");
  }
  for (size_t i = 0; i < kKeys.size(); ++i)
    for (const auto& t : list(get(ids, kKeys[i]))) put(pystr(t), kScopes[i]);
  const Json& tj = get(sig, "technology");
  const std::string tech = tj.is_string() && !tj.get<std::string>().empty() ? tj.get<std::string>() : "unknown";
  struct Conf {
    std::vector<const char*> keys;
    const char* name;
  };
  static const std::vector<Conf> conf = {{{"earfcn", "pci"}, "cell"},
                                         {{"nr_arfcn", "pci"}, "cell"},
                                         {{"arfcn", "bsic"}, "cell"},
                                         {{"mcc", "mnc", "colour_code"}, "network"},
                                         {{"colour_code"}, "colour_code"},
                                         {{"ctcss_hz"}, "ctcss_hz"},
                                         {{"dcs_code"}, "dcs_code"}};
  for (const auto& c : conf) {
    bool ok = true;
    for (const char* k : c.keys)
      if (!present(ids, k) || ids[k].is_array() || ids[k].is_object()) ok = false;
    if (!ok) continue;
    std::string tok = tech + "." + c.name + ":";
    for (size_t i = 0; i < c.keys.size(); ++i) tok += (i ? "/" : "") + lower(pystr(ids[c.keys[i]]));
    put(tok, "configured");
  }
  std::vector<IdentityToken> res;
  for (const auto& [t, s] : out) res.push_back({t, s});
  std::stable_sort(res.begin(), res.end(),
                   [](const IdentityToken& a, const IdentityToken& b) { return rank(a.scope) < rank(b.scope); });
  return res;
}

Json identity_tokens_json(const Json& signal) {
  Json out = Json::array();
  for (const auto& t : identity_tokens(signal)) out.push_back(Json{{"token", t.token}, {"scope", t.scope}});
  return out;
}

}  // namespace si
