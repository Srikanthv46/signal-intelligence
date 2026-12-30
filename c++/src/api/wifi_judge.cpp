// WifiJudge: Wi-Fi drone vs regular Wi-Fi across blocks, one running verdict per BSSID. Port of
// python/spectrum_intel/api/wifi_judge.py (same ladder, thresholds, output fields and order); see there for the method.
#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "api/utc.hpp"
#include "core/pyfmt.hpp"
#include "core/types.hpp"
#include "spectrum_intel/spectrum_intel.hpp"

namespace si {
namespace {

constexpr int kBehaviourBlocks = 3;        // blocks with the drone traffic shape before the cross-block step
constexpr double kBehaviourSpanS = 1.0;    // ... spread over at least this
constexpr double kBehaviourShare = 0.5;    // ... and in at least this share of the network's data-carrying blocks
constexpr double kBehaviourStep = 0.05;
constexpr double kLikeMin = 0.5;
constexpr double kLikeMax = 0.75;

const Json& get(const Json& o, const char* k) {
  static const Json null_json;
  if (!o.is_object()) return null_json;
  auto it = o.find(k);
  return it == o.end() ? null_json : *it;
}

bool truthy(const Json& v) {
  if (v.is_null()) return false;
  if (v.is_boolean()) return v.get<bool>();
  if (v.is_number()) return v.get<double>() != 0.0;
  if (v.is_string() || v.is_array() || v.is_object()) return !v.empty();
  return true;
}

double num(const Json& v) { return v.is_number() ? v.get<double>() : 0.0; }

}  // namespace

struct WifiJudge::Net {
  std::string bssid;
  double first_s = 0, last_s = 0;
  int64_t blocks = 0, data_blocks = 0;
  std::vector<double> behaviour_t;
  bool video = false;
  std::set<std::string> clients;
  Json identity;                                         // null or {platform, source, confidence, evidence}
  std::vector<std::pair<std::string, Json>> clues;       // python dict: insertion order, replace in place
  std::set<int64_t> frequency_hz;
  Json attrs = Json::object();                           // ssid, security, phy, ap_vendor, ap_uptime_s
};

WifiJudge::WifiJudge(double max_age_s) : max_age_s_(max_age_s) {}
WifiJudge::~WifiJudge() = default;

Json WifiJudge::verdict_(const Net& n) {
  std::vector<const Json*> strong_counter;
  double weak = 0;
  for (const auto& [k, c] : n.clues) {
    if (c["effect"] == "opposes" && c["strength"] == "strong") strong_counter.push_back(&c);
    if (c["strength"] == "weak") weak += c["effect"] == "supports" ? 0.05 : -0.05;
  }
  if (!n.identity.is_null())
    return {{"role", "drone link"}, {"confidence", n.identity["confidence"]}, {"basis", "identity"},
            {"platform", n.identity["platform"]}, {"evidence", n.identity["evidence"]}};
  if (!strong_counter.empty()) {
    std::string ev;
    for (const Json* c : strong_counter) ev += (ev.empty() ? "" : "; ") + (*c)["clue"].get<std::string>();
    return {{"role", "regular Wi-Fi"},
            {"confidence", py_round(std::min(0.6 + 0.1 * static_cast<double>(strong_counter.size()), 0.9), 2)},
            {"basis", "counter-evidence"}, {"evidence", ev}};
  }
  for (const auto& [k, c] : n.clues)
    if (c["kind"] == "radio")
      return {{"role", "drone link-like"}, {"confidence", py_round(std::min(0.6 + std::max(weak, 0.0), kLikeMax), 2)},
              {"basis", "radio"}, {"evidence", c["clue"]}};
  const auto& bt = n.behaviour_t;
  if (!bt.empty()) {
    double c = (n.video ? 0.65 : 0.55) + weak;
    const double span = bt.back() - bt.front();
    const bool steady = static_cast<int>(bt.size()) >= kBehaviourBlocks && span >= kBehaviourSpanS &&
                        static_cast<double>(bt.size()) >= kBehaviourShare * static_cast<double>(std::max<int64_t>(n.data_blocks, 1));
    if (steady) c += kBehaviourStep;
    c = py_round(std::min(c, kLikeMax), 2);
    if (c >= kLikeMin)
      return {{"role", "drone link-like"}, {"confidence", c}, {"basis", "behaviour"},
              {"evidence", fmt("drone traffic shape in %zu of %lld data blocks over %.1f s", bt.size(),
                               static_cast<long long>(n.data_blocks), span) + (steady ? " (steady)" : "")}};
  }
  return {{"role", "no drone evidence"}, {"confidence", nullptr}, {"basis", nullptr}, {"evidence", nullptr}};
}

Json WifiJudge::public_(const Net& n) {
  Json o = Json::object();
  o["bssid"] = n.bssid;
  for (const char* k : {"ssid", "security", "phy", "ap_vendor", "ap_uptime_s"}) o[k] = get(n.attrs, k);
  o["clients"] = Json(std::vector<std::string>(n.clients.begin(), n.clients.end()));
  o["frequencies_hz"] = Json(std::vector<int64_t>(n.frequency_hz.begin(), n.frequency_hz.end()));
  o["first_s"] = n.first_s;
  o["last_s"] = n.last_s;
  o["blocks"] = n.blocks;
  o["data_blocks"] = n.data_blocks;
  o["behaviour_blocks"] = static_cast<int64_t>(n.behaviour_t.size());
  const Json v = verdict_(n);
  for (auto it = v.begin(); it != v.end(); ++it) o[it.key()] = it.value();
  Json cl = Json::array();
  for (const auto& [k, c] : n.clues) cl.push_back(c);
  o["clues"] = cl;
  return o;
}

Json& WifiJudge::update(Json& resp, std::optional<double> t_s) {
  ++block_;
  const Json& inp = get(resp, "input");
  double t;
  if (t_s) {
    t = *t_s;
  } else if (const auto u = utc::parse_utc(get(inp, "start_time_utc"))) {
    t = *u;
  } else {  // files without a start time: blocks back to back
    t = t_;
    t_ += num(get(inp, "duration_s"));
  }
  std::vector<std::string> seen;
  for (const auto& sig : get(resp, "signals")) {
    const Json& dec = truthy(get(sig, "decode")) ? get(sig, "decode") : get(sig, "decoded");
    for (const auto& w : get(get(dec, "fields"), "wifi_links")) {
      const std::string b = w["bssid"].get<std::string>();
      auto it = std::find_if(nets_.begin(), nets_.end(), [&](const auto& x) { return x->bssid == b; });
      if (it == nets_.end()) {
        nets_.push_back(std::make_unique<Net>());
        it = std::prev(nets_.end());
        (*it)->bssid = b;
        (*it)->first_s = t;
      }
      Net& n = **it;
      n.last_s = t;
      ++n.blocks;
      for (const char* k : {"ssid", "security", "phy", "ap_vendor", "ap_uptime_s"})
        if (!get(w, k).is_null()) n.attrs[k] = w[k];
      for (const auto& c : get(w, "clients")) n.clients.insert(c.get<std::string>());
      n.frequency_hz.insert(static_cast<int64_t>(std::nearbyint(num(get(get(sig, "frequency"), "center_hz")))));
      if (truthy(get(get(w, "downlink"), "data_ppdus")) || truthy(get(get(w, "uplink"), "data_ppdus"))) ++n.data_blocks;
      for (const auto& c : get(get(w, "assessment"), "clues")) {
        const std::string kind = c["kind"].get<std::string>(), text = c["clue"].get<std::string>();
        if (kind == "behaviour") {
          n.behaviour_t.push_back(t);
          n.video = n.video || text.find("video payload") != std::string::npos;
          continue;
        }
        const std::string key = (kind == "context" || (kind == "counter" && text.find("AP up") != std::string::npos))
                                    ? "uptime"  // the latest beacon decides the uptime clue
                                    : kind + ":" + text;
        auto ct = std::find_if(n.clues.begin(), n.clues.end(), [&](const auto& x) { return x.first == key; });
        if (ct == n.clues.end()) n.clues.emplace_back(key, c);
        else ct->second = c;
      }
      const Json& dl = get(w, "drone_link");
      if (get(dl, "basis") == "identity" &&
          (n.identity.is_null() || num(get(dl, "confidence")) > num(n.identity["confidence"])))
        n.identity = {{"platform", get(dl, "platform")}, {"source", get(dl, "source")},
                      {"confidence", get(dl, "confidence")}, {"evidence", get(dl, "evidence")}};
      if (std::find(seen.begin(), seen.end(), b) == seen.end()) seen.push_back(b);
    }
  }
  nets_.erase(std::remove_if(nets_.begin(), nets_.end(), [&](const auto& n) { return t - n->last_s > max_age_s_; }),
              nets_.end());
  Json out = Json::array();
  for (const auto& b : seen)
    for (const auto& n : nets_)
      if (n->bssid == b) out.push_back(public_(*n));
  resp["wifi_networks"] = out;
  return resp;
}

Json WifiJudge::networks() const {
  Json out = Json::array();
  for (const auto& n : nets_) out.push_back(public_(*n));
  return out;
}

}  // namespace si
