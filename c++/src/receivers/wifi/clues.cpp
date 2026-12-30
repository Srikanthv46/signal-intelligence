// python receivers/wifi/clues.py (see there for the method and the sources).
#include "receivers/wifi/clues.hpp"

#include <algorithm>

#include "core/pyfmt.hpp"
#include "receivers/wifi/pyutil.hpp"

namespace si::rx::wifi::clues {

namespace {

using detail::ascii_lower;
using detail::jget;
using detail::pstr;
using detail::truthy;

const char* const kInfraVendors[] = {
    "routerboard", "mikrotik", "ubiquiti", "cambium", "cisco", "meraki", "aruba", "hewlett packard enterprise",
    "ruckus", "juniper", "mist systems", "extreme networks", "fortinet", "tp-link", "netgear", "d-link",
    "tenda", "huawei", "zte", "sagemcom", "arcadyan", "teranxt", "shanghai infinity", "technicolor",
    "askey", "sercomm", "zyxel", "linksys", "mercusys", "commscope", "airspan", "siklu", "mimosa",
};

Json clue(const std::string& kind, const std::string& text, const char* effect, const char* strength) {
  return Json{{"kind", kind}, {"clue", text}, {"effect", effect}, {"strength", strength}};
}

double conf_of(const Json& x) {
  return x.contains("confidence") && x["confidence"].is_number() ? x["confidence"].get<double>() : 0.0;
}

}  // namespace

std::optional<std::string> infra_maker(const Json& name) {
  if (!name.is_string() || name.get<std::string>().empty()) return std::nullopt;
  const std::string n = ascii_lower(name.get<std::string>());
  for (const char* p : kInfraVendors)
    if (n.find(p) != std::string::npos) return name.get<std::string>();
  return std::nullopt;
}

std::set<std::string> multi_ssid(const std::vector<std::pair<std::string, Json>>& beacon_ssids) {
  std::map<std::string, std::vector<std::pair<std::string, std::string>>> by_tail;
  for (const auto& [b, s] : beacon_ssids)
    if (!b.empty() && !s.is_null()) by_tail[ascii_lower(b.size() > 3 ? b.substr(3) : "")].push_back({b, pstr(s)});
  std::set<std::string> out;
  for (const auto& [tail, grp] : by_tail) {
    std::set<std::string> ss;
    for (const auto& x : grp) ss.insert(x.second);
    if (ss.size() >= 2)
      for (const auto& x : grp) out.insert(x.first);
  }
  return out;
}

Json assess(const Json& row, const std::vector<Json>& drone, const Json& beh, bool behaviour_match, double clock_mhz,
            bool multi) {
  Json cl = Json::array();
  for (const auto& d : drone) {
    const Json& ev = jget(d, "evidence");
    cl.push_back(clue("identity", pstr(jget(d, "platform")) + ": " + pstr(truthy(ev) ? ev : jget(d, "source")),
                      "supports", "strong"));
  }
  if (clock_mhz > 0 && clock_mhz != 20 && clock_mhz != 40 && clock_mhz != 80 && clock_mhz != 160)
    cl.push_back(clue("radio", fmt("802.11 at a %g MHz clock (not a standard Wi-Fi width; DJI Spark / Mavic Air / "
                                   "Mini class)", clock_mhz), "supports", "strong"));
  const bool video = truthy(jget(beh, "video_payload"));
  if (behaviour_match)
    cl.push_back(clue("behaviour", std::string("one client, steady heavy downlink, small uplink") +
                                       (video ? ", video payload" : ""), "supports", "strong"));
  const Json& up = jget(row, "ap_uptime_s");
  if (up.is_number()) {
    const double u = up.get<double>();
    if (u < kUptimeRecentS)
      cl.push_back(clue("context", fmt("AP powered on %.0f min ago", u / 60), "supports", "weak"));
    else if (u >= kUptimeLongS)
      cl.push_back(clue("counter", fmt("AP up %.1f h (no drone battery lasts that long)", u / 3600), "opposes",
                        "strong"));
  }
  std::vector<Json> names = {jget(row, "ap_vendor")};
  for (const auto& v : jget(row, "beacon_vendor_elements")) names.push_back(v);
  for (const auto& n : names)
    if (const auto m = infra_maker(n)) {
      cl.push_back(clue("counter", "access-point / fixed-wireless maker " + *m, "opposes", "strong"));
      break;
    }
  if (multi) cl.push_back(clue("counter", "several SSIDs from one radio (home / enterprise AP)", "opposes", "strong"));
  if (truthy(jget(row, "wps"))) cl.push_back(clue("counter", "WPS in the beacon (home router)", "opposes", "weak"));

  int n_strong_counter = 0;
  double weak = 0.0;
  bool radio = false;
  for (const auto& c : cl) {
    const bool opposes = c["effect"] == "opposes";
    if (opposes && c["strength"] == "strong") ++n_strong_counter;
    if (c["strength"] == "weak") weak += opposes ? -kWeakStep : kWeakStep;
    radio = radio || c["kind"] == "radio";
  }
  Json a = {{"role", "no drone evidence"}, {"confidence", nullptr}, {"basis", nullptr}};
  if (!drone.empty()) {
    const Json* best = &drone[0];
    for (const auto& x : drone)
      if (conf_of(x) > conf_of(*best)) best = &x;
    a = {{"role", "drone link"}, {"confidence", jget(*best, "confidence")}, {"basis", "identity"}};
  } else if (n_strong_counter) {
    a = {{"role", "regular Wi-Fi"}, {"confidence", py_round(std::min(0.6 + 0.1 * n_strong_counter, 0.9), 2)},
         {"basis", "counter-evidence"}};
  } else if (radio) {
    a = {{"role", "drone link-like"}, {"confidence", py_round(kRadioConf + std::max(weak, 0.0), 2)}, {"basis", "radio"}};
  } else if (behaviour_match) {
    const double c = py_round((video ? 0.65 : 0.55) + weak, 2);
    if (c >= kLikeMin) a = {{"role", "drone link-like"}, {"confidence", c}, {"basis", "behaviour"}};
  }
  a["clues"] = cl;
  return a;
}

}  // namespace si::rx::wifi::clues
