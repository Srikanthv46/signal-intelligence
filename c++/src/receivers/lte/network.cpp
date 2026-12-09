#include "receivers/lte/network.hpp"

#include <cctype>
#include <set>
#include <utility>
#include <vector>

#include "core/pyfmt.hpp"

namespace si::rx::lte::network {

namespace {

using Codes = std::set<std::pair<int, int>>;

Codes codes(int mcc, std::initializer_list<std::pair<int, int>> spans) {
  Codes out;
  for (const auto& [a, b] : spans)
    for (int m = a; m <= b; ++m) out.insert({mcc, m});
  return out;
}

Codes join(Codes a, const Codes& b) {
  a.insert(b.begin(), b.end());
  return a;
}

// python OPERATORS (dict order)
const std::vector<std::pair<std::string, Codes>>& operators() {
  static const std::vector<std::pair<std::string, Codes>> t = {
      {"Jio", codes(405, {{840, 840}, {854, 874}})},
      {"Airtel", join(codes(404, {{2, 2}, {3, 3}, {10, 10}, {16, 16}, {31, 31}, {40, 40}, {45, 45}, {49, 49},
                                  {70, 70}, {90, 90}, {92, 98}}),
                      codes(405, {{51, 56}}))},
      {"Vi (Vodafone Idea)",
       join(codes(404, {{1, 1},   {4, 4},   {5, 5},   {7, 7},   {11, 11}, {12, 12}, {13, 13}, {14, 14},
                        {15, 15}, {19, 19}, {20, 20}, {22, 22}, {24, 24}, {27, 27}, {30, 30}, {43, 43},
                        {44, 44}, {46, 46}, {56, 56}, {60, 60}, {78, 78}, {82, 82}, {84, 84}, {86, 86},
                        {87, 87}, {88, 88}, {89, 89}}),
            codes(405, {{66, 66}, {67, 67}, {70, 70}, {750, 756}, {799, 799}, {845, 846}, {848, 853}}))},
      {"BSNL", codes(404, {{34, 34}, {38, 38}, {51, 51}, {53, 53}, {54, 54}, {55, 55}, {57, 57}, {58, 58}, {59, 59},
                           {62, 62}, {64, 64}, {66, 66}, {71, 77}, {79, 79}, {80, 80}, {81, 81}})},
      {"MTNL", codes(404, {{68, 68}, {69, 69}})},
  };
  return t;
}

// python int(s) for the digit strings parse_sib1 makes (optional sign / surrounding whitespace accepted)
std::optional<long long> py_int(const Json& v) {
  if (v.is_number_integer()) return v.get<long long>();
  if (!v.is_string()) return std::nullopt;
  std::string s = v.get<std::string>();
  size_t a = 0, b = s.size();
  while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
  while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
  s = s.substr(a, b - a);
  if (s.empty()) return std::nullopt;
  size_t i = 0;
  bool neg = false;
  if (s[0] == '+' || s[0] == '-') {
    neg = s[0] == '-';
    i = 1;
  }
  if (i >= s.size()) return std::nullopt;
  long long x = 0;
  for (; i < s.size(); ++i) {
    if (!std::isdigit(static_cast<unsigned char>(s[i]))) return std::nullopt;
    x = x * 10 + (s[i] - '0');
    if (x > 1000000000LL) x = 1000000000LL;  // far outside every table entry
  }
  return neg ? -x : x;
}

Json check(const std::string& c, const std::string& r, const std::string& d) {
  Json j = Json::object();
  j["check"] = c;
  j["result"] = r;
  j["detail"] = d;
  return j;
}

}  // namespace

std::optional<std::string> operator_of(const Json& mcc, const Json& mnc) {
  const auto a = py_int(mcc), b = py_int(mnc);
  if (!a || !b) return std::nullopt;
  for (const auto& [name, cs] : operators())
    if (cs.count({static_cast<int>(*a), static_cast<int>(*b)})) return name;
  return std::nullopt;
}

Json checks(const Json& sib1, const std::optional<std::string>& band) {
  Json out = Json::array();
  const Json empty = Json::array();
  const Json& plmns = (sib1.contains("plmn_identity_list") && sib1["plmn_identity_list"].is_array() &&
                       !sib1["plmn_identity_list"].empty())
                          ? sib1["plmn_identity_list"]
                          : empty;
  for (const auto& p : plmns) {
    const Json nul = nullptr;
    const std::string mcc = py_str(p.contains("mcc") ? p["mcc"] : nul);
    const std::string mnc = py_str(p.contains("mnc") ? p["mnc"] : nul);
    const auto op = operator_of(Json(mcc), Json(mnc));
    if (mcc != "404" && mcc != "405") {
      out.push_back(check("plmn_country", "anomaly",
                          "PLMN " + mcc + "-" + mnc + ": MCC " + mcc +
                              " is not India's (404 / 405); a cell in India broadcasting a foreign network code is a "
                              "fake base station indicator"));
    } else if (!op) {
      out.push_back(check("plmn_allocated", "anomaly",
                          "PLMN " + mcc + "-" + mnc +
                              " is not a public operator code in the table (MCC 404 / 405): a private / captive "
                              "network (e.g. railway LTE in 700 MHz), a test cell or a fake base station; check "
                              "against the licensed networks of the area"));
    } else {
      out.push_back(check("plmn_allocated", "ok", "PLMN " + mcc + "-" + mnc + " = " + *op));
    }
  }
  if (band && !band->empty() && (*band)[0] == 'B' && sib1.contains("freq_band_indicator") &&
      !sib1["freq_band_indicator"].is_null()) {
    const long long fb = sib1["freq_band_indicator"].get<long long>();
    const bool same = band->substr(1) == std::to_string(fb);
    out.push_back(check("band_indicator", same ? "ok" : "anomaly",
                        "SIB1 freqBandIndicator " + std::to_string(fb) + " vs band " + *band +
                            " of the carrier's EARFCN"));
  }
  if (sib1.contains("tracking_area_code") && !sib1["tracking_area_code"].is_null()) {
    const long long tac = sib1["tracking_area_code"].get<long long>();
    if (tac == 0x0000 || tac == 0xFFFE)
      out.push_back(check("tac_reserved", "anomaly", "TAC 0x" + fmt("%04llx", tac) + " is reserved (TS 23.003)"));
  }
  if (sib1.contains("cell_barred") && sib1["cell_barred"] == "barred")
    out.push_back(check("cell_barred", "info", "cell barred: phones do not camp on it"));
  bool reserved = false;
  for (const auto& p : plmns)
    if (p.contains("cellReservedForOperatorUse") && p["cellReservedForOperatorUse"].is_boolean() &&
        p["cellReservedForOperatorUse"].get<bool>())
      reserved = true;
  if (reserved) out.push_back(check("reserved_for_operator", "info", "cell reserved for operator use"));
  return out;
}

}  // namespace si::rx::lte::network
