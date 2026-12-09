// EmitterTracker: transmitters followed across analysis blocks. Port of python/spectrum_intel/api/tracker.py
// (same matching order: decoded identity, oscillator fingerprint, channel; same output fields and order).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "core/types.hpp"
#include "spectrum_intel/spectrum_intel.hpp"

namespace si {
namespace {

constexpr double kChannelTolHz = 25e3;
const char* const kAttrKeys[] = {"mcc", "mnc", "tac", "cell_identity", "bsic", "colour_code"};
constexpr double kDriftPpmPerS = 2e-3;
constexpr double kPpmFloor = 0.1;

struct IdRule {
  std::vector<std::string> keys;
  bool with_carrier;
};
const std::vector<IdRule>& id_rules() {
  static const std::vector<IdRule> r = {
      {{"icao"}, false},           {{"serial"}, false},        {{"uas_id"}, false},
      {{"bssids"}, false},         {{"device_macs"}, false},   {{"earfcn", "pci"}, false},
      {{"nr_arfcn", "pci"}, false}, {{"arfcn", "bsic"}, false}, {{"mcc", "mnc", "colour_code"}, true},
      {{"colour_code"}, true},     {{"ctcss_hz"}, true},       {{"dcs_code"}, true}};
  return r;
}

// days from 1970-01-01 of a civil date (H. Hinnant)
int64_t days_from_civil(int64_t y, unsigned m, unsigned d) {
  y -= m <= 2;
  const int64_t era = (y >= 0 ? y : y - 399) / 400;
  const unsigned yoe = static_cast<unsigned>(y - era * 400);
  const unsigned doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
  const unsigned doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  return era * 146097 + static_cast<int64_t>(doe) - 719468;
}

// datetime.fromisoformat (with "Z" read as +00:00) -> seconds since the epoch, UTC
std::optional<double> parse_utc(const Json& v) {
  if (!v.is_string()) return std::nullopt;
  std::string s = v.get<std::string>();
  if (s.empty()) return std::nullopt;
  int Y, M, D, h = 0, m = 0, n = 0;
  if (std::sscanf(s.c_str(), "%4d-%2d-%2d", &Y, &M, &D) != 3) return std::nullopt;
  double sec = 0.0;
  size_t p = 10;
  if (p < s.size() && (s[p] == 'T' || s[p] == ' ')) {
    if (std::sscanf(s.c_str() + p + 1, "%2d:%2d:%2d%n", &h, &m, &n, &n) < 2) return std::nullopt;
    int ss = 0;
    std::sscanf(s.c_str() + p + 1, "%2d:%2d:%2d", &h, &m, &ss);
    sec = ss;
    p = s.find_first_of("+-Z", p + 1);
    const size_t dot = s.find('.', 11);
    if (dot != std::string::npos && (p == std::string::npos || dot < p)) {
      const std::string frac = s.substr(dot, (p == std::string::npos ? s.size() : p) - dot);
      sec += std::stod("0" + frac);
    }
  } else {
    p = std::string::npos;
  }
  double off = 0.0;
  if (p != std::string::npos && s[p] != 'Z') {
    int oh = 0, om = 0;
    std::sscanf(s.c_str() + p + 1, "%2d:%2d", &oh, &om);
    off = (s[p] == '-' ? -1.0 : 1.0) * (oh * 3600 + om * 60);
  }
  return static_cast<double>(days_from_civil(Y, static_cast<unsigned>(M), static_cast<unsigned>(D))) * 86400.0 +
         h * 3600.0 + m * 60.0 + sec - off;
}

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return s;
}

// Python str(v) of a JSON scalar
std::string pystr(const Json& v) {
  if (v.is_string()) return v.get<std::string>();
  if (v.is_boolean()) return v.get<bool>() ? "True" : "False";
  return v.dump();
}

bool present(const Json& ids, const std::string& k) {
  if (!ids.contains(k)) return false;
  const Json& v = ids[k];
  return !(v.is_null() || (v.is_array() && v.empty()) || (v.is_string() && v.get<std::string>().empty()));
}

std::set<std::string> tokens(const Json& sig) {
  std::set<std::string> out;
  const Json ids = sig.contains("identifiers") && sig["identifiers"].is_object() ? sig["identifiers"] : Json::object();
  const int64_t cen = py_round_int(sig["frequency"]["center_hz"].get<double>() / 1e3);
  for (const auto& r : id_rules()) {
    if (!std::all_of(r.keys.begin(), r.keys.end(), [&](const std::string& k) { return present(ids, k); })) continue;
    if (r.keys.size() == 1 && ids[r.keys[0]].is_array()) {
      for (const auto& v : ids[r.keys[0]]) out.insert(r.keys[0] + "=" + lower(pystr(v)));
      continue;
    }
    std::string tok;
    for (size_t i = 0; i < r.keys.size(); ++i) tok += (i ? "," : "") + r.keys[i] + "=" + lower(pystr(ids[r.keys[i]]));
    if (r.with_carrier) tok += ",khz=" + std::to_string(cen);
    out.insert(tok);
  }
  return out;
}

double wrap(double d, double w) {
  double r = std::fmod(d + w / 2, w);  // Python %: result has the sign of w
  if (r < 0) r += w;
  return r - w / 2;
}

bool truthy(const Json& o, const char* k) {
  return o.contains(k) && !o[k].is_null() && !(o[k].is_number() && o[k].get<double>() == 0.0);
}

}  // namespace

struct EmitterTracker::Track {
  std::string id, technology, label;
  std::set<std::string> toks;
  std::vector<double> freqs;
  Json fp;  // null or object
  int64_t first_block = 0, last_block = 0, n_blocks = 0;
  Json first_seen = nullptr, last_s = nullptr;
  std::optional<double> last_t;
  bool open = true;
  Json attrs = Json::object();
  int64_t n_changes = 0;
};

EmitterTracker::EmitterTracker(double max_age_s, double z_max) : max_age_s_(max_age_s), z_max_(z_max) {}
EmitterTracker::~EmitterTracker() = default;

Json EmitterTracker::public_(const Track& t) {
  Json fp = nullptr;
  if (!t.fp.is_null()) {
    fp = Json::object();
    for (const auto& [k, v] : t.fp.items()) fp[k] = v.is_number_float() ? Json(py_round(v.get<double>(), 4)) : v;
  }
  std::vector<int64_t> fr;
  for (double f : t.freqs) fr.push_back(py_round_int(f));
  std::sort(fr.begin(), fr.end());
  return Json{{"track_id", t.id},
              {"technology", t.technology},
              {"label", t.label},
              {"identity", std::vector<std::string>(t.toks.begin(), t.toks.end())},
              {"frequencies_hz", fr},
              {"fingerprint", fp},
              {"first_block", t.first_block},
              {"last_block", t.last_block},
              {"n_blocks", t.n_blocks},
              {"first_seen_utc", t.first_seen},
              {"last_seen_utc", t.last_s},
              {"open", t.open},
              {"n_changes", t.n_changes}};
}

Json& EmitterTracker::update(Json& resp) {
  ++block_;
  const Json in = resp.contains("input") && resp["input"].is_object() ? resp["input"] : Json::object();
  const Json blk_s = in.contains("start_time_utc") ? in["start_time_utc"] : Json(nullptr);
  const auto t_blk = parse_utc(blk_s);
  // signal id -> fingerprint of its (first) emitter
  std::vector<std::pair<Json, Json>> fps;
  auto fp_of = [&](const Json& sid) -> const Json* {
    for (const auto& [k, v] : fps)
      if (k == sid) return &v;
    return nullptr;
  };
  if (resp.contains("emitters") && resp["emitters"].is_array()) {
    for (const auto& em : resp["emitters"]) {
      const Json fp = em.contains("fingerprint") && em["fingerprint"].is_object() ? em["fingerprint"] : Json::object();
      Json f = nullptr;
      if (fp.contains("carrier_ppm") && !fp["carrier_ppm"].is_null()) {
        f = Json{{"ppm", fp["carrier_ppm"]},
                 {"ppm_sigma", truthy(fp, "carrier_ppm_sigma") ? fp["carrier_ppm_sigma"] : Json(kPpmFloor)}};
      } else if (fp.contains("cfo_wrapped_hz") && !fp["cfo_wrapped_hz"].is_null()) {
        const bool fr = em.contains("frequencies") && em["frequencies"].is_array() && !em["frequencies"].empty();
        f = Json{{"cfo_wrapped_hz", fp["cfo_wrapped_hz"]},
                 {"cfo_wrapped_sigma_hz", fp.contains("cfo_wrapped_sigma_hz") ? fp["cfo_wrapped_sigma_hz"] : Json(nullptr)},
                 {"cfo_wrap_hz", fp["cfo_wrap_hz"]},
                 {"ref_hz", (fr ? em["frequencies"][0].get<double>() : 0.0) * 1e6}};
      }
      if (f.is_null()) continue;
      f["frequencies_mhz"] = em.contains("frequencies") && em["frequencies"].is_array() ? em["frequencies"] : Json::array();
      if (em.contains("signal_ids") && em["signal_ids"].is_array())
        for (const auto& sid : em["signal_ids"])
          if (!fp_of(sid)) fps.emplace_back(sid, f);
    }
  }
  auto same_channel = [&](const Track& tr, const Json& sig, const Json* fp) {
    const Json& fq = sig["frequency"];
    const double bw = fq.contains("bandwidth_hz") && fq["bandwidth_hz"].is_number() ? fq["bandwidth_hz"].get<double>() : 0.0;
    const double tol = std::max(kChannelTolHz, 0.5 * bw);
    std::vector<double> cand{fq["center_hz"].get<double>()};
    if (fp)
      for (const auto& f : (*fp)["frequencies_mhz"]) cand.push_back(f.get<double>() * 1e6);
    for (double c : cand)
      for (double t : tr.freqs)
        if (std::abs(c - t) <= tol) return true;
    return false;
  };
  auto num = [](const Json& o, const char* k) {
    return o.contains(k) && o[k].is_number() ? o[k].get<double>() : 0.0;
  };
  auto fp_z = [&](const Track& tr, const Json* fp, double dt_s) -> std::optional<double> {
    if (tr.fp.is_null() || tr.fp.empty() || !fp) return std::nullopt;
    const Json& tf = tr.fp;
    const double drift = kDriftPpmPerS * std::max(dt_s, 0.0);
    if (tf.contains("ppm") && fp->contains("ppm")) {
      const double s = std::sqrt(std::pow(tf["ppm_sigma"].get<double>(), 2) + std::pow((*fp)["ppm_sigma"].get<double>(), 2) +
                                 kPpmFloor * kPpmFloor + drift * drift);
      return std::abs((*fp)["ppm"].get<double>() - tf["ppm"].get<double>()) / s;
    }
    if (tf.contains("cfo_wrapped_hz") && fp->contains("cfo_wrapped_hz") && tf["cfo_wrap_hz"] == (*fp)["cfo_wrap_hz"]) {
      const double w = (*fp)["cfo_wrap_hz"].get<double>();
      const double f_hz = num(*fp, "ref_hz") != 0.0 ? num(*fp, "ref_hz") : num(tf, "ref_hz");
      const double s = std::sqrt(std::pow(num(tf, "cfo_wrapped_sigma_hz"), 2) + std::pow(num(*fp, "cfo_wrapped_sigma_hz"), 2) +
                                 std::pow((kPpmFloor + drift) * f_hz * 1e-6, 2));
      if (s >= w / 6) return std::nullopt;
      return std::abs(wrap((*fp)["cfo_wrapped_hz"].get<double>() - tf["cfo_wrapped_hz"].get<double>(), w)) / s;
    }
    return std::nullopt;
  };
  struct Seen {
    Track* tr;
    Json sids;
    std::string match;
    Json changes;
  };
  std::vector<Seen> seen;
  if (resp.contains("signals") && resp["signals"].is_array()) {
    for (const auto& sig : resp["signals"]) {
      if (sig.value("category", "") != "emission" || !sig.contains("technology") || sig["technology"].is_null() ||
          sig["technology"] == "unknown")
        continue;
      const std::string tech = sig["technology"], lab = sig["label"];
      const auto toks = tokens(sig);
      const Json* fp = fp_of(sig["id"]);
      Json s_sig = sig["time"].contains("start_utc") && sig["time"]["start_utc"].is_string() &&
                           !sig["time"]["start_utc"].get<std::string>().empty()
                       ? sig["time"]["start_utc"]
                       : blk_s;
      const auto t_sig = parse_utc(s_sig);
      Track* best = nullptr;
      std::string how;
      auto meets = [](const std::set<std::string>& a, const std::set<std::string>& b) {
        for (const auto& x : a)
          if (b.count(x)) return true;
        return false;
      };
      if (!toks.empty()) {
        for (auto& tr : tracks_)
          if (tr->open && tr->technology == tech && meets(tr->toks, toks)) {
            best = tr.get();
            how = "identity";
            break;
          }
      }
      if (!best) {
        for (auto& tr : tracks_) {
          if (!(tr->open && tr->technology == tech && tr->label == lab && same_channel(*tr, sig, fp))) continue;
          if (!toks.empty() && !tr->toks.empty() && !meets(tr->toks, toks)) continue;
          const double dt = (t_sig && tr->last_t) ? *t_sig - *tr->last_t : 0.0;
          const auto z = fp_z(*tr, fp, dt);
          if (z && *z > z_max_) continue;
          best = tr.get();
          how = z ? "fingerprint" : "channel";
          break;
        }
      }
      if (!best) {
        auto t = std::make_unique<Track>();
        t->id = "T" + std::to_string(tracks_.size() + 1);
        t->technology = tech;
        t->label = lab;
        t->first_block = block_;
        best = t.get();
        tracks_.push_back(std::move(t));
        how = "new";
      }
      best->toks.insert(toks.begin(), toks.end());
      Json changes = Json::array();
      if (sig.contains("identifiers") && sig["identifiers"].is_object()) {
        const Json& ids = sig["identifiers"];
        for (const char* k : kAttrKeys) {
          if (!present(ids, k)) continue;
          const Json& v = ids[k];
          if (best->attrs.contains(k) && !best->attrs[k].is_null() && best->attrs[k] != v)
            changes.push_back(Json{{"key", k}, {"old", best->attrs[k]}, {"new", v}});
          best->attrs[k] = v;
        }
      }
      best->n_changes += static_cast<int64_t>(changes.size());
      const double c = sig["frequency"]["center_hz"].get<double>();
      if (std::all_of(best->freqs.begin(), best->freqs.end(), [&](double f) { return std::abs(c - f) > kChannelTolHz; }))
        best->freqs.push_back(c);
      if (fp && (best->fp.is_null() || how == "new")) {
        best->fp = Json::object();
        for (const auto& [k, v] : fp->items())
          if (k != "frequencies_mhz") best->fp[k] = v;
      } else if (fp && fp->contains("ppm") && best->fp.is_object() && best->fp.contains("ppm")) {
        const double wa = 1 / std::pow(best->fp["ppm_sigma"].get<double>(), 2);
        const double wb = 1 / std::pow((*fp)["ppm_sigma"].get<double>(), 2);
        best->fp = Json{{"ppm", (wa * best->fp["ppm"].get<double>() + wb * (*fp)["ppm"].get<double>()) / (wa + wb)},
                        {"ppm_sigma", 1 / std::sqrt(wa + wb)}};
      }
      if (best->last_block != block_) {
        ++best->n_blocks;
        best->last_block = block_;
      }
      if (best->first_seen.is_null() && t_sig) best->first_seen = s_sig;
      if (t_sig) {
        best->last_t = t_sig;
        best->last_s = s_sig;
      }
      auto it = std::find_if(seen.begin(), seen.end(), [&](const Seen& s) { return s.tr == best; });
      if (it == seen.end()) {
        seen.push_back({best, Json::array(), how, Json::array()});
        it = seen.end() - 1;
      }
      it->sids.push_back(sig["id"]);
      for (const auto& ch : changes) it->changes.push_back(ch);
    }
  }
  if (t_blk)
    for (auto& tr : tracks_)
      if (tr->open && tr->last_t && (*t_blk - *tr->last_t) > max_age_s_) tr->open = false;
  Json out = Json::array();
  for (const auto& s : seen) {
    Json j = public_(*s.tr);
    j["signal_ids"] = s.sids;
    j["match"] = s.match;
    j["new"] = s.match == "new";
    j["changes"] = s.changes;
    out.push_back(std::move(j));
  }
  resp["tracks"] = std::move(out);
  return resp;
}

Json EmitterTracker::tracks() const {
  Json out = Json::array();
  for (const auto& t : tracks_) out.push_back(public_(*t));
  return out;
}

}  // namespace si
