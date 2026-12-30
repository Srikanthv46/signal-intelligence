// Generic half of the digital_vtx detector (python: receivers/digital_vtx/detector.py,
// KNOWN_NUMEROLOGIES ... generic_detect): every CP-OFDM link with Tu >= 10 us, found blind
// (blind.cpp), one Emission per burst; the numerology table names what it resembles. Then the
// hopping narrowband CP-OFDM links (blind_hops), one Emission per hop.
#include <algorithm>
#include <mutex>
#include <cmath>

#include "core/bands_india.hpp"
#include "core/bursts.hpp"
#include "core/drone_models.hpp"
#include "core/npcompat.hpp"
#include "core/pyfmt.hpp"
#include "core/spectral.hpp"
#include "receivers/digital_vtx/blind.hpp"
#include "receivers/digital_vtx/common.hpp"
#include "receivers/digital_vtx/detector.hpp"
#include "receivers/digital_vtx/catalog.hpp"
#include "receivers/digital_vtx/streams.hpp"
#include "receivers/digital_vtx/sync.hpp"
#include "receivers/digital_vtx/walksnail.hpp"
#include "receivers/digital_vtx/lightbridge.hpp"

namespace si::rx::digital_vtx {

namespace {
struct KnownNum {
  const char* name;
  double tu_us;  // 0 = None
  std::vector<double> bw_mhz;
  const char* role;
};
// KNOWN_NUMEROLOGIES (name, tu_us, bw_mhz, role) in table order
const std::vector<KnownNum>& known() {
  static const std::vector<KnownNum> k = {
      {"wifi_he", 12.8, {4.4, 19.1, 38.3, 78.1}, "wifi"},
      {"herelink", 66.67, {18.0, 9.0}, "drone"},
      {"lte_like", 66.67, {1.08, 4.5, 9.0, 18.0}, "drone"},
      {"dji_like", 66.67, {1.4, 10.0, 20.0, 40.0}, "drone"},
      {"autel_skylink_like", 66.67, {9.0, 1.1}, "drone"},
      {"dji_o4_like", 33.33, {9.0, 18.0, 36.0}, "drone"},
      {"lightbridge_like", 91.43, {9.2}, "drone"},
      {"walksnail_like", 91.43, {18.9, 4.73}, "drone"},
      {"pmp450_like", 22.86, {18.5}, "infrastructure"},
      {"hdzero_like", 37.926, {23.44}, "drone"},
  };
  return k;
}
}  // namespace

std::pair<std::string, std::vector<std::string>> classify_numerology(double tu_us, std::optional<double> bw_mhz) {
  std::vector<std::string> hits;
  for (const auto& n : known())
    if (n.tu_us != 0 && std::fabs(tu_us - n.tu_us) < 0.015 * n.tu_us + 0.1) hits.push_back(n.name);
  if (hits.empty()) return {"unknown", {}};
  if (std::find(hits.begin(), hits.end(), "lte_like") != hits.end()) {
    std::vector<std::string> h;
    for (const auto& x : hits)
      if (x != "herelink") h.push_back(x);
    return {"lte_like", h};
  }
  if (bw_mhz && hits.size() > 1) {
    size_t best = 0;
    double bd = 0;
    for (size_t i = 0; i < hits.size(); ++i) {
      const auto& n = *std::find_if(known().begin(), known().end(), [&](const KnownNum& k) { return hits[i] == k.name; });
      double d = std::fabs(*bw_mhz - n.bw_mhz[0]);
      for (double b : n.bw_mhz) d = std::min(d, std::fabs(*bw_mhz - b));
      if (i == 0 || d < bd) bd = d, best = i;
    }
    return {hits[best], hits};
  }
  return {hits[0], hits};
}

std::string numerology_role(const std::string& name) {
  for (const auto& n : known())
    if (name == n.name) return n.role;
  return "unknown";
}

namespace detail {

namespace {
// python walksnail_uplink(X, fs, fc, n, noise, out, info, log): the Walksnail goggle / VRX uplink bursts found by
// their preamble (walksnail.cpp), as ofdm_hop emissions identified by that sync (system_id); they replace the blind
// CP hops / weak links of the same numerology they cover
std::vector<Emission> walksnail_uplink(const cdvec& X, double fs, double fc, size_t n, double noise,
                                       std::vector<Emission> out) {
  namespace WS = walksnail;
  const auto links = WS::search([&](double f, double h, double r, double* o) { return detail::slice32(X, fs, f, h, r, o); },
                                fs, fc, n, noise);
  if (links.empty()) return out;
  const double tu_us = WS::TU_S * 1e6, cp_us = WS::CP_S * 1e6;
  const auto [name, matches] = classify_numerology(tu_us, WS::BW_HZ / 1e6);
  std::vector<double> chans;
  for (const auto& lk : links) {
    bool nw = true;
    for (double c : chans) nw = nw && std::fabs(lk.center_off - c) > 1e6;
    if (nw) chans.push_back(lk.center_off);
  }
  const std::string sys = "Walksnail Avatar";
  std::vector<Emission> ws;
  for (const auto& lk : links) {
    const double lo = (fc + lk.center_off - WS::BW_HZ / 2) / 1e6, hi = (fc + lk.center_off + WS::BW_HZ / 2) / 1e6;
    std::vector<double> times;
    for (const auto& b : lk.bursts) times.push_back(b.t_s);
    const auto per = WS::frame_period(times);
    const std::vector<std::string> ev = {
        fmt("preamble: the fixed first 308.6 us of the uplink burst, coherent |ncc| sqrt(L) %.1f (noise ~1, threshold "
            "%s), on %zu burst(s) every %s ms", lk.z, py_float_repr(WS::Z_COH).c_str(), lk.bursts.size(),
            py_float_repr(WS::FRAME_S * 1e3).c_str()),
        "template from the bench captures of a Walksnail Avatar goggle uplink (2 sessions, correlation 0.98); other "
        "Artosyn AR8030 links (BETAFPV ArtLynk, HGLRC Draco, ...) may share it: not measured"};
    Json sid = Json::object();
    sid["system"] = sys;
    sid["sequence"] = "Walksnail goggle / VRX uplink preamble (3 fixed symbols, 308.6 us)";
    sid["model"] = drone_models::model_block(sys, {"Walksnail Avatar HD goggles / VRX (uplink to the air unit)"}, ev, "inferred");
    Json feats = Json::object();
    feats["numerology"] = name;
    feats["matches"] = matches;
    feats["role"] = "drone";
    feats["tu_us"] = py_round(tu_us, 3);
    feats["symbol_us"] = py_round(tu_us + cp_us, 3);
    feats["cp_us"] = py_round(cp_us, 3);
    feats["cp_fraction"] = 0.125;
    feats["scs_khz"] = py_round(1e3 / tu_us, 3);
    feats["hop_bw_mhz"] = py_round(WS::BW_HZ / 1e6, 2);
    feats["hop_us"] = py_round(WS::BURST_S * 1e6, 1);
    feats["n_hops"] = lk.bursts.size();
    feats["n_channels"] = chans.size();
    feats["hop_period_ms"] = per ? Json(py_round(*per * 1e3, 3)) : Json(nullptr);
    feats["paired_link_mhz"] = Json::array();
    {
      const auto bc = bands::uav_link_band(fc + lk.center_off);
      feats["band_context"] = bc ? Json(*bc) : Json(nullptr);
    }
    feats["system_id"] = sid;
    feats["preamble_z"] = py_round(lk.z, 1);
    feats["found_by"] = "walksnail_preamble";
    for (const auto& b : lk.bursts) {
      const double t0 = b.t_s, t1 = std::min(t0 + WS::BURST_S, static_cast<double>(n) / fs);
      Json f = feats;
      f["channel_mhz"] = py_round((lo + hi) / 2, 2);
      f["bw_mhz"] = py_round(hi - lo, 2);
      f["burst_us"] = py_round((t1 - t0) * 1e6, 1);
      f["n_symbols"] = py_round_int((t1 - t0) / (WS::TU_S + WS::CP_S));
      f["fold_z"] = py_round(b.z, 1);
      f["tracked"] = false;
      Emission e;
      e.family = "digital_vtx";
      e.label = "ofdm_hop_10.94kHz";
      e.start_us = py_round(t0 * 1e6, 1);
      e.end_us = py_round(t1 * 1e6, 1);
      e.f_lo_mhz = py_round(lo, 3);
      e.f_hi_mhz = py_round(hi, 3);
      e.center_mhz = py_round((lo + hi) / 2, 3);
      e.snr_db = py_round(lk.snr_db, 1);
      e.confidence = 0.75;
      e.features = std::move(f);
      ws.push_back(std::move(e));
    }
  }
  auto ends_with = [](const std::string& s, const std::string& t) {
    return s.size() >= t.size() && s.compare(s.size() - t.size(), t.size(), t) == 0;
  };
  auto covered = [&](const Emission& e) {   // a blind hop / weak link of this numerology a preamble burst explains
    const double etu = e.features.contains("tu_us") && e.features["tu_us"].is_number() ? e.features["tu_us"].get<double>() : 0.0;
    if (std::fabs(etu - tu_us) > 0.015 * tu_us) return false;
    for (const auto& w : ws) {
      const double ov = std::min(e.f_hi_mhz, w.f_hi_mhz) - std::max(e.f_lo_mhz, w.f_lo_mhz);
      if (ov < 0.5 * std::min(e.f_hi_mhz - e.f_lo_mhz, w.f_hi_mhz - w.f_lo_mhz)) continue;
      if (ends_with(e.label, "_lowsnr") || (e.start_us < w.end_us && w.start_us < e.end_us)) return true;
    }
    return false;
  };
  std::vector<Emission> keep;
  for (auto& e : out)
    if (!covered(e)) keep.push_back(std::move(e));
  for (auto& e : ws) keep.push_back(std::move(e));
  return keep;
}

// python lightbridge_links(X, fs, fc, n, noise, out, info, log): DJI Lightbridge video downlinks found by their fixed
// comb-2 preamble (lightbridge.cpp). A blind link of this numerology whose band the preamble's band covers by more
// than half is that link (system_id; the transmit-stream claim dropped); otherwise one emission per preamble,
// replacing any weak (low_snr) link of this numerology it covers.
std::vector<Emission> lightbridge_links(const cdvec& X, double fs, double fc, size_t n, double noise,
                                        std::vector<Emission> out) {
  namespace LB = lightbridge;
  constexpr double LB_CONF = 0.8;
  const auto links = LB::search([&](double f, double h, double r, double* o) { return detail::slice32(X, fs, f, h, r, o); },
                                fs, fc, n, noise);
  if (links.empty()) return out;
  const double tu_us = LB::TU_S * 1e6, cp_us = LB::CP_S * 1e6;
  auto ends_with = [](const std::string& s, const std::string& t) {
    return s.size() >= t.size() && s.compare(s.size() - t.size(), t.size(), t) == 0;
  };
  for (const auto& lk : links) {
    const double car = (fc + lk.center_off) / 1e6;
    const double lo = car - LB::BW_HZ / 2e6, hi = car + LB::BW_HZ / 2e6;
    std::vector<double> times;
    for (const auto& b : lk.bursts) times.push_back(b.t_s);
    const auto per = LB::frame_period(times);
    const std::vector<std::string> ev = {
        fmt("preamble: one fixed comb-2 symbol (even subcarriers, no CP), coherent |ncc| sqrt(L) %.1f (noise ~1, "
            "threshold %s) at %.3f MHz, %zu preamble(s)", lk.z, py_float_repr(LB::Z_COH).c_str(), car, times.size()) +
            (per ? fmt(" every %.3f ms", *per * 1e3) : std::string()),
        "template from the user's Phantom capture (ground truth Lightbridge, generation unknown); the same preamble in "
        "another Phantom 4 session (14 ms apart again)"};
    const Json sid = catalog::preamble_sid("lightbridge", ev);
    Json pre = Json::object();
    pre["preamble_z"] = py_round(lk.z, 1);
    Json tl = Json::array();
    for (double t : times) tl.push_back(py_round(t * 1e3, 3));
    pre["preamble_times_ms"] = tl;
    pre["preamble_period_ms"] = per ? Json(py_round(*per * 1e3, 3)) : Json(nullptr);
    pre["n_preambles"] = times.size();
    pre["preamble_carrier_mhz"] = py_round(car, 4);
    auto same = [&](const Emission& e) {
      if (e.label.rfind("ofdm_link", 0) != 0) return false;
      const double etu = e.features.contains("tu_us") && e.features["tu_us"].is_number() ? e.features["tu_us"].get<double>() : 0.0;
      if (std::fabs(etu - tu_us) > 0.015 * tu_us) return false;
      const double ov = std::min(e.f_hi_mhz, hi) - std::max(e.f_lo_mhz, lo);
      return ov > 0.5 * std::min(e.f_hi_mhz - e.f_lo_mhz, hi - lo);
    };
    bool any_mine = false;
    for (auto& e : out) {
      if (!same(e) || ends_with(e.label, "_lowsnr")) continue;
      any_mine = true;
      Json& F = e.features;
      F["system_id"] = sid;
      F["found_by"] = "blind_cp+lightbridge_preamble";
      for (auto it = pre.begin(); it != pre.end(); ++it) F[it.key()] = it.value();
      const Json tx = F.contains("tx_antennas") ? F["tx_antennas"] : Json::object();
      if (tx.is_object() && tx.contains("tx_antennas") && !tx["tx_antennas"].is_null()) {
        const std::string verdict = tx.contains("verdict") && tx["verdict"].is_string() ? tx["verdict"].get<std::string>() : "None";
        const std::string note = tx.contains("note") && tx["note"].is_string() ? tx["note"].get<std::string>() : "None";
        Json t2 = tx;
        t2["tx_antennas"] = nullptr;
        t2["verdict"] = "not_claimed";
        t2["measured_verdict"] = tx.contains("verdict") ? tx["verdict"] : Json(nullptr);
        t2["note"] = "measured " + verdict + " (" + note + "); not claimed for Lightbridge: the other Phantom 4 capture "
                     "of the same preamble measures 'unknown', and no Alamouti pairing was verified";
        F["tx_antennas"] = t2;
        const std::optional<double> fr = F["frame_period_ms"].is_number() ? std::optional<double>(F["frame_period_ms"].get<double>())
                                                                          : std::nullopt;
        F["system_candidates"] = catalog::candidates(F["tu_us"].get<double>(), F["cp_fraction"].get<double>(),
                                                     F["bw_mhz"].get<double>(), F["carrier_mhz"].get<double>(),
                                                     std::nullopt, fr);
      }
      e.confidence = std::max(e.confidence, LB_CONF);
    }
    if (any_mine) continue;
    out.erase(std::remove_if(out.begin(), out.end(), [&](const Emission& e) { return same(e) && ends_with(e.label, "_lowsnr"); }),
              out.end());
    const auto [name, matches] = classify_numerology(tu_us, LB::BW_HZ / 1e6);
    Json feats = Json::object();
    feats["numerology"] = name;
    feats["matches"] = matches;
    feats["role"] = "drone";
    feats["tu_us"] = py_round(tu_us, 3);
    feats["symbol_us"] = py_round(tu_us + cp_us, 3);
    feats["cp_us"] = py_round(cp_us, 3);
    feats["cp_fraction"] = 0.125;
    feats["scs_khz"] = py_round(1e3 / tu_us, 3);
    feats["bw_mhz"] = py_round(hi - lo, 2);
    feats["carrier_mhz"] = py_round(car, 3);
    feats["used_subcarriers"] = LB::USED_SC;
    feats["link_snr_db"] = py_round(lk.snr_db, 1);
    {
      const auto bc = bands::uav_link_band(fc + lk.center_off);
      feats["band_context"] = bc ? Json(*bc) : Json(nullptr);
    }
    feats["system_id"] = sid;
    feats["found_by"] = "lightbridge_preamble";
    for (auto it = pre.begin(); it != pre.end(); ++it) feats[it.key()] = it.value();
    for (const auto& b : lk.bursts) {
      const double t0 = b.t_s, t1 = std::min(t0 + LB::PRE_S, static_cast<double>(n) / fs);
      Json f = feats;
      f["burst_us"] = py_round((t1 - t0) * 1e6, 1);
      f["fold_z"] = py_round(b.z, 1);
      Emission e;
      e.family = "digital_vtx";
      e.label = "ofdm_link_10.94kHz";
      e.start_us = py_round(t0 * 1e6, 1);
      e.end_us = py_round(t1 * 1e6, 1);
      e.f_lo_mhz = py_round(lo, 3);
      e.f_hi_mhz = py_round(hi, 3);
      e.center_mhz = py_round(car, 3);
      e.snr_db = py_round(lk.snr_db, 1);
      e.confidence = LB_CONF;
      e.features = std::move(f);
      out.push_back(std::move(e));
    }
  }
  return out;
}
}  // namespace

std::vector<Emission> generic_detect(const cfvec& x, double fs, double fc, const cdvec& X,
                                     const std::vector<Emission>& exclude,
                                     const std::vector<std::pair<double, double>>& analog, const Json& pss_no_sss) {
  const double usable = std::min(fs, 56e6) / 2;
  const double noise = noise_floor_psd(x).floor_power_per_sample;
  // python _SliceCache: the last 6 distinct slices are reused (scan -> confirm -> segment, links -> hops; PLAN P1)
  struct Entry { double f, h, r, ofs; cdvec y; };
  std::vector<Entry> cache;
  std::mutex mu;   // ofdm15k's scan calls the slicer from several threads: lookup / insert only under the lock
  const blind::Slicer sl = [&](double f, double h, double r, double* o) {
    {
      std::lock_guard<std::mutex> lk(mu);
      for (size_t i = 0; i < cache.size(); ++i)
        if (cache[i].f == f && cache[i].h == h && cache[i].r == r) {
          Entry e = std::move(cache[i]);
          cache.erase(cache.begin() + static_cast<std::ptrdiff_t>(i));
          cache.push_back(std::move(e));
          if (o) *o = cache.back().ofs;
          return cache.back().y;
        }
    }
    double ofs = 0;
    cdvec y = slice(X, fs, f, h, r, &ofs);
    if (o) *o = ofs;
    std::lock_guard<std::mutex> lk(mu);
    if (cache.size() >= 6) cache.erase(cache.begin());
    cache.push_back(Entry{f, h, r, ofs, y});
    return y;
  };
  const bursts::TFPower tf(x, fs);
  // a candidate inside a licensed cellular band, and whose IQ mirror is too, is the operator's carrier: the plugin
  // drops it, so it is not confirmed here (PLAN G8)
  const blind::SkipFn cellular = [fc](double off) { return bands::cellular_at(fc + off) && bands::cellular_at(fc - off); };
  // python ANALOG_VIDEO_MARGIN: an analog FM video's line-to-line repetition looks like CP-OFDM at Tu ~ 61-67 us
  // in its band and FM sidebands; candidates centred there are that video, not a link
  constexpr double ANALOG_VIDEO_MARGIN = 0.5;
  std::vector<std::pair<double, double>> video;
  for (const auto& [lo, hi] : analog)
    video.emplace_back(lo - ANALOG_VIDEO_MARGIN * (hi - lo), hi + ANALOG_VIDEO_MARGIN * (hi - lo));
  const blind::SkipFn skip = [&cellular, video](double off) {
    if (cellular(off)) return true;
    for (const auto& [lo, hi] : video)
      if (lo <= off && off <= hi) return true;
    return false;
  };
  // links at or above SYNC_SNR_MIN keep their slice for sync::fingerprint / tx_streams (python SYNC_SNR_MIN)
  constexpr double SYNC_SNR_MIN = 0.0;
  constexpr double SYNC_FRAME_SPREAD_US = 50.0;  // python SYNC_FRAME_SPREAD_US
  constexpr double LOWSNR_SNR_MAX = 20.0;        // python LOWSNR_SNR_MAX
  auto links = blind::blind_links(sl, fs, fc, usable, noise, &tf, SYNC_SNR_MIN, skip);
  // python: a confirmed "link" centred in an analog video's band is its line repetition (a slice centred beside
  // the video still holds it); dropped before it seeds the hop search at its numerology
  links.erase(std::remove_if(links.begin(), links.end(),
                             [&video](const blind::Link& lk) {
                               for (const auto& [lo, hi] : video)
                                 if (lo <= lk.cen && lk.cen <= hi) return true;
                               return false;
                             }),
              links.end());
  std::vector<Emission> out;
  for (auto& lk : links) {
    const double lo = (fc + lk.lo) / 1e6, hi = (fc + lk.hi) / 1e6;
    const double tu_us = lk.tu * 1e6, ts_us = lk.ts * 1e6;
    {  // a link of the same Tu over more than half of whose band an exclude emission lies: Herelink (PSS, 66.67 us),
       // HDZero (pilots, 37.93 us)
      bool hit = false;
      for (const auto& e : exclude) {
        const double etu = e.features.contains("tu_us") && e.features["tu_us"].is_number() ? e.features["tu_us"].get<double>() : 66.667;
        hit = hit || (std::fabs(tu_us / etu - 1) < 0.03 && std::min(hi, e.f_hi_mhz) - std::max(lo, e.f_lo_mhz) > 0.5 * (hi - lo));
      }
      if (hit) continue;
      // a weak (low_snr) candidate overlapping a strong decoded link is that link's artifact at a nearby numerology
      if (lk.low_snr) {
        bool over = false;
        for (const auto& e : exclude)
          over = over || (std::min(hi, e.f_hi_mhz) - std::max(lo, e.f_lo_mhz) > 0.3 * (hi - lo));
        if (over) continue;
      }
    }
    const double cp_us = ts_us - tu_us;
    const double scs = 1e3 / tu_us;
    const auto [name, matches] = classify_numerology(tu_us, lk.bw / 1e6);
    const std::string role = numerology_role(name);
    const bool tn = lk.ts_np;
    const bool low = lk.low_snr;
    Json feats = Json::object();
    feats["numerology"] = name;
    feats["matches"] = matches;
    feats["role"] = role;
    feats["tu_us"] = py_round(tu_us, 3);
    feats["symbol_us"] = rnd(ts_us, 3, tn);
    feats["cp_us"] = rnd(cp_us, 3, tn);
    feats["cp_fraction"] = rnd(cp_us / tu_us, 4, tn);
    feats["scs_khz"] = py_round(scs, 3);
    feats["bw_mhz"] = py_round(lk.bw / 1e6, 2);
    feats["carrier_mhz"] = py_round((fc + lk.cen) / 1e6, 3);
    feats["n_bursts"] = low ? Json(int64_t(0)) : Json(static_cast<int64_t>(lk.runs.size()));
    feats["duty_cycle"] = low ? Json(nullptr) : Json(py_round(lk.duty, 3));
    feats["frame_period_ms"] = lk.frame_s ? Json(py_round(*lk.frame_s * 1e3, 3)) : Json(nullptr);
    feats["frame_contrast"] = py_round(lk.frame_contrast, 1);
    feats["symbol_grids"] = lk.n_grids;
    feats["line_z"] = py_round(lk.line_z, 1);
    feats["strong_windows"] = lk.win_z;
    feats["acf_z"] = py_round(lk.acf_z, 1);
    feats["link_snr_db"] = py_round(lk.snr_db, 1);
    feats["cfo_frac_hz"] = py_round(lk.cfo_frac_hz, 1);
    feats["low_snr"] = low;
    feats["cfo_note"] = "CP phase: carrier offset modulo the subcarrier spacing, vs band centre";
    {
      const auto bc = bands::uav_link_band(fc + lk.cen);
      feats["band_context"] = bc ? Json(*bc) : Json(nullptr);
    }
    // transmit streams per subcarrier (1 TX vs 2-TX STBC/SFBC), from the link's slice at N / Tu samples/s
    if (low)
      feats["tx_antennas"] = Json{{"tx_antennas", nullptr}, {"note", "below segmentation floor (low SNR)"}};
    else
      feats["tx_antennas"] = streams::tx_streams(lk.slice, lk.slice_rate, lk.tu, lk.ts, lk.bw, lk.runs, lk.snr_db,
                                                 static_cast<double>(x.size()) / fs);
    // sync / reference sequences (sync.cpp): the protocol's fixed symbols, then the system they identify
    if (!low) {
      const Json fp = sync::fingerprint(lk.slice, lk.slice_rate, lk.tu, lk.ts, lk.bw, lk.runs, lk.frame_s);
      feats["sync"] = fp["sequences"];
      const Json sid = catalog::sync_match(fp["sequences"], scs);
      if (!sid.is_null()) feats["system_id"] = sid;
    }
    cdvec().swap(lk.slice);
    // research catalog: which system / model the measured PHY most resembles; the frame from a sync sequence on
    // the frame grid (sync.cpp refines it from the sequence times) beats the burst estimate
    {
      const Json& tx = feats["tx_antennas"];
      std::optional<int> na;
      if (tx.contains("tx_antennas") && tx["tx_antennas"].is_number()) na = tx["tx_antennas"].get<int>();
      std::optional<double> fr_ms = lk.frame_s ? std::optional<double>(*lk.frame_s * 1e3) : std::nullopt;
      if (feats.contains("sync"))
        for (const auto& q : feats["sync"])
          if (q.contains("frame_us") && q["frame_us"].get<double>() != 0.0 && q["n_symbols"].get<int64_t>() >= 4 &&
              q["frame_phase_spread_us"].get<double>() < SYNC_FRAME_SPREAD_US) {
            fr_ms = q["frame_us"].get<double>() / 1e3;
            break;
          }
      // an LTE PSS without SSS inside the band (herelink_detect rejected it as a cell): the system's sync evidence
      const Json* best = nullptr;
      for (const auto& p : pss_no_sss) {
        const double f = p["f_off"].get<double>();
        if (lk.lo <= f && f <= lk.hi && (!best || p["window_snr_db"].get<double>() > (*best)["window_snr_db"].get<double>()))
          best = &p;
      }
      if (best && std::fabs(scs - 15.0) < 0.5) {
        Json lp = *best;
        lp.erase("f_off");
        lp["sss"] = "absent";
        feats["lte_pss"] = lp;
      }
      const Json sc = catalog::candidates(tu_us, cp_us / tu_us, lk.bw / 1e6, (fc + lk.cen) / 1e6, na, fr_ms, 3,
                                          feats.contains("lte_pss") ? std::optional<std::string>("pss_no_sss")
                                                                    : std::nullopt);
      feats["system_candidates"] = sc;
      // inferred from the sync + numerology ("-like"); the width alone may conflict (Autel adapts it: 3.5-18 MHz)
      if (!feats.contains("system_id") && !sc.empty()) {
        bool has = false, bw_only = true;
        for (const auto& m : sc[0]["matched"]) has = has || m.get<std::string>() == catalog::kLtePssNoSss;
        for (const auto& c : sc[0]["conflicts"]) bw_only = bw_only && c.get<std::string>().rfind("BW", 0) == 0;
        if (has && bw_only && (sc.size() < 2 || sc[0]["score"].get<int>() - sc[1]["score"].get<int>() >= 2))
          feats["system_like"] = sc[0]["system"];
      }
    }
    if (low) {
      // a far / minimal-hardware drone: one whole-capture '-like (low SNR)' emission, no bursts / streams / decode;
      // this strong and still unsegmented: short / hopping bursts or a piece of a stronger signal, no role claimed
      const bool strong = lk.snr_db >= LOWSNR_SNR_MAX;
      feats["unsegmented"] = strong ? "short_or_hopping_bursts" : "low_snr";
      const double confw = strong ? 0.45 : role == "unknown" ? 0.5 : 0.6;
      const std::string labw = (std::fabs(scs - static_cast<double>(py_round_int(scs))) < 0.05 ? fmt("ofdm_link_%.0fkHz", scs)
                                                                                               : fmt("ofdm_link_%.2fkHz", scs)) + "_lowsnr";
      Emission e;
      e.family = "digital_vtx";
      e.label = labw;
      e.start_us = 0.0;
      e.end_us = py_round(static_cast<double>(x.size()) / fs * 1e6, 1);
      e.f_lo_mhz = py_round(lo, 3);
      e.f_hi_mhz = py_round(hi, 3);
      e.center_mhz = py_round((lo + hi) / 2, 3);
      e.snr_db = py_round(lk.snr_db, 1);
      e.confidence = confw;
      e.features = feats;
      out.push_back(std::move(e));
      continue;
    }
    const double conf = feats.contains("system_id") ? 0.85 : role == "unknown" ? 0.45 : 0.6;  // sync-identified, else "-like"
    const std::string lab = std::fabs(scs - static_cast<double>(py_round_int(scs))) < 0.05 ? fmt("ofdm_link_%.0fkHz", scs)
                                                                                           : fmt("ofdm_link_%.2fkHz", scs);
    for (const auto& r : lk.runs) {
      Json f = feats;
      f["burst_us"] = py_round((r.t1 - r.t0) * 1e6, 1);
      f["n_symbols"] = r.n;
      Emission e;
      e.family = "digital_vtx";
      e.label = lab;
      e.start_us = py_round(r.t0 * 1e6, 1);
      e.end_us = py_round(r.t1 * 1e6, 1);
      e.f_lo_mhz = py_round(lo, 3);
      e.f_hi_mhz = py_round(hi, 3);
      e.center_mhz = py_round((lo + hi) / 2, 3);
      e.snr_db = py_round(lk.snr_db, 1);
      e.confidence = conf;
      e.features = std::move(f);
      out.push_back(std::move(e));
    }
  }
  // hopping narrowband CP-OFDM links (RC uplinks): one Emission per hop, label ofdm_hop_<SCS>kHz
  for (const auto& hk : blind::blind_hops(sl, fs, fc, usable, links, skip)) {
    const double tu_us = hk.tu * 1e6, ts_us = hk.ts * 1e6;
    const double cp_us = ts_us - tu_us;
    const double scs = 1e3 / tu_us;
    const auto [name, matches] = classify_numerology(tu_us, hk.bw / 1e6);
    const std::string role = numerology_role(name);
    Json feats = Json::object();
    feats["numerology"] = name;
    feats["matches"] = matches;
    feats["role"] = role;
    feats["tu_us"] = py_round(tu_us, 3);
    feats["symbol_us"] = py_round(ts_us, 3);
    feats["cp_us"] = py_round(cp_us, 3);
    feats["cp_fraction"] = py_round(cp_us / tu_us, 4);
    feats["scs_khz"] = py_round(scs, 3);
    feats["hop_bw_mhz"] = py_round(hk.bw / 1e6, 2);
    feats["hop_us"] = py_round(hk.dur_s * 1e6, 1);
    feats["n_hops"] = hk.hops.size();
    feats["n_channels"] = hk.n_channels;
    feats["hop_period_ms"] = hk.frame_s ? Json(py_round(*hk.frame_s * 1e3, 3)) : Json(nullptr);
    Json pl = Json::array();
    for (double c : hk.paired) pl.push_back(py_round((fc + c) / 1e6, 3));
    feats["paired_link_mhz"] = pl;
    {
      const auto bc = hk.hops.empty() ? std::nullopt : bands::uav_link_band(fc + hk.hops[0].channel);
      feats["band_context"] = bc ? Json(*bc) : Json(nullptr);
    }
    const double conf = role == "drone" || role == "infrastructure" ? 0.6 : 0.45;
    const std::string lab = std::fabs(scs - static_cast<double>(py_round_int(scs))) < 0.05 ? fmt("ofdm_hop_%.0fkHz", scs)
                                                                                           : fmt("ofdm_hop_%.2fkHz", scs);
    for (const auto& h : hk.hops) {
      const double lo = (fc + h.lo) / 1e6, hi = (fc + h.hi) / 1e6;
      const double snr = 10 * std::log10(std::max(std::pow(10.0, h.contrast / 10) - 1, 1e-3));
      Json f = feats;
      f["channel_mhz"] = py_round((fc + h.channel) / 1e6, 2);
      f["bw_mhz"] = py_round(hi - lo, 2);
      f["burst_us"] = py_round((h.t1 - h.t0) * 1e6, 1);
      f["n_symbols"] = py_round_int((h.t1 - h.t0) / hk.ts);
      f["fold_z"] = py_round(h.z, 1);
      f["contrast_db"] = py_round(h.contrast, 1);
      f["tracked"] = h.tracked;
      Emission e;
      e.family = "digital_vtx";
      e.label = lab;
      e.start_us = py_round(h.t0 * 1e6, 1);
      e.end_us = py_round(h.t1 * 1e6, 1);
      e.f_lo_mhz = py_round(lo, 3);
      e.f_hi_mhz = py_round(hi, 3);
      e.center_mhz = py_round((lo + hi) / 2, 3);
      e.snr_db = np::round(snr, 1);
      e.confidence = conf;
      e.features = std::move(f);
      out.push_back(std::move(e));
    }
  }
  out = walksnail_uplink(X, fs, fc, x.size(), noise, std::move(out));
  out = lightbridge_links(X, fs, fc, x.size(), noise, std::move(out));
  // a weak unsegmented link whose band is at least half covered by verified hops of its numerology is those hops
  std::vector<const Emission*> hops;
  for (const auto& e : out)
    if (e.label.rfind("ofdm_hop", 0) == 0) hops.push_back(&e);
  std::vector<char> drop(out.size(), 0);
  for (size_t i = 0; i < out.size(); ++i) {
    const auto& e = out[i];
    if (e.label.size() < 7 || e.label.compare(e.label.size() - 7, 7, "_lowsnr") != 0) continue;
    const double etu = e.features.contains("tu_us") && e.features["tu_us"].is_number() ? e.features["tu_us"].get<double>() : 0.0;
    for (const Emission* h : hops) {
      const double htu = h->features["tu_us"].get<double>();
      if (std::fabs(etu - htu) < 0.015 * htu &&
          std::min(e.f_hi_mhz, h->f_hi_mhz) - std::max(e.f_lo_mhz, h->f_lo_mhz) >= 0.5 * (e.f_hi_mhz - e.f_lo_mhz)) {
        drop[i] = 1;
        break;
      }
    }
  }
  std::vector<Emission> kept;
  for (size_t i = 0; i < out.size(); ++i)
    if (!drop[i]) kept.push_back(std::move(out[i]));
  return kept;
}

}  // namespace detail
}  // namespace si::rx::digital_vtx
