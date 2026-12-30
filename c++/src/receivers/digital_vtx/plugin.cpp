// Pipeline plugin: Herelink and unknown-OFDM digital video links (python: receivers/digital_vtx/plugin.py).
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <regex>

#include "core/bands_india.hpp"
#include "core/drone_models.hpp"
#include "core/npcompat.hpp"
#include "core/pyfmt.hpp"
#include "decode/emission_adapter.hpp"
#include "receivers/digital_vtx/catalog.hpp"
#include "receivers/digital_vtx/detector.hpp"
#include "receivers/digital_vtx/hoptrain.hpp"

namespace si::rx::digital_vtx {
namespace {

constexpr double kHerelinkMinHz = 2.400e9;  // below: LTE band 40 (same PHY), left to the LTE decoder
constexpr const char* kUnknownHopLabel = "unknown frequency-hopping link";  // PLAN I3
constexpr const char* kNamedHopSuffix = "-like hopping link (hop timing)";   // named from the hop timing only
constexpr double kUnknownHopConf = 0.5;
constexpr double kUnknownHopExplained = 0.3;   // share of a train's channels inside another receiver's signal

// python NUMEROLOGY_NAMES
std::string numerology_name(const std::string& n) {
  static const std::map<std::string, std::string> m = {
      {"lte_like", "LTE-like: DJI OcuSync / O3, CubePilot, Autel"}, {"dji_like", "DJI OcuSync-like"},
      {"autel_skylink_like", "Autel SkyLink-like"},                 {"herelink", "Herelink-like"},
      {"dji_o4_like", "DJI O4-like"},                               {"lightbridge_like", "DJI Lightbridge / WiMAX-like"},
      {"walksnail_like", "Walksnail / WiMAX-like"},                 {"pmp450_like", "Cambium PMP 450-like"},
      {"hdzero_like", "HDZero-like"}};
  const auto it = m.find(n);
  return it == m.end() ? n : it->second;
}

bool starts_with(const std::string& s, const char* p) { return s.rfind(p, 0) == 0; }

// python _seq_text: 'ZC-601 root 155 (contiguous, 6 symbols, burst position 0)'
std::string seq_text(const Json& q) {
  const std::string nm = q.contains("root") && !q["root"].is_null()
                             ? "ZC-" + py_str(q["length"]) + " root " + py_str(q["root"])
                             : "ZC u/L " + py_str(q["u_over_l"]);
  return nm + " (" + q["mapping"].get<std::string>() + ", " + py_str(q["n_symbols"]) + " symbols, burst position " +
         py_str(q["burst_position"]) + ")";
}

// python _carry_fingerprint: a blind link dropped in favour of a protocol receiver's signal hands it its sync
// fingerprint (system and model-like)
void carry_fingerprint(const Json& F, Signal& host) {
  const bool has_sync = F.contains("sync") && F["sync"].is_array() && !F["sync"].empty();
  const bool has_sid = F.contains("system_id") && !F["system_id"].is_null();
  if (!has_sync && !has_sid) return;
  Json& hf = host.decoded.fields;
  if (!hf.is_object()) hf = Json::object();
  hf["sync"] = F.contains("sync") ? F["sync"] : Json(nullptr);
  if (!has_sid) return;
  const Json& sid = F["system_id"];
  hf["system_id"] = sid;
  const bool unresolved = !hf.contains("model") || hf["model"].is_null() || !hf["model"].is_object() ||
                          hf["model"].empty() || !hf["model"].contains("model") || hf["model"]["model"].is_null();
  if (unresolved) hf["model"] = sid["model"];
  const Json& mdl = sid["model"]["model"];
  const std::string tag = " (" + sid["system"].get<std::string>() +
                          (mdl.is_string() && !mdl.get<std::string>().empty() ? ", " + mdl.get<std::string>() : "") + ")";
  if (host.label.find(tag) == std::string::npos) host.label += tag;
  host.evidence += "; sync fingerprint (digital_vtx): " + sid["sequence"].get<std::string>() + " -> " +
                   sid["system"].get<std::string>();
}

bool truthy_num(const Json& v) { return v.is_number() && v.get<double>() != 0; }

class DigitalVtxDecoder : public EmissionReceiver {
 public:
  std::string name() const override { return "digital_vtx"; }
  std::string package() const override { return "digital_vtx"; }
  std::string protocol() const override { return "Herelink / HDZero / unknown OFDM video link"; }
  std::string key() const override { return "digital_vtx"; }
  std::string method() const override { return "receivers.digital_vtx (research receiver)"; }
  std::vector<std::string> steps() const override {
    return {"Herelink: LTE PSS (ZC 25/29/34) fold on the 5 ms half-frame over the band, carrier search, "
            "SSS decode -> PCI, CP-phase CFO, subframe activity -> control / video / uplink",
            "HDZero (27 MHz mode): on each HDZero channel in the capture, 1024-FFT at 27 MSps slice, CP-fold symbol "
            "timing and fractional CFO, continual-pilot coherence vs the data carriers beside them over the integer "
            "carrier offsets -> channel, ppm, per-frame preamble -> video frame rate",
            "any other CP-OFDM link (Tu >= 10 us): coherent lag-Tu autocorrelation scan (time-AGC'd), symbol-rate "
            "line / per-window fold confirmation, CP cross-spectrum band, bursts on local symbol grids, TDD frame "
            "completion, band and burst extent from in-band power seeded by the CP evidence; numerology table -> "
            "drone family / infrastructure / unknown",
            "sync fingerprint (sync.py): per-symbol Zadoff-Chu test (constant second difference) on the contiguous / "
            "even / odd subcarriers on the link's symbol grid, clusters by u/L, exact length and root, cadence in the "
            "frame -> sync-signature table (catalog.SYNC_SYSTEMS) -> system and model-like",
            "hopping narrowband CP-OFDM (RC uplinks): windowed CP-fold scan at the capture's and the drone families' "
            "numerologies, envelope edges, on-vs-off band fit, CP-fold verification, frame-cadence tracking",
            "hopping links of any modulation (research, hoptrain.py): the energy detector's bursts grouped by width "
            "and on-time on >= 2 channels, hop period from the start-time lattice, matched to published hop timing "
            "(catalog.hop_model) -> '-like' model; unmatched trains with >= 6 hops on >= 3 channels, lattice fit >= 0.8 "
            "and no Bluetooth 625 us slot lattice -> 'unknown frequency-hopping link' (width, dwell, period, hop "
            "rate, span), dropped where another receiver explains them"};
  }

  // python _triggered (PLAN I2): a capture touching only the gated ranges is searched only if the energy detector
  // saw an unflagged emission >= kDigitalLinkGateBw wide inside them
  static bool triggered(const DecodeContext& ctx) {
    const double lo = ctx.cap.fc - ctx.cap.fs / 2, hi = ctx.cap.fc + ctx.cap.fs / 2;
    if (in_ranges(lo, hi, bands::digital_link_ungated())) return true;
    if (ctx.det == nullptr) return false;
    for (const auto& s : ctx.det->signals)
      if (s.flags.empty() && s.f1 - s.f0 >= bands::kDigitalLinkGateBw &&
          in_ranges(s.f0, s.f1, bands::digital_link_gated()))
        return true;
    return false;
  }

  std::vector<std::string> after() const override { return {"analog_vtx"}; }  // reads its emitters (cache)

  std::vector<Emission> run_detector(DecodeContext& ctx) const override {
    if (!triggered(ctx)) return {};
    std::vector<std::pair<double, double>> video;  // the line-locked analog videos analog_vtx found (runs first)
    if (const auto* an = ctx.cache.get<std::vector<Emission>>("analog_vtx"))
      for (const auto& e : *an) video.emplace_back(e.f_lo_mhz * 1e6 - ctx.cap.fc, e.f_hi_mhz * 1e6 - ctx.cap.fc);
    std::vector<Emission> em = detect(ctx.cap.iq(), ctx.cap.fs, ctx.cap.fc, false, video);
    std::vector<Emission> ht = hop_train_emissions(ctx, em);
    em.insert(em.end(), ht.begin(), ht.end());
    return em;
  }

  // python _hop_trains: hopping links of any modulation from the energy bursts (hoptrain.cpp), named by their
  // published hop timing; a train overlapping a blind OFDM hop is that path's
  static std::vector<Emission> hop_train_emissions(DecodeContext& ctx, const std::vector<Emission>& em) {
    namespace H = hoptrain;
    if (ctx.det == nullptr) return {};
    std::vector<H::HBox> coarse;
    for (const auto& s : ctx.det->signals) {
      if (!s.flags.empty()) continue;
      for (const auto& b : s.bursts)
        if (b.kind != "continuous") coarse.push_back({b.t0, b.t1, b.f0, b.f1, b.mean_snr_db});
    }
    std::vector<H::HBox> boxes = H::gate(coarse);
    if (boxes.size() < 4) return {};
    boxes = H::refine_all(ctx.cap.iq(), ctx.cap.fs, ctx.cap.fc, boxes);
    std::vector<std::array<double, 4>> ofdm;
    for (const auto& e : em)
      if (starts_with(e.label, "ofdm_hop"))
        ofdm.push_back({e.start_us * 1e-6, e.end_us * 1e-6, e.f_lo_mhz * 1e6, e.f_hi_mhz * 1e6});
    std::vector<Emission> out;
    for (const auto& tr : H::hop_trains(boxes, ctx.cap.duration())) {
      if (!tr.period_ms) continue;  // no hop lattice: bursty, not a hopping link
      bool overlaps = false;
      for (const auto& b : tr.bursts)
        for (const auto& o : ofdm)
          overlaps = overlaps || (std::min(b.t1, o[1]) > std::max(b.t0, o[0]) && std::min(b.f1, o[3]) > std::max(b.f0, o[2]));
      if (overlaps) continue;
      Json mb = catalog::hop_model(tr.bw_mhz, tr.on_us, tr.period_ms);
      if (mb.is_null() && !H::unknown_train_ok(tr)) continue;
      const dvec& chs = tr.channels_mhz;
      const double cmin = *std::min_element(chs.begin(), chs.end()), cmax = *std::max_element(chs.begin(), chs.end());
      Json feats = {{"hop_bw_mhz", tr.bw_mhz},           {"hop_us", tr.on_us},
                    {"hop_period_ms", *tr.period_ms},     {"lattice_fit", tr.lattice_fit},
                    {"n_hops", tr.bursts.size()},         {"n_channels", tr.n_channels},
                    {"hop_channels_mhz", chs},            {"model", mb},
                    {"train_id", py_round(tr.bursts[0].t0 * 1e6, 1)}};
      if (!mb.is_null()) {
        feats["role"] = "drone";
      } else {  // PLAN I3: unknown hopping link, measured only
        feats["hop_rate_per_s"] = py_round(1e3 / *tr.period_ms, 1);
        feats["hop_span_mhz"] = py_round(cmax - cmin + tr.bw_mhz, 2);
        const auto bc = bands::uav_link_band((cmax + cmin) / 2 * 1e6);
        feats["band_context"] = bc ? Json(*bc) : Json(nullptr);
      }
      const double conf = mb.is_null() ? kUnknownHopConf : mb["candidates"].size() == 1 ? 0.55 : 0.5;
      for (const auto& b : tr.bursts) {
        const double c = (b.f0 + b.f1) / 2e6;
        double ch = chs[0];
        for (double x : chs)
          if (std::fabs(x - c) < std::fabs(ch - c)) ch = x;
        Emission e;
        e.family = "digital_vtx";
        e.label = "hop_train";
        e.start_us = py_round(b.t0 * 1e6, 1);
        e.end_us = py_round(b.t1 * 1e6, 1);
        e.f_lo_mhz = py_round(b.f0 / 1e6, 3);
        e.f_hi_mhz = py_round(b.f1 / 1e6, 3);
        e.center_mhz = py_round((b.f0 + b.f1) / 2e6, 3);
        e.snr_db = py_round(b.snr, 1);
        e.confidence = conf;
        e.features = feats;
        e.features["channel_mhz"] = ch;
        out.push_back(std::move(e));
      }
    }
    return out;
  }

  bool in_range(double lo, double hi) const override {
    return in_ranges(lo, hi, bands::digital_link_ranges());
  }

  bool keep(const Emission& e) const override {
    if (e.family == "herelink") return e.center_mhz * 1e6 >= kHerelinkMinHz && e.confidence >= 0.5;
    if (e.family == "hdzero") return true;
    if (e.family != "digital_vtx") return false;
    // inside a licensed cellular band 15/30 kHz OFDM is the operator's carrier
    static const std::regex cellular("^[bn]\\d");
    for (const auto& k : bands::band_keys(e.center_mhz * 1e6, e.center_mhz * 1e6))
      if (std::regex_search(k, cellular)) return false;
    // 802.11-family numerology at a scaled clock is the Wi-Fi receivers'
    return !(e.features.contains("role") && e.features["role"] == "wifi");
  }

  // python: herelink (family, "", round(center, 0)); blind links (family, label, carrier_mhz)
  std::string group_key(const Emission& e) const override {
    if (e.family == "herelink" || e.family == "hdzero") return e.family + "||" + py_float_repr(np::round(e.center_mhz, 0));
    if (starts_with(e.label, "ofdm_hop") || e.label == "hop_train")   // one signal per hop channel
      return e.family + "|" + e.label + "|" + py_repr(e.features.contains("channel_mhz") ? e.features["channel_mhz"] : Json(nullptr));
    return e.family + "|" + e.label + "|" + py_repr(e.features.contains("carrier_mhz") ? e.features["carrier_mhz"] : Json(nullptr));
  }

  // python arbitrate: a blind OFDM link that a DJI video link or Herelink of the same subcarrier
  // spacing covers over more than half of its band is that receiver's signal (recorded on the host)
  // python _drop_explained_unknown_hops (PLAN I3): an unknown hop train is dropped (recorded on the host) when another
  // receiver's signal covers >= kUnknownHopExplained of its channels (> half the hop width, overlapping in time)
  // A train named only from its hop timing is dropped the same way when the other receiver DECODED those hops
  // (status success), e.g. an FLRC link that also fits the Autel SkyLink uplink timing (bench 2026-12-16).
  std::vector<Signal> drop_explained_unknown_hops(std::vector<Signal> signals) const {
    std::vector<size_t> unk, named, others, decoded;
    for (size_t i = 0; i < signals.size(); ++i) {
      const Signal& s = signals[i];
      const bool mine = s.features.value("decoder", std::string()) == name();
      const bool u = mine && starts_with(s.label, kUnknownHopLabel);
      const bool n = mine && !u && s.label.size() >= std::string(kNamedHopSuffix).size() &&
                     s.label.compare(s.label.size() - std::string(kNamedHopSuffix).size(), std::string::npos,
                                     kNamedHopSuffix) == 0;
      if (u) unk.push_back(i);
      else others.push_back(i);
      if (n) named.push_back(i);
      if (!mine && s.decoded.status == "success") decoded.push_back(i);
    }
    if (unk.empty() && named.empty()) return signals;
    // insertion order, as the python dict keyed (named, train_id)
    std::vector<std::pair<std::pair<bool, double>, std::vector<size_t>>> trains;
    auto add = [&](size_t i, bool is_named) {
      const std::pair<bool, double> key{is_named, signals[i].emissions[0].features["train_id"].get<double>()};
      auto it = std::find_if(trains.begin(), trains.end(), [&](const auto& t) { return t.first == key; });
      if (it == trains.end()) trains.push_back({key, {i}});
      else it->second.push_back(i);
    };
    for (size_t i : unk) add(i, false);
    for (size_t i : named) add(i, true);
    std::vector<uint8_t> drop(signals.size(), 0);
    for (const auto& [key, members] : trains) {
      const std::vector<size_t>& hosts = key.first ? decoded : others;
      std::vector<std::pair<size_t, size_t>> hits;
      for (size_t m : members) {
        const Signal& s = signals[m];
        for (size_t o : hosts) {
          const Signal& h = signals[o];
          if (!(std::min(h.f1, s.f1) - std::max(h.f0, s.f0) > 0.5 * std::min(h.bw(), s.bw()))) continue;
          bool tov = false;
          for (const auto& a : h.bursts)
            for (const auto& b : s.bursts) tov = tov || std::min(a.t1, b.t1) > std::max(a.t0, b.t0);
          if (tov) {
            hits.push_back({m, o});
            break;
          }
        }
      }
      if (!(static_cast<double>(hits.size()) >= kUnknownHopExplained * static_cast<double>(members.size()))) continue;
      if (!hits.empty()) {
        double flo = signals[members[0]].f0, fhi = signals[members[0]].f1;
        for (size_t m : members) flo = std::min(flo, signals[m].f0), fhi = std::max(fhi, signals[m].f1);
        Json rec = Json::object();
        rec["decoder"] = name();
        rec["label"] = signals[hits[0].first].label;
        rec["f_low_hz"] = py_round_int(flo);
        rec["f_high_hz"] = py_round_int(fhi);
        rec["note"] = "hopping bursts on " + std::to_string(members.size()) + " channel(s), " +
                      std::to_string(hits.size()) + " inside this signal: the same transmitter";
        Signal& h = signals[hits[0].second];
        if (!h.detection.contains("explained_receiver_detections")) h.detection["explained_receiver_detections"] = Json::array();
        h.detection["explained_receiver_detections"].push_back(rec);
      }
      for (size_t m : members) drop[m] = 1;
    }
    std::vector<Signal> keep;
    for (size_t i = 0; i < signals.size(); ++i)
      if (!drop[i]) keep.push_back(std::move(signals[i]));
    return keep;
  }

  std::vector<Signal> arbitrate(std::vector<Signal> signals, DecodeContext&) const override {
    signals = drop_explained_unknown_hops(std::move(signals));
    auto is_gen = [&](const Signal& s) {
      return s.features.value("decoder", std::string()) == name() && !starts_with(s.label, "Herelink") &&
             !starts_with(s.label, "HDZero");
    };
    bool any = false;
    for (const auto& s : signals) any = any || is_gen(s);
    if (!any) return signals;
    std::vector<std::pair<size_t, dvec>> hosts;
    for (size_t i = 0; i < signals.size(); ++i) {
      const Signal& s = signals[i];
      const std::string dec = s.features.value("decoder", std::string());
      dvec scs;
      if (dec == "dji") {
        for (const auto& e : s.emissions)
          if (e.label != "uplink" && e.features.contains("scs_khz") && e.features["scs_khz"].is_number())
            scs.push_back(e.features["scs_khz"].get<double>());
      } else if (dec == name() && starts_with(s.label, "Herelink")) {
        scs.push_back(15.0);
      } else if (dec == name() && starts_with(s.label, "HDZero")) {
        scs.push_back(26.367);
      } else {
        continue;
      }
      hosts.emplace_back(i, scs);
    }
    // a blind hop that a DJI RC uplink hop covers (same time, same band) is the DJI receiver's; hops
    // that mostly sit inside a DJI video link's bursts and band are slices of that video
    std::vector<size_t> ups, vids;
    for (size_t i = 0; i < signals.size(); ++i) {
      if (signals[i].features.value("decoder", std::string()) != "dji") continue;
      if (signals[i].label.find("uplink") != std::string::npos) ups.push_back(i);
      if (signals[i].label.find("video") != std::string::npos) vids.push_back(i);
    }
    auto record = [&](Signal& h, const Signal& s, const char* note) {
      Json rec = Json::object();
      rec["decoder"] = name();
      rec["label"] = s.label;
      rec["f_low_hz"] = py_round_int(s.f0);
      rec["f_high_hz"] = py_round_int(s.f1);
      rec["note"] = note;
      if (!h.detection.contains("explained_receiver_detections")) h.detection["explained_receiver_detections"] = Json::array();
      h.detection["explained_receiver_detections"].push_back(rec);
    };
    std::vector<uint8_t> drop(signals.size(), 0);
    for (size_t i = 0; i < signals.size(); ++i) {
      const Signal& s = signals[i];
      if (!is_gen(s)) continue;
      const Json& F = s.decoded.fields;
      if (F.contains("hop_us") && !F["hop_us"].is_null()) {
        bool done = false;
        for (size_t u : ups) {
          const Signal& h = signals[u];
          if (!(std::min(h.f1, s.f1) - std::max(h.f0, s.f0) > 0.5 * std::min(h.bw(), s.bw()))) continue;
          bool tov = false;
          for (const auto& a : h.emissions)
            for (const auto& b : s.emissions) tov = tov || std::min(a.end_us, b.end_us) - std::max(a.start_us, b.start_us) > 0;
          if (!tov) continue;
          record(signals[u], s, "the same hops found blind (numerology, band, timing): corroborates it");
          drop[i] = done = true;
          break;
        }
        if (done) continue;
        for (size_t v : vids) {
          const Signal& h = signals[v];
          if (!(std::min(h.f1, s.f1) - std::max(h.f0, s.f0) > 0.5 * s.bw())) continue;
          int64_t inside = 0;
          for (const auto& b : s.emissions) {
            bool any = false;
            for (const auto& a : h.emissions)
              any = any || std::min(b.end_us, a.end_us) - std::max(b.start_us, a.start_us) > 0.5 * (b.end_us - b.start_us);
            inside += any;
          }
          if (!(2 * inside > static_cast<int64_t>(s.emissions.size()))) continue;
          record(signals[v], s, "narrowband slices of this link's bursts, found blind: part of it");
          drop[i] = true;
          break;
        }
        continue;
      }
      const double scs = F.contains("scs_khz") && F["scs_khz"].is_number() ? F["scs_khz"].get<double>() : 0.0;
      for (const auto& [hi, hs] : hosts) {
        Signal& h = signals[hi];
        bool same = false;
        for (double v : hs) same = same || std::fabs(scs / v - 1) < 0.03;
        if (!(std::min(h.f1, s.f1) - std::max(h.f0, s.f0) > 0.5 * std::min(h.bw(), s.bw()) && same)) continue;
        Json rec = Json::object();
        rec["decoder"] = name();
        rec["label"] = s.label;
        rec["f_low_hz"] = py_round_int(s.f0);
        rec["f_high_hz"] = py_round_int(s.f1);
        rec["note"] = "the same OFDM link found blind (numerology, band, bursts): corroborates it";
        if (!h.detection.contains("explained_receiver_detections"))
          h.detection["explained_receiver_detections"] = Json::array();
        h.detection["explained_receiver_detections"].push_back(rec);
        carry_fingerprint(F, h);
        drop[i] = 1;
        break;
      }
    }
    std::vector<Signal> keep;
    for (size_t i = 0; i < signals.size(); ++i)
      if (!drop[i]) keep.push_back(std::move(signals[i]));
    return keep;
  }

  DecodeResult summarise(const std::vector<Emission>& em, const Signal*) const override {
    const Emission* best = &em[0];
    for (const auto& x : em)
      if (x.confidence > best->confidence) best = &x;
    const Emission& e = *best;
    const Json& F = e.features;
    Json labels = Json::object();
    for (const auto& x : em) labels[x.label] = labels.value(x.label, 0) + 1;
    static const char* keys[] = {"pci",          "nid1",       "carrier_mhz",    "cfo_hz",          "cfo_ppm",
                                 "bw_mhz",       "scs_khz",    "tu_us",          "cp_us",           "symbol_us",
                                 "numerology",   "frame_period_ms", "burst_us",  "clock_ppm",       "pss_instances",
                                 "role",         "matches",    "cp_fraction",    "duty_cycle",      "symbol_grids",
                                 "line_z",       "strong_windows", "link_snr_db", "channel_mhz",   "hop_bw_mhz",
                                 "hop_us",       "n_hops",     "n_channels",     "hop_period_ms",   "paired_link_mhz", "tx_antennas",
                                 "system_candidates", "channel",  "bandwidth_mode", "fft_size", "sample_rate_msps",
                                 "used_subcarriers", "continual_pilots", "pilot_coherence", "data_coherence",
                                 "cp_fold_contrast", "n_symbols", "preamble_ms", "frame_symbols", "frame_rate_fps",
                                 "lattice_fit",  "hop_channels_mhz", "hop_rate_per_s", "hop_span_mhz",
                                 "band_context", "sync",     "system_id",      "lte_pss",  "system_like",
                                 "preamble_z",   "found_by",   "preamble_times_ms", "preamble_period_ms",
                                 "n_preambles",  "preamble_carrier_mhz"};
    Json fields = Json::object();
    for (const char* k : keys)
      if (F.contains(k) && !F[k].is_null()) fields[k] = F[k];
    fields["n_bursts"] = em.size();
    fields["labels"] = labels;
    if (e.label == "hop_train" && F.contains("model") && !F["model"].is_null()) fields["model"] = F["model"];
    if (e.label.rfind("ofdm_hop", 0) == 0) {   // model level from the hop timing (research, PLAN M6)
      auto opt = [&](const char* k) {
        return F.contains(k) && F[k].is_number() ? std::optional<double>(F[k].get<double>()) : std::nullopt;
      };
      Json mb = catalog::hop_model(opt("hop_bw_mhz"), opt("hop_us"), opt("hop_period_ms"));
      if (!mb.is_null()) fields["model"] = std::move(mb);
    }
    if (F.contains("system_candidates") && F["system_candidates"].is_array() && !F["system_candidates"].empty()) {
      // model level (research, PLAN M3 / M4)
      auto opt = [&](const char* k) {
        return F.contains(k) && F[k].is_number() ? std::optional<double>(F[k].get<double>()) : std::nullopt;
      };
      std::optional<int> na;
      if (F.contains("tx_antennas") && F["tx_antennas"].is_object() && F["tx_antennas"].contains("tx_antennas") &&
          F["tx_antennas"]["tx_antennas"].is_number())
        na = F["tx_antennas"]["tx_antennas"].get<int>();
      Json mb = catalog::model_candidates(F["system_candidates"], opt("carrier_mhz"), opt("bw_mhz"), na);
      if (!mb.is_null()) fields["model"] = std::move(mb);
    }
    const bool has_like = F.contains("system_like") && F["system_like"].is_string();
    if (has_like) {  // LTE PSS without SSS + numerology (inferred)
      const std::string sys = F["system_like"].get<std::string>();
      const auto fm = catalog::system_models(sys);
      const Json nid2 = F.contains("lte_pss") ? F["lte_pss"].value("nid2", Json(nullptr)) : Json(nullptr);
      fields["model"] = drone_models::model_block(fm ? fm->first : sys, fm ? fm->second : std::vector<std::string>{},
                                                  {"system " + sys + " (research catalog)",
                                                   "LTE PSS N_ID2 " + py_str(nid2) + " without SSS"},
                                                  "inferred");
    }
    const bool has_sid = F.contains("system_id") && !F["system_id"].is_null();
    if (has_sid) fields["model"] = F["system_id"]["model"];  // sync identification overrides the numerology catalog
    auto get = [&](const char* k) { return F.contains(k) ? F[k] : Json(nullptr); };
    std::string status = "partial", reason, label, mod, ev;
    if (e.family == "hdzero") {
      fields["model"] = catalog::hdzero_model(py_str(get("bandwidth_mode")));
      reason = "HDZero PHY synchronised (symbol timing, carrier, pilots, video frame); the video samples are "
               "mapped straight onto the subcarriers (JSCC) with no published format: not decoded";
      label = "HDZero digital FPV video link";
      mod = "OFDM " + py_str(get("scs_khz")) + " kHz SCS (1024 FFT at 27 MSps), CP " + py_str(get("cp_us")) + " us, " +
            py_str(get("used_subcarriers")) + " subcarriers";
      const Json fps = get("frame_rate_fps"), pre = get("preamble_ms");
      ev = "HDZero continual pilots coherent on channel " + py_str(get("channel")) + " (" + py_str(get("carrier_mhz")) +
           " MHz, " + py_str(get("cfo_ppm")) + " ppm): pilot coherence " + py_str(get("pilot_coherence")) + " vs " +
           py_str(get("data_coherence")) + " on the data carriers beside them over " + py_str(get("n_symbols")) +
           " symbols, CP fold contrast " + py_str(get("cp_fold_contrast")) + ", " + py_str(get("bw_mhz")) + " MHz, SNR " +
           py_str(get("link_snr_db")) + " dB";
      if (truthy_num(fps))
        ev += "; per-frame preamble every " + py_str(get("frame_period_ms")) + " ms (" + py_str(fps) + " fps)";
      else if (pre.is_array() && !pre.empty())
        ev += "; preamble at " + py_str(pre) + " ms";
    } else if (e.family == "herelink") {
      const bool has_pci = F.contains("pci") && !F["pci"].is_null();
      reason = std::string("LTE-like PHY synchronised (PSS") + (has_pci ? "+SSS -> PCI" : "") +
               "); video payload is proprietary/encrypted";
      label = "Herelink (CubePilot) drone video/control link";
      mod = "OFDM 15 kHz SCS (LTE Rel-8 DL PHY)";
      const Json cmj = get("carrier_mhz");
      const double cm = truthy_num(cmj) ? cmj.get<double>() : e.center_mhz;
      const std::string ism = cm < 3000 ? "2.4 GHz" : cm >= 5650 ? "5.8 GHz" : "5 GHz";
      ev = "LTE PSS at " + py_str(cmj) + " MHz in the " + ism + " band with Herelink TDD subframe rhythm (" +
           py_repr(labels) + ")" + (has_pci ? ", PCI " + py_str(F["pci"]) : "");
    } else if (e.label == "hop_train" && (!F.contains("model") || F["model"].is_null())) {
      status = "not_possible";
      reason = "a frequency-hopping link of unidentified modulation whose hop timing matches no published model "
               "(encrypted military / proprietary links hop like this); measured, nothing to demodulate";
      const bool has_bc = F.contains("band_context") && F["band_context"].is_string();
      const std::string bc = has_bc ? F["band_context"].get<std::string>() : std::string();
      label = std::string(kUnknownHopLabel) + " (" + py_str(get("hop_bw_mhz")) + " MHz hops, " +
              py_str(get("hop_rate_per_s")) + " hops/s)";
      if (has_bc) label += " in the " + bc.substr(0, bc.find(" ("));
      mod = "hopping bursts " + py_str(get("hop_bw_mhz")) + " MHz x " + py_str(get("hop_us")) +
            " us (modulation not identified)";
      ev = "energy bursts grouped by width and on-time: " + py_str(get("n_hops")) + " bursts of " + py_str(get("hop_us")) +
           " us x " + py_str(get("hop_bw_mhz")) + " MHz on " + py_str(get("n_channels")) + " channels " +
           py_str(get("hop_channels_mhz")) + " MHz (span " + py_str(get("hop_span_mhz")) + " MHz), hop period " +
           py_str(get("hop_period_ms")) + " ms (" + py_str(get("hop_rate_per_s")) + " hops/s, lattice fit " +
           py_str(get("lattice_fit")) + "); no published hop timing matches";
      if (has_bc) ev += "; band: " + bc;
    } else if (e.label == "hop_train") {
      const Json& mb = F["model"];
      std::string names;
      for (const auto& c : mb["candidates"]) names += (names.empty() ? "" : " / ") + c.get<std::string>();
      status = "not_possible";
      reason = "a hopping link of unpublished modulation, identified only by its published hop timing "
               "(research: third-party measurements, one unit per model); nothing to demodulate";
      label = names + "-like hopping link (hop timing)";
      mod = "hopping bursts " + py_str(get("hop_bw_mhz")) + " MHz x " + py_str(get("hop_us")) +
            " us (modulation not identified)";
      std::string mev;
      if (mb.contains("evidence"))
        for (const auto& x : mb["evidence"]) mev += (mev.empty() ? "" : "; ") + x.get<std::string>();
      ev = "energy bursts grouped by width and on-time: " + py_str(get("n_hops")) + " bursts of " + py_str(get("hop_us")) +
           " us x " + py_str(get("hop_bw_mhz")) + " MHz on " + py_str(get("n_channels")) + " channels " +
           py_str(get("hop_channels_mhz")) + " MHz, hop period " + py_str(get("hop_period_ms")) + " ms (lattice fit " +
           py_str(get("lattice_fit")) + "); " + mev;
    } else if (starts_with(e.label, "ofdm_hop")) {
      const Json sj = get("scs_khz");
      const double scs = sj.is_number() ? sj.get<double>() : 0.0;
      std::string sc = fmt("%.2f", scs);
      while (!sc.empty() && sc.back() == '0') sc.pop_back();
      if (!sc.empty() && sc.back() == '.') sc.pop_back();
      const std::string role = F.value("role", std::string()), num = F.value("numerology", std::string());
      const Json nch = get("n_channels");
      const bool hopping = nch.is_number() && nch.get<double>() >= 2;
      if (has_sid)                              // identified by its preamble (walksnail.cpp)
        label = F["system_id"]["system"].get<std::string>() + "-like goggle / VRX uplink (preamble)";
      else if (role == "drone")
        label = std::string("OFDM ") + (hopping ? "hopping " : "") + "RC uplink-like (" + numerology_name(num) +
                " numerology, " + sc + " kHz SCS)";
      else if (role == "infrastructure")
        label = "OFDM fixed-wireless uplink-like (" + numerology_name(num) + " numerology, " + sc + " kHz SCS)";
      else
        label = std::string("unknown OFDM ") + (hopping ? "hopping" : "narrowband burst") + " link (" + sc + " kHz SCS)";
      reason = std::string("narrowband CP-OFDM bursts (") + (hopping ? "hopping between channels" : "on one channel") +
               "), found and measured blindly; no protocol receiver identified them";
      mod = "OFDM " + sc + " kHz SCS, CP " + py_str(get("cp_us")) + " us, ~" + py_str(get("hop_bw_mhz")) + " MHz hops";
      const Json pl = get("paired_link_mhz");
      ev = "blind CP-OFDM hops: Tu " + py_str(get("tu_us")) + " us, CP " + py_str(get("cp_us")) + " us, " +
           std::to_string(em.size()) + " hop(s) on this channel (" + py_str(get("channel_mhz")) + " MHz), " +
           py_str(get("n_hops")) + " hops on " + py_str(get("n_channels")) + " channel(s) in the capture, " +
           py_str(get("hop_us")) + " us x " + py_str(get("hop_bw_mhz")) + " MHz each, hop period " +
           py_str(get("hop_period_ms")) + " ms" +
           (pl.is_array() && !pl.empty() ? "; same numerology as the OFDM link at " + py_str(pl) + " MHz" : "");
      if (has_sid) {
        reason = "identified by its sync sequence (" + F["system_id"]["sequence"].get<std::string>() +
                 "); the payload is proprietary / encrypted";
        ev = "matched preamble search: " + py_str(get("n_hops")) + " burst(s) of " + py_str(get("hop_us")) + " us x " +
             py_str(get("hop_bw_mhz")) + " MHz at " + py_str(get("channel_mhz")) + " MHz, preamble z " +
             py_str(get("preamble_z")) + ", burst period " + py_str(get("hop_period_ms")) + " ms; OFDM Tu " +
             py_str(get("tu_us")) + " us, CP " + py_str(get("cp_us")) + " us (bench numerology)";
      }
    } else {
      const Json s = get("scs_khz");
      const double scs = s.is_number() ? s.get<double>() : 0.0;
      std::string sc = fmt("%.2f", scs);  // f"{scs:.2f}".rstrip("0").rstrip(".")
      while (!sc.empty() && sc.back() == '0') sc.pop_back();
      if (!sc.empty() && sc.back() == '.') sc.pop_back();
      const std::string role = F.value("role", std::string()), num = F.value("numerology", std::string());
      const bool hop_like = F.value("unsegmented", std::string()) == "short_or_hopping_bursts";  // strong, unsegmented
      const bool sid_label = has_sid && F["system_id"].contains("label") && F["system_id"]["label"].is_string();
      if (sid_label) {  // identified by a fixed preamble (lightbridge.cpp)
        label = F["system_id"]["label"].get<std::string>();
      } else if (has_sid) {
        const Json& sid = F["system_id"];
        const Json& mdl = sid["model"]["model"];
        label = sid["system"].get<std::string>() + " video link" +
                (mdl.is_string() && !mdl.get<std::string>().empty() ? " (" + mdl.get<std::string>() + ")" : "");
      } else if (has_like) {  // LTE PSS without SSS + numerology: inferred, "-like"
        const auto fm = catalog::system_models(F["system_like"].get<std::string>());
        label = (fm ? fm->first : F["system_like"].get<std::string>()) +
                "-like drone video link (LTE-like PSS without cell id, " + sc + " kHz SCS)";
      } else if (hop_like && (role == "drone" || role == "infrastructure"))
        label = "OFDM link-like (" + numerology_name(num) + " numerology, " + sc + " kHz SCS)";
      else if (role == "drone")
        label = "OFDM drone video link-like (" + numerology_name(num) + " numerology, " + sc + " kHz SCS)";
      else if (role == "infrastructure")
        label = "OFDM fixed-wireless link-like (" + numerology_name(num) + " numerology, " + sc + " kHz SCS)";
      else
        label = std::string("unknown OFDM ") + (truthy_num(get("frame_period_ms")) ? "TDD " : "") + "link (" + sc +
                " kHz SCS)";
      const bool low = F.contains("low_snr") && F["low_snr"].is_boolean() && F["low_snr"].get<bool>();
      if (hop_like)
        label += ", short or hopping bursts";
      else if (low)
        label += ", low SNR";  // confirmed over the whole capture but below the burst floor
      const std::string band_ctx = F.contains("band_context") && F["band_context"].is_string()
                                       ? F["band_context"].get<std::string>() : std::string();
      if (!band_ctx.empty() && !sid_label) label += " in the " + band_ctx.substr(0, band_ctx.find(" ("));  // PLAN G8
      reason = has_sid ? "CP-OFDM link found blindly and identified by its sync sequence (" +
                             F["system_id"]["sequence"].get<std::string>() + "); the payload is proprietary / encrypted"
               : role == "drone" || role == "infrastructure"
                   ? "CP-OFDM link found and measured blindly; the numerology resembles a known system but no "
                     "protocol receiver identified it"
                   : "CP-OFDM link found and measured blindly; numerology unknown, no protocol to decode";
      mod = "OFDM " + sc + " kHz SCS, CP " + py_str(get("cp_us")) + " us";
      const Json tx = F.contains("tx_antennas") && F["tx_antennas"].is_object() ? F["tx_antennas"] : Json::object();
      if (tx.contains("tx_antennas") && tx["tx_antennas"].is_number() && tx["tx_antennas"].get<int>() == 2) {
        const std::string scheme = tx.value("verdict", std::string()) == "2tx_stbc_like" ? "STBC" : "SFBC";
        if (!label.empty() && label.back() == ')')  // inferred from the data statistics: "-like"
          label = label.substr(0, label.size() - 1) + ", 2-TX " + scheme + "-like)";
        else
          label += " (2-TX " + scheme + "-like)";
        mod += ", 2 transmit antennas (" + scheme + "-like)";
      }
      std::string burstdesc, tail;
      if (hop_like) {
        burstdesc = "CP confirmed over the whole capture at a high SNR, but no burst could be segmented: short or "
                    "hopping bursts (e.g. an RC uplink) or a piece of a stronger signal; role not claimed";
        tail = "symbol-rate line z " + py_str(get("line_z")) + ", " + py_str(get("strong_windows")) +
               " strong 1 ms windows, ACF z " + py_str(get("acf_z")) + ", SNR " + py_str(get("link_snr_db")) + " dB";
      } else if (low) {
        burstdesc = "CP confirmed over the whole capture but each burst is below the per-symbol floor "
                    "(far / minimal-hardware drone)";
        tail = "symbol-rate line z " + py_str(get("line_z")) + ", " + py_str(get("strong_windows")) +
               " strong 1 ms windows, ACF z " + py_str(get("acf_z")) + ", SNR " + py_str(get("link_snr_db")) + " dB";
      } else {
        burstdesc = std::to_string(em.size()) + " burst(s), duty " + py_str(get("duty_cycle")) + ", frame period " +
                    py_str(get("frame_period_ms")) + " ms";
        tail = "symbol-rate line z " + py_str(get("line_z")) + ", " + py_str(get("strong_windows")) +
               " strong 1 ms windows, SNR " + py_str(get("link_snr_db")) + " dB";
      }
      ev = "blind CP-OFDM: Tu " + py_str(get("tu_us")) + " us, CP " + py_str(get("cp_us")) + " us (" +
           py_str(get("cp_fraction")) + " Tu), " + py_str(get("bw_mhz")) + " MHz at " + py_str(get("carrier_mhz")) +
           " MHz, " + burstdesc + ", " + tail;
      if (F.value("found_by", std::string()) == "lightbridge_preamble") {  // below the CP floor: found by its preamble
        reason = "identified by its fixed preamble (" + F["system_id"]["sequence"].get<std::string>() +
                 ") in a matched search below the CP floor; the video payload is proprietary / encrypted";
        ev = "matched preamble search: " + py_str(get("n_preambles")) + " preamble(s) at " +
             py_str(get("preamble_times_ms")) + " ms, z " + py_str(get("preamble_z")) + ", period " +
             py_str(get("preamble_period_ms")) + " ms, carrier " + py_str(get("preamble_carrier_mhz")) + " MHz, SNR " +
             py_str(get("link_snr_db")) + " dB; numerology from the template: Tu " + py_str(get("tu_us")) + " us, CP " +
             py_str(get("cp_us")) + " us, " + py_str(get("used_subcarriers")) + " subcarriers, " + py_str(get("bw_mhz")) +
             " MHz";
      } else if (F.contains("preamble_z") && !F["preamble_z"].is_null() && has_sid) {
        ev += "; Lightbridge preamble: " + py_str(get("n_preambles")) + " at " + py_str(get("preamble_times_ms")) +
              " ms, z " + py_str(get("preamble_z")) + ", period " + py_str(get("preamble_period_ms")) + " ms";
      }
      if (!band_ctx.empty()) ev += "; band: " + band_ctx;
      if (tx.contains("verdict") && tx["verdict"].is_string() && !tx["verdict"].get<std::string>().empty()) {
        ev += "; transmit streams: " + tx["verdict"].get<std::string>();
        if (tx.contains("note") && tx["note"].is_string() && !tx["note"].get<std::string>().empty())
          ev += " (" + tx["note"].get<std::string>() + ")";
      }
      if (F.contains("sync") && F["sync"].is_array() && !F["sync"].empty()) {
        std::string t;
        for (size_t q = 0; q < F["sync"].size() && q < 3; ++q) t += (q ? ", " : "") + seq_text(F["sync"][q]);
        ev += "; sync: " + t;
      }
      if (F.contains("lte_pss") && F["lte_pss"].is_object()) {
        const Json& p = F["lte_pss"];
        ev += "; LTE PSS N_ID2 " + py_str(p["nid2"]) + " (root " + py_str(p["root"]) + ") at " + py_str(p["carrier_mhz"]) +
              " MHz, window SNR " + py_str(p["window_snr_db"]) + " dB, " + py_str(p["pss_instances"]) + "/" +
              py_str(p["pss_total"]) + " on the 5 ms grid, no SSS (cell id): not an LTE cell / Herelink";
      }
      const Json cands = F.contains("system_candidates") && F["system_candidates"].is_array() ? F["system_candidates"] : Json::array();
      if (!cands.empty() && !has_sid) {
        auto join = [](const Json& a) {
          std::string r;
          for (const auto& x : a) r += (r.empty() ? "" : ", ") + x.get<std::string>();
          return r;
        };
        ev += "; most like " + cands[0]["system"].get<std::string>() + " (research catalog, matched " +
              join(cands[0]["matched"]) +
              (cands[0]["conflicts"].empty() ? std::string() : "; conflicts " + join(cands[0]["conflicts"])) + ")";
      }
    }
    double lo = em[0].f_lo_mhz, hi = em[0].f_hi_mhz;
    for (const auto& x : em) {
      lo = std::min(lo, x.f_lo_mhz);
      hi = std::max(hi, x.f_hi_mhz);
    }
    return result(status, method(), steps(), fields, reason, label, e.confidence, mod, ev,
                  std::make_pair(lo * 1e6, hi * 1e6));
  }
};

}  // namespace

void register_plugins(si::PluginList& out) { out.push_back(std::make_unique<DigitalVtxDecoder>()); }

}  // namespace si::rx::digital_vtx
