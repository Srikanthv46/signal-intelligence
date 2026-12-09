// Pipeline plugin: microwave ovens (python: receivers/microwave_oven/plugin.py).
#include <algorithm>
#include <memory>
#include <set>

#include "core/pyfmt.hpp"
#include "decode/emission_adapter.hpp"
#include "receivers/microwave_oven/detector.hpp"

namespace si::rx::microwave_oven {

namespace {

class MicrowaveOvenDecoder : public EmissionReceiver {
 public:
  std::string name() const override { return "microwave_oven"; }
  std::string package() const override { return "microwave_oven"; }
  std::string protocol() const override { return "microwave oven"; }
  std::string key() const override { return "microwave_oven"; }
  std::string method() const override { return "receivers.microwave_oven (mains-gated magnetron ridge)"; }
  std::vector<std::string> steps() const override {
    return {"ridge: the energy detector's coarse STFT (1024-pt Hann) in 2400-2500 MHz, log power over each bin's "
            "median, smoothed 4 frames x 3 bins; per frame the peak bin and its excess",
            "bursts: ridge runs >= 12 dB moving < 1 MHz per frame for 2.5-12 ms whose median-filtered track spans "
            "1-15 MHz (an arch: it rises and falls), extended over the noisy start / end of the half-cycle; "
            "on-time 3.5-11 ms",
            "mains gating: bursts spaced one mains period apart (20 ms at 50 Hz, 16.7 ms at 60 Hz, +-3 ms)"};
  }

  std::vector<Emission> run_detector(DecodeContext& ctx) const override {
    // python: schema/requirements.json microwave_oven.min_sample_rate_hz (20 MHz)
    const double rate = std::min(ctx.cap.fs, ctx.cap.bandwidth_hz.value_or(ctx.cap.fs));
    if (rate < 20e6 || ctx.det == nullptr) return {};
    return detect(ctx.det->coarse, ctx.cap.fs, ctx.cap.fc);
  }
  bool in_range(double lo, double hi) const override { return lo < kBandHi && hi > kBandLo; }
  std::string group_key(const Emission&) const override { return "oven"; }

  void finish(Signal& sig, const std::vector<Emission>& em, DecodeContext&) const override {
    sig.detection["description"] =
        "defined by the microwave_oven receiver: " + std::to_string(em.size()) +
        " burst(s) of one strong carrier whose frequency rises and falls a few MHz during each mains half-cycle "
        "(a magnetron), not by energy alone";
  }

  DecodeResult summarise(const std::vector<Emission>& em, const Signal*) const override {
    const Json& F = em[0].features;
    const bool gated = F["mains_gated"].get<bool>();
    Json fields = Json::object();
    fields["n_bursts"] = em.size();
    fields["mains_gated"] = gated;
    fields["mains_hz"] = F["mains_hz"];
    fields["mains_hz_candidates"] = F["mains_hz_candidates"];
    fields["spacings_ms"] = F["spacings_ms"];
    Json bursts = Json::array();
    static const char* keys[] = {"on_ms", "cut_by_block_edge", "track_low_mhz", "track_high_mhz", "track_span_mhz",
                                 "shape", "peak_position", "ridge_db", "track_mhz"};
    double smin = 1e300, smax = -1e300, omin = 1e300, omax = -1e300, flo = 1e300, fhi = -1e300;
    bool any_on = false;
    std::set<std::string> shapes;
    for (const auto& e : em) {
      Json b = Json::object();
      b["t_start_s"] = py_round(e.start_us * 1e-6, 5);
      b["t_end_s"] = py_round(e.end_us * 1e-6, 5);
      for (const char* k : keys) b[k] = e.features[k];
      bursts.push_back(b);
      const double s = e.features["track_span_mhz"].get<double>();
      smin = std::min(smin, s);
      smax = std::max(smax, s);
      if (!e.features["cut_by_block_edge"].get<bool>()) {
        const double o = e.features["on_ms"].get<double>();
        omin = std::min(omin, o);
        omax = std::max(omax, o);
        any_on = true;
      }
      shapes.insert(e.features["shape"].get<std::string>());
      flo = std::min(flo, e.f_lo_mhz);
      fhi = std::max(fhi, e.f_hi_mhz);
    }
    fields["bursts"] = bursts;
    std::string sh;
    for (const auto& s : shapes) sh += (sh.empty() ? "" : ", ") + s;
    std::string ev = std::to_string(em.size()) + fmt(" burst(s) of one carrier moving %.1f-%.1f MHz (", smin, smax) +
                     sh + ")";
    if (any_on) ev += fmt(", on %.1f-%.1f ms", omin, omax);
    if (gated) {
      std::string sps;
      for (const auto& s : F["spacings_ms"]) sps += (sps.empty() ? "" : ", ") + fmt("%.1f", s.get<double>());
      std::string hz;
      if (!F["mains_hz"].is_null()) {
        hz = fmt("%.0f Hz", F["mains_hz"].get<double>());
      } else {
        for (const auto& h : F["mains_hz_candidates"]) hz += (hz.empty() ? "" : " or ") + fmt("%.0f", h.get<double>());
        hz += " Hz";
      }
      ev += ", spaced " + sps + " ms = one mains period (" + hz + ")";
    } else {
      ev += ", mains period not confirmed (one burst, or spacing off the mains period)";
    }
    ev += "; no modulation";
    return result("partial", method(), steps(), fields,
                  "a microwave oven carries no data: the mains-gated arch is the evidence", "Microwave oven-like",
                  em[0].confidence, std::string("unmodulated (magnetron)"), ev, std::make_pair(flo * 1e6, fhi * 1e6));
  }
};

}  // namespace

void register_plugins(si::PluginList& out) { out.push_back(std::make_unique<MicrowaveOvenDecoder>()); }

}  // namespace si::rx::microwave_oven
