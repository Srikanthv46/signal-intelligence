// Pipeline plugin: single-carrier PSK / DSSS data links on unexplained energy boxes (python: receivers/dsss_link/
// plugin.py; research, PLAN I1, research/drone_transmitters/22_india_defence_drones.md).
#include <algorithm>
#include <memory>
#include <regex>
#include <set>

#include "core/bands_india.hpp"
#include "core/pyfmt.hpp"
#include "decode/plugin.hpp"
#include "receivers/dsss_link/detector.hpp"

namespace si::rx::dsss_link {

namespace {

const std::set<std::string> kPulsed = {"arns_l", "rnss_l5", "radalt"};   // DME / SSR / ADS-B, FMCW altimeters
constexpr double kMinBw = 0.8e6, kMaxBw = 40e6, kMinSnrDb = 6.0, kMinOnS = 1e-3;
constexpr double kWifiBMcps = 11.0;   // 802.11b / g DSSS in the 2.4 GHz band: the Wi-Fi receiver's
constexpr double kConfidence = 0.55;
constexpr const char* kLabel = "Single-carrier PSK / DSSS data link";

class DsssLinkDecoder : public Decoder {
 public:
  std::string name() const override { return "dsss_link"; }
  std::string package() const override { return "dsss_link"; }
  std::string protocol() const override { return "single-carrier PSK / DSSS data link"; }
  std::string method() const {
    return "receivers.dsss_link: envelope, delay-product chip-rate line, width / rate, x^2 / x^4 carrier line (research)";
  }
  std::vector<std::string> steps() const {
    return {"gate: an unexplained energy box 0.8-40 MHz wide, >= 6 dB, >= 1 ms of bursts, outside cellular and "
            "pulsed aeronautical bands",
            "slice at 3 x its width (capture FFT), its bursts only (<= 2^16 samples); envelope k = E|x|^4 / E^2|x|^2 "
            "<= 1.9 (PSK + noise; pulses / OFDM / noise ~2 or more)",
            "chip rate: symmetric lines (>= 12 dB, +-f within 6 dB) in the spectrum of x(t) x*(t - ~Tc/2) over 0.3-1.3 "
            "x the width; the lowest within 6 dB of the strongest, parabolic refinement",
            "width / chip rate 0.7-2.4 (rectangular chips ~2, RRC 1 + alpha)",
            "modulation: one dominant line in x^2 (BPSK) or x^4 (QPSK / QAM), chip-rate sidelines allowed; a two-tone "
            "x^2 spectrum is GFSK / MSK: refused; the line / n gives the carrier"};
  }

  bool can_decode(const Signal& sig, DecodeContext&) const override {
    if (!(kMinBw <= sig.bw() && sig.bw() <= kMaxBw) || sig.snr_db < kMinSnrDb) return false;
    double on = 0;
    for (const auto& b : sig.bursts) on += b.t1 - b.t0;
    if (on < kMinOnS) return false;
    static const std::regex cellular("^[bn]\\d");
    for (const auto& k : bands::band_keys(sig.f0, sig.f1))
      if (std::regex_search(k, cellular) || kPulsed.count(k)) return false;
    return true;
  }

  DecodeResult decode(const Signal& sig, DecodeContext& ctx) const override {
    std::vector<std::pair<double, double>> bursts;
    for (const auto& b : sig.bursts) bursts.emplace_back(b.t0, b.t1);
    const Json r = analyse(ctx.ch, sig.f0, sig.f1, bursts);
    if (r["class"].is_null())
      return result("not_possible", method(), steps(), Json::object(),
                    "not a PSK / DSSS link: " + r["why"].get<std::string>());
    const double rc = r["chip_rate_mcps"].get<double>();
    const auto keys = bands::band_keys(sig.f0, sig.f1);
    if (std::find(keys.begin(), keys.end(), "ism_24") != keys.end() && std::fabs(rc - kWifiBMcps) < 0.2)
      return result("not_possible", method(), steps(), Json::object(),
                    "11 Mchip/s DSSS in the 2.4 GHz band: 802.11b / g, left to the Wi-Fi receiver");
    const auto bc = bands::uav_link_band(r["carrier_mhz"].get<double>() * 1e6);
    const std::string mod = r["modulation"].get<std::string>();
    std::string label = std::string(kLabel) + " (" + fmt("%.3g", rc) + " Mchip/s, " + mod + "-like)";
    if (bc) label += " in the " + bc->substr(0, bc->find(" ("));
    Json fields = Json::object();
    for (auto it = r.begin(); it != r.end(); ++it)
      if (it.key() != "class" && it.key() != "why") fields[it.key()] = it.value();
    if (bc) fields["band_context"] = *bc;
    const bool bpsk = mod == "BPSK";
    std::string ev = "chip / symbol-rate line at " + py_str(r["chip_rate_mcps"]) + " Mchip/s in the delay product (" +
                     py_str(r["rate_line_db"]) + " / " + py_str(r["rate_line_neg_db"]) + " dB at +- the rate), width " +
                     py_str(r["bw_mhz"]) + " MHz = " + py_str(r["bw_over_rate"]) + " x the rate, envelope k " +
                     py_str(r["envelope_k"]) + ", one carrier line in x^" + (bpsk ? "2" : "4") + " (" +
                     py_str(r[bpsk ? "x2_line_db" : "x4_line_db"]) + " dB, " +
                     py_str(r[bpsk ? "x2_dominance_db" : "x4_dominance_db"]) + " dB over the next) -> carrier " +
                     py_str(r["carrier_mhz"]) + " MHz; " + py_str(r["duration_ms"]) + " ms analysed";
    if (bc) ev += "; band: " + *bc;
    return result("partial", method(), steps(), fields,
                  "chip rate and modulation measured; single-carrier PSK and DSSS are not separable without the "
                  "spreading code, and the payload is unknown (military links are encrypted)",
                  label, kConfidence, mod + "-like single carrier, " + py_str(r["chip_rate_mcps"]) + " Mchip/s", ev,
                  std::make_pair(sig.f0, sig.f1));
  }
};

}  // namespace

void register_plugins(si::PluginList& out) { out.push_back(std::make_unique<DsssLinkDecoder>()); }

}  // namespace si::rx::dsss_link
