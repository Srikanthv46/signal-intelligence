// Pipeline plugin: GSM BCCH carriers as capture-level signals (python: receivers/gsm/plugin.py).
// Runs after lte: reads the receiver ppm it publishes (ctx.cache["ppm"]), else ctx.cache["sweep_ppm"].
#include <algorithm>
#include <cmath>
#include <set>

#include "core/bands_india.hpp"
#include "core/npcompat.hpp"
#include "core/parallel.hpp"
#include "core/pyfmt.hpp"
#include "decode/plugin.hpp"
#include "receivers/gsm/sch.hpp"
#include "receivers/gsm/uplink.hpp"

namespace si::rx::gsm {

namespace {

bool truthy(const Json* j) { return j && j->is_object() && !j->empty(); }

constexpr double kFcchPpmKnown = 5.0;     // python FCCH_PPM_KNOWN
constexpr double kFcchPpmUnknown = 30.0;  // python FCCH_PPM_UNKNOWN
constexpr double kFcchPpmAgree = 1.5;     // python FCCH_PPM_AGREE
constexpr double kFcchClean = 0.8;        // python FCCH_CLEAN
constexpr double kCandSnrDb = 8.0;        // python CAND_SNR_DB
constexpr double kCandSnrWeakDb = 2.0;    // python CAND_SNR_WEAK_DB (bench 2026-12-23)
// uplink normal bursts (bench 2026-12-08; python GSM_UL_BANDS, UL_*)
const std::vector<std::string> kUlBands = {"b8_ul", "b3_ul"};
constexpr double kUlBurstMinS = 0.3e-3, kUlBurstMaxS = 2.5e-3;
constexpr size_t kUlMaxBursts = 12;
constexpr double kUlCfoKnown = 3e3, kUlCfoUnknown = 30e-6;

bool in_bands(const Signal& s, const std::vector<std::string>& bl) {
  const auto keys = bands::band_keys(s.f0, s.f1);
  for (const auto& k : bl)
    if (std::find(keys.begin(), keys.end(), k) != keys.end()) return true;
  return false;
}

class GsmDecoder : public Decoder {
 public:
  std::string name() const override { return "gsm"; }
  std::string package() const override { return "gsm"; }
  std::string protocol() const override { return "GSM BCCH (FCCH/SCH)"; }
  bool capture_level() const override { return true; }
  std::vector<std::string> after() const override { return {"lte"}; }

  bool can_decode(const Signal& sig, DecodeContext&) const override {
    return in_bands(sig, gsm_bands()) || in_bands(sig, kUlBands);
  }

  std::vector<Signal> capture_signals(DecodeContext& ctx) const override {
    // adjacent GSM carriers merge into one energy region, so every 200 kHz ARFCN inside a
    // GSM-band region up to 6 MHz wide is tried (LTE carriers are wider and excluded)
    std::vector<const Signal*> cand;
    for (const Signal& s : ctx.det->signals)
      if (searchable(s, ctx.cap) && 100e3 <= s.bw() && s.bw() <= 6e6 && s.snr_db >= kCandSnrWeakDb &&
          in_bands(s, gsm_bands()))
        cand.push_back(&s);
    const Json* p = ctx.cache.get<Json>("ppm");
    const Json* sw = ctx.cache.get<Json>("sweep_ppm");
    const Json* cal = truthy(p) ? p : (truthy(sw) ? sw : nullptr);
    const double ppm = cal ? (*cal)["ppm"].get<double>() : 0.0;
    // weak carriers below the energy detector (python weak_carriers): pseudo signals padded by 60 kHz, searched after
    // the energy signals, at most kWeakMaxArfcns new ARFCNs, reported only with a confirmed FCCH
    std::vector<Signal> weak;
    for (const WeakCarrier& r : weak_carriers(*ctx.det, ctx.det->usable_hz.first, ctx.det->usable_hz.second)) {
      const auto keys = bands::band_keys(r.f0, r.f1);
      bool gb = false;
      for (const auto& k : gsm_bands()) gb = gb || std::find(keys.begin(), keys.end(), k) != keys.end();
      if (!gb) continue;
      Signal w;
      w.f0 = r.f0 - 60e3;
      w.f1 = r.f1 + 60e3;
      w.snr_db = 10 * std::log10(std::max(std::pow(10.0, r.excess_db / 10) - 1, 1e-3));
      Box bx;
      bx.t0 = 0.0;
      bx.t1 = ctx.cap.duration();
      bx.f0 = w.f0;
      bx.f1 = w.f1;
      bx.kind = "continuous";
      w.bursts.push_back(bx);
      weak.push_back(std::move(w));
    }
    struct Item {
      const Signal* sig;
      int a;
      double fr;
      bool weak;
    };
    std::vector<Item> items;  // python _arfcns, deduplicated in order
    std::set<int> seen;
    auto arfcns = [](const Signal& sig, auto&& fn) {
      double lo = sig.f0 + 60e3, hi = sig.f1 - 60e3;
      if (hi < lo) lo = hi = sig.fc();
      for (double f : np::arange<double>(std::ceil(lo / 200e3) * 200e3, hi + 1, 200e3)) {
        const auto af = arfcn_freq(f);
        if (af) fn(af->first, af->second);
      }
    };
    for (const Signal* sig : cand)
      arfcns(*sig, [&](int a, double fr) {
        if (seen.insert(a).second) items.push_back({sig, a, fr, false});
      });
    // python: weak ARFCNs ranked by their 200 kHz mean power, the first kWeakMaxArfcns searched
    struct Wk {
      double snr;
      Item it;
    };
    std::vector<Wk> wk;
    for (const Signal& sig : weak)
      arfcns(sig, [&](int a, double fr) {
        if (seen.insert(a).second) wk.push_back({carrier_snr_db(*ctx.det, fr), {&sig, a, fr, true}});
      });
    std::stable_sort(wk.begin(), wk.end(), [](const Wk& x, const Wk& y) { return -x.snr < -y.snr; });
    for (size_t i = 0; i < wk.size() && i < static_cast<size_t>(kWeakMaxArfcns); ++i) items.push_back(wk[i].it);
    // python: FCCH per ARFCN (tone searched within +-5 ppm of a known receiver ppm, else +-30 ppm), in parallel
    const double span_ppm = cal ? kFcchPpmKnown : kFcchPpmUnknown;
    struct Hit {
      cfvec y;
      double ofs = 0;
      std::optional<Fcch> fc;
      double fppm = 0;
      cdvec y2;                     // CFO-corrected slice
      std::optional<SchMlse> d;     // coherent SCH one TDMA frame after the FCCH
      bool ok = false;
      std::vector<int> bits;
    };
    std::vector<Hit> hits = pmap(items, [&](const Item& it) {
      Hit h;
      auto sl = ctx.ch.slice(it.fr * (1 + ppm * 1e-6), 110e3, kOfs);
      h.y = std::move(sl.y);
      h.ofs = sl.fs;
      h.fc = find_fcch_cfo(h.y, span_ppm * 1e-6 * it.fr + 2e3, kFcchPurWeak);
      if (h.fc) {
        // python _sch; a weak tone counts as FCCH only when the SCH training sequence or its CRC confirms it
        const double ar = -(2.0 * kPi) * h.fc->cfo, inv = 1.0 / h.ofs;
        h.y2.resize(h.y.size());
        for (size_t n = 0; n < h.y.size(); ++n) {
          const double ph = (ar * static_cast<double>(n)) * inv;
          h.y2[n] = np::cmul(cd(h.y[n].real(), h.y[n].imag()), cd(std::cos(ph), std::sin(ph)));
        }
        h.d = demod_sch_mlse(h.y2, h.fc->start + py_round_int(1250 * kSps));
        if (h.d) {
          h.bits = viterbi(h.d->soft);
          const std::vector<int> b25(h.bits.begin(), h.bits.begin() + 25), p10(h.bits.begin() + 25, h.bits.begin() + 35);
          h.ok = crc10_ok(b25, p10);
        }
        if (h.fc->purity < kFcchPurStrong && !(h.ok || (h.d && h.d->ts_corr >= kSchCorrMin))) {
          h.fc.reset();
          h.d.reset();
          h.ok = false;
        }
      }
      if (h.fc) h.fppm = ppm + h.fc->cfo / it.fr * 1e6;
      return h;
    });
    // a GSM BTS clock is within 0.05 ppm: every FCCH tone of one capture shows the same receiver error; the median
    // of the clean ones (purity >= 0.8, else all) is the reference, tones off it are not FCCH
    std::optional<double> ref;
    {
      dvec clean, all;
      for (const Hit& h : hits)
        if (h.fc) {
          all.push_back(h.fppm);
          if (h.fc->purity >= kFcchClean) clean.push_back(h.fppm);
        }
      dvec& v = clean.empty() ? all : clean;
      if (!v.empty()) {
        std::sort(v.begin(), v.end());
        const size_t n = v.size();
        ref = n % 2 ? v[n / 2] : (v[n / 2 - 1] + v[n / 2]) / 2.0;
      }
    }
    std::vector<size_t> idx(items.size());
    for (size_t i = 0; i < idx.size(); ++i) idx[i] = i;
    auto results = pmap(idx, [&](size_t i) {
      const double snr = items[i].weak ? carrier_snr_db(*ctx.det, items[i].fr) : items[i].sig->snr_db;
      return carrier(*items[i].sig, items[i].a, items[i].fr, items[i].weak, snr, ppm, span_ppm, hits[i], ref);
    });
    std::vector<Signal> out;
    for (auto& r : results)
      if (r) out.push_back(std::move(*r));
    for (auto& u : uplink_signals(ctx, cal)) out.push_back(std::move(u));
    return out;
  }

  // python _uplink: GSM uplink normal bursts (bench 2026-12-08). Every 200 kHz uplink ARFCN under a bursty energy
  // signal in a GSM uplink band; each burst's training sequence by coherent correlation. An ARFCN counts when >= 2
  // bursts agree on one TSC, or one burst reaches 0.9.
  std::vector<Signal> uplink_signals(DecodeContext& ctx, const Json* cal) const {
    namespace UL = uplink;
    const double ppm = cal ? (*cal)["ppm"].get<double>() : 0.0;
    struct Per {
      int a;
      double fr, fdl;
      std::vector<std::pair<double, double>> bursts;
      const Signal* sig;
    };
    std::vector<Per> per;
    for (const Signal& sig : ctx.det->signals) {
      if (!(searchable(sig, ctx.cap) && 60e3 <= sig.bw() && sig.bw() <= 1.5e6 && sig.snr_db >= 6 && in_bands(sig, kUlBands)))
        continue;
      std::vector<std::pair<double, double>> bursts;
      for (const Box& b : sig.bursts)
        if (b.kind != "continuous" && kUlBurstMinS <= b.t1 - b.t0 && b.t1 - b.t0 <= kUlBurstMaxS) bursts.emplace_back(b.t0, b.t1);
      if (bursts.empty()) continue;
      std::vector<std::tuple<int, double, double>> fs_;
      auto add = [&](double f) {
        const auto u = UL::ul_arfcn(f);
        if (u && std::find(fs_.begin(), fs_.end(), *u) == fs_.end()) fs_.push_back(*u);
      };
      for (double f : np::arange<double>(std::ceil((sig.f0 - 50e3) / 200e3) * 200e3, sig.f1 + 50e3 + 1, 200e3)) add(f);
      add(sig.fc());
      for (const auto& [a, fr, fdl] : fs_) {
        auto it = std::find_if(per.begin(), per.end(), [&, a = a](const Per& p) { return p.a == a; });
        if (it == per.end()) per.push_back({a, fr, fdl, bursts, &sig});
        else it->bursts.insert(it->bursts.end(), bursts.begin(), bursts.end());
      }
    }
    std::stable_sort(per.begin(), per.end(), [](const Per& x, const Per& y) { return x.fr < y.fr; });
    struct Taken {
      int a;
      double fr, fdl;
      int tsc;
      std::vector<UL::Match> good;
      size_t n_tested;
      const Signal* sig;
      double cfo;
    };
    std::vector<std::optional<Taken>> res = pmap(per, [&](const Per& p) -> std::optional<Taken> {
      std::vector<std::pair<double, double>> bursts = p.bursts;
      std::sort(bursts.begin(), bursts.end());
      bursts.erase(std::unique(bursts.begin(), bursts.end()), bursts.end());
      if (bursts.size() > kUlMaxBursts) bursts.resize(kUlMaxBursts);
      const auto sl = ctx.ch.slice(p.fr * (1 + ppm * 1e-6), 100e3, kOfs);
      const cfvec& y = sl.y;
      const double ofs = sl.fs;
      const double cfo = cal ? kUlCfoKnown : kUlCfoUnknown * p.fr;
      std::vector<std::optional<UL::Match>> ms;
      std::vector<UL::Match> ok;
      for (const auto& [t0, t1] : bursts) {
        ms.push_back(UL::tsc_match(y, ofs, (t0 + t1) / 2, (t1 - t0) / 2 + 20 / kRsym, cfo));
        if (UL::burst_passes(ms.back())) ok.push_back(*ms.back());
      }
      if (ok.empty()) return std::nullopt;
      // a mobile keeps its timeslot every TDMA frame: test the frame-predicted times too
      UL::Match ref = ok[0];
      for (const auto& m : ok)
        if (m.corr > ref.corr) ref = m;
      const double dur = static_cast<double>(y.size()) / ofs;
      const int kn = static_cast<int>(dur / UL::kTdmaFrameS);
      for (int k = -kn - 1; k < kn + 2; ++k) {
        const double t = ref.t_s + k * UL::kTdmaFrameS;
        if (!(UL::kBurstS / 2 <= t && t <= dur - UL::kBurstS / 2)) continue;
        bool near = false;
        for (const auto& m : ms) near = near || (m && std::fabs(t - m->t_s) < UL::kBurstS / 2);
        if (near) continue;
        ms.push_back(UL::tsc_match(y, ofs, t, 30e-6, cfo));
        if (UL::burst_passes(ms.back())) ok.push_back(*ms.back());
      }
      std::array<int, 8> cnt{};
      for (const auto& m : ok) ++cnt[static_cast<size_t>(m.tsc)];
      int tsc = 0;
      for (int k = 1; k < 8; ++k)
        if (cnt[static_cast<size_t>(k)] > cnt[static_cast<size_t>(tsc)]) tsc = k;
      std::vector<UL::Match> good;
      for (const auto& m : ok)
        if (m.tsc == tsc) good.push_back(m);
      std::stable_sort(good.begin(), good.end(), [](const UL::Match& x, const UL::Match& y) { return x.t_s < y.t_s; });
      if (good.size() < 2 && good[0].corr < 0.9) return std::nullopt;
      return Taken{p.a, p.fr, p.fdl, tsc, good, ms.size(), p.sig, cfo};
    });
    std::vector<Taken> taken;
    for (auto& r : res)
      if (r) taken.push_back(std::move(*r));
    // a strong burst leaks into the neighbouring ARFCN's 200 kHz slice: one ARFCN per burst, the best match
    auto mean_corr = [](const Taken& t) {
      double s = 0;
      for (const auto& m : t.good) s += m.corr;
      return s / static_cast<double>(t.good.size());
    };
    std::stable_sort(taken.begin(), taken.end(), [&](const Taken& x, const Taken& y) { return mean_corr(x) > mean_corr(y); });
    std::vector<Taken> keep;
    for (auto& it : taken) {
      bool clash = false;
      for (const auto& o : keep) {
        if (std::fabs(it.fr - o.fr) > 400e3) continue;
        for (const auto& m : it.good)
          for (const auto& k : o.good) clash = clash || std::fabs(m.t_s - k.t_s) < UL::kBurstS / 2;
      }
      if (!clash) keep.push_back(std::move(it));
    }
    std::vector<Signal> out;
    for (const auto& t : keep) {
      bool frames_ok = true;
      for (size_t i = 1; i < t.good.size(); ++i) {
        const double dt = (t.good[i].t_s - t.good[i - 1].t_s) / UL::kTdmaFrameS;
        frames_ok = frames_ok && std::fabs(dt - std::nearbyint(dt)) < 0.05;
      }
      const std::string band = (t.a >= 512 && t.a < 1000) ? "GSM-1800" : "GSM-900";
      double cmin = t.good[0].corr, cmax = t.good[0].corr;
      Json bj = Json::array();
      for (const auto& m : t.good) {
        cmin = std::min(cmin, m.corr), cmax = std::max(cmax, m.corr);
        Json o = Json::object();
        o["t_s"] = py_round(m.t_s, 6);
        o["corr"] = py_round(m.corr, 3);
        o["runner_up"] = py_round(m.runner_up, 3);
        o["cfo_hz"] = py_round_int(m.cfo_hz);
        bj.push_back(o);
      }
      Json fields = Json::object();
      fields["arfcn"] = t.a;
      fields["carrier_hz"] = py_round_int(t.fr);
      fields["downlink_hz"] = py_round_int(t.fdl);
      fields["link"] = "uplink";
      fields["tsc"] = t.tsc;
      fields["bursts"] = bj;
      fields["bursts_tested"] = t.n_tested;
      fields["tdma_frame_spacing_ok"] = frames_ok;
      fields["receiver_ppm"] = py_round(ppm, 2);
      std::vector<std::string> steps = {
          fmt("uplink ARFCN %d (%.1f MHz) channelised at 4 samples/symbol, receiver %+.2f ppm applied", t.a, t.fr / 1e6, ppm),
          fmt("each energy burst: coherent correlation with the 8 GMSK-modulated training sequences (TS 45.002 set 1) "
              "over +-%.1f kHz; a burst counts at >= ", t.cfo / 1e3) +
              py_str(Json(UL::kCorrMin)) + " and >= " + py_str(Json(UL::kMarginMin)) + " over the other seven",
          "frame-predicted burst times (every 4.615 ms from the best burst) tested as well",
          fmt("%zu of %zu bursts: TSC %d", t.good.size(), t.n_tested, t.tsc) +
              (frames_ok && t.good.size() > 1 ? ", spaced by whole TDMA frames (4.615 ms)" : "")};
      const DecodeResult r = result(
          "partial", "GSM uplink normal-burst receiver (this package)", steps, fields,
          "uplink burst identified (training sequence); traffic / signalling payload not decoded (interleaved, usually "
          "A5-ciphered)",
          fmt("%s uplink ARFCN %d (TSC %d)", band.c_str(), t.a, t.tsc), t.good.size() > 1 ? 0.9 : 0.8,
          std::string("GMSK 270.833 ksym/s"),
          fmt("GSM normal bursts: training sequence %d matched (correlation %.2f-%.2f) in %zu burst(s); downlink %.1f MHz",
              t.tsc, cmin, cmax, t.good.size(), t.fdl / 1e6),
          std::make_pair(t.fr - 100e3, t.fr + 100e3));
      std::vector<std::pair<double, double>> bursts;
      for (const auto& m : t.good) bursts.emplace_back(m.t_s - UL::kBurstS / 2, m.t_s + UL::kBurstS / 2);
      Signal o = receiver_signal(bursts, t.fr - 100e3, t.fr + 100e3, r, t.sig->snr_db, name());
      o.features["owns_band"] = true;
      out.push_back(std::move(o));
    }
    return out;
  }

  template <class H>
  std::optional<Signal> carrier(const Signal& sig, int a, double fr, bool weak, double snr, double ppm, double span_ppm,
                                const H& h, std::optional<double> ref) const {
    const double ofs = h.ofs;
    std::vector<std::string> steps = {
        fmt("ARFCN %d (%.1f MHz) channelised at 4 samples/symbol, receiver %+.2f ppm applied", a, fr / 1e6, ppm),
        "FCCH: strongest +67.708 kHz tone within +-" + fmt("%g", span_ppm) +
            " ppm on 0.4 ms STFT frames, then the sliding fraction of power in that tone (142 zero bits, 546 us)"};
    if (weak)
      steps.insert(steps.begin(), "trigger: no energy signal; the 34 ms mean power rises >= " + fmt("%g", kWeakExcessDb) +
                                      fmt(" dB over the floor across %.3f-%.3f MHz (weak carrier)",
                                          (sig.f0 + 60e3) / 1e6, (sig.f1 - 60e3) / 1e6));
    std::optional<Fcch> fc = h.fc;
    Json fields = Json::object();
    fields["arfcn"] = a;
    fields["carrier_hz"] = py_round_int(fr);
    const std::pair<double, double> span{fr - 100e3, fr + 100e3};
    if (fc && std::fabs(h.fppm - *ref) > kFcchPpmAgree) {
      steps.push_back(fmt("tone at %+.2f ppm rejected: the capture's FCCH tones agree on %+.2f ppm (+-", h.fppm, *ref) +
                      fmt("%g", kFcchPpmAgree) + ")");
      fc.reset();
    }
    if (!fc && (sig.bw() > 400e3 || sig.snr_db < kCandSnrDb || weak))
      return std::nullopt;  // multi-carrier regions and weak energy: only FCCH-confirmed ARFCNs
    DecodeResult res;
    if (!fc) {
      steps.push_back("no FCCH in this 32.5 ms window (it repeats every 46 ms)");
      res = result("not_possible", "GSM FCCH/SCH receiver (this package)", steps, fields,
                   "no FCCH burst inside the capture (FCCH every 10 TDMA frames = 46 ms)",
                   fmt("GSM-like downlink ARFCN %d", a), 0.6, std::string("GMSK 270.833 ksym/s"),
                   fmt("always-on ~%.0f kHz carrier on the GSM 200 kHz raster", sig.bw() / 1e3), span);
    } else {
      const int64_t s0 = fc->start;
      const double cfo = fc->cfo, peak = fc->purity;
      // cfo = tone frequency minus 67.708 kHz = carrier offset after the ppm correction
      steps.push_back(fmt("FCCH at %.3f ms, tone purity %.2f, residual CFO %+.0f Hz (receiver %+.2f ppm)",
                          static_cast<double>(s0) / ofs * 1e3, peak, cfo, h.fppm));
      fields["fcch_time_s"] = py_round(static_cast<double>(s0) / ofs, 6);
      fields["residual_cfo_hz"] = py_round_int(cfo);
      fields["receiver_ppm_fcch"] = py_round(h.fppm, 2);
      const bool ok = h.ok;
      if (h.d) {
        steps.push_back(fmt("SCH one TDMA frame later: training-sequence sync (correlation %.2f), least-squares "
                            "channel, 16-state max-log BCJR, Viterbi, CRC-10 %s",
                            h.d->ts_corr, ok ? "OK" : "failed"));
        if (peak < kFcchPurStrong)
          steps.push_back(fmt("weak FCCH (purity %.2f < %g) confirmed by the SCH ", peak, kFcchPurStrong) +
                          (ok ? std::string("CRC") : fmt("training sequence (>= %g)", kSchCorrMin)));
        if (ok) {
          const std::vector<int> b25(h.bits.begin(), h.bits.begin() + 25);
          const Json f = sch_fields(b25);
          for (auto it = f.begin(); it != f.end(); ++it) fields[it.key()] = it.value();
        }
      } else {
        steps.push_back("SCH training sequence not found one frame after the FCCH");
      }
      if (ok) {
        res = result("success", "GSM FCCH/SCH receiver (this package)", steps, fields, "",
                     fmt("GSM BCCH ARFCN %d BSIC %d%d", a, fields["ncc"].get<int>(), fields["bcc"].get<int>()), 0.95,
                     std::string("GMSK 270.833 ksym/s"),
                     fmt("FCCH tone (purity %.2f) + SCH with valid CRC-10", peak), span);
      } else {
        res = result("partial", "GSM FCCH/SCH receiver (this package)", steps, fields,
                     "FCCH found (GSM BCCH carrier confirmed); SCH not decoded", fmt("GSM BCCH ARFCN %d", a), 0.9,
                     std::string("GMSK 270.833 ksym/s"),
                     fmt("FCCH frequency-correction burst (pure +67.7 kHz tone, purity %.2f)", peak), span);
      }
    }
    std::vector<std::pair<double, double>> bursts;
    for (const Box& b : sig.bursts) bursts.emplace_back(b.t0, b.t1);
    Signal o = receiver_signal(bursts, span.first, span.second, res, snr, name());
    o.features["owns_band"] = true;
    for (size_t i = 0; i < std::min(o.bursts.size(), sig.bursts.size()); ++i) o.bursts[i].kind = sig.bursts[i].kind;
    return o;
  }
};

}  // namespace

void register_plugins(PluginList& out) { out.push_back(std::make_unique<GsmDecoder>()); }

}  // namespace si::rx::gsm
