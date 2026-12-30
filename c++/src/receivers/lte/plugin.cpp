// Pipeline plugin: LTE cells as capture-level signals (python: receivers/lte/plugin.py).
// Publishes the receiver ppm it uses in ctx.cache["ppm"] (Json, null if unknown) for nr/gsm.
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

#include "core/bands_india.hpp"
#include "core/pyfmt.hpp"
#include "decode/plugin.hpp"
#include "receivers/lte/cellsearch.hpp"
#include "receivers/lte/network.hpp"
#include "receivers/lte/pbch.hpp"
#include "receivers/lte/sib1.hpp"

namespace si::rx::lte {

namespace {

bool in_lte_band(const std::vector<std::string>& keys) {
  for (const auto& [k, v] : lte_bands())
    if (std::find(keys.begin(), keys.end(), k) != keys.end()) return true;
  return false;
}

// energy SNR of a candidate: the PSS correlates over many symbols, so a carrier only a few dB over the floor in
// energy still gives a decisive PSS/SSS (python CAND_SNR_DB)
constexpr double kCandSnrDb = 3.0;
constexpr double kWeakEnergyMinDb = 0.0;   // python WEAK_ENERGY_MIN_DB (bench 2026-12-23)
constexpr int kWeakEnergyMaxRasters = 24;  // python WEAK_ENERGY_MAX_RASTERS

// a Python dict is truthy when not None and not empty
bool truthy(const Json* j) { return j && j->is_object() && !j->empty(); }

// python dict.get(k) on a Json object (None when absent)
Json jget(const Json& o, const char* k) { return o.is_object() && o.contains(k) ? o[k] : Json(nullptr); }

// python _system_info(ctx, c): PBCH -> MIB, then PCFICH / PDCCH (SI-RNTI) / PDSCH -> SIB1 (pbch.cpp, sib1.cpp)
// A cell that cannot be decoded gets a note and never costs the block its other cells (python: ValueError /
// IndexError caught per cell; the C++ stages throw where python raises).
struct SystemInfo {
  std::optional<pbch::Mib> mib;
  std::optional<sib1::Sib1Result> r1;
  std::string note;
};
SystemInfo system_info(DecodeContext& ctx, const Cell& c) {
  SystemInfo out;
  if (c.sss && c.sss->cp != "normal") {
    out.note = "PBCH: extended cyclic prefix not supported";
    return out;
  }
  std::optional<pbch::Grid> g6;
  try {
    g6.emplace(pbch::front_end(ctx.ch, c));
  } catch (const std::exception& e) {
    out.note = std::string("PBCH front end: ") + e.what();
    return out;
  }
  auto mib = pbch::decode_mib(*g6);
  if (!mib) {
    out.note = "PBCH: no CRC-valid MIB in the block";
    return out;
  }
  if (mib->dl_bandwidth_n_rb == 0) {
    out.note = "MIB: reserved dl-Bandwidth code";
    return out;
  }
  out.mib = mib;
  const Capture& cap = ctx.cap;
  // fs a multiple of 15 kHz: the SIB1 grid straight from the IQ
  const bool raw = std::fabs(static_cast<double>(py_round_int(cap.fs / 15e3)) * 15e3 - cap.fs) <= 1e-3;
  const sib1::RawIq iq{cap.samples, cap.fs, cap.fc};
  try {
    out.r1 = sib1::decode_sib1(ctx.ch, c, *out.mib, &*g6, nullptr, raw ? &iq : nullptr);
  } catch (const std::exception& e) {
    out.note = std::string("SIB1: ") + e.what();
  }
  return out;
}

class LteDecoder : public Decoder {
 public:
  std::string name() const override { return "lte"; }
  std::string package() const override { return "lte"; }
  std::string protocol() const override { return "3GPP LTE (E-UTRA) downlink"; }
  bool capture_level() const override { return true; }

  bool can_decode(const Signal& sig, DecodeContext&) const override {
    return in_lte_band(bands::band_keys(sig.f0, sig.f1));
  }

  // python _ppm(ctx, cand)
  Json ppm_cal(DecodeContext& ctx, const std::vector<const Signal*>& cand) const {
    if (ctx.cache.contains("ppm")) {
      const Json* p = ctx.cache.get<Json>("ppm");
      return p ? *p : Json(nullptr);
    }
    const Json* sw = ctx.cache.get<Json>("sweep_ppm");
    Json cal = sw ? *sw : Json(nullptr);
    if (cal.is_null() && !cand.empty()) {
      std::vector<const Signal*> top = cand;
      std::stable_sort(top.begin(), top.end(), [](const Signal* a, const Signal* b) { return -a->snr_db < -b->snr_db; });
      if (top.size() > 3) top.resize(3);
      dvec centres;
      for (const Signal* s : top) centres.push_back(static_cast<double>(py_round_int(s->fc() / 100e3)) * 100e3);
      auto w = wide_ppm_search(ctx.ch, centres);
      if (w) {
        cal = *w;
        cal["source"] = "this capture: strongest PSS, +-500 kHz search";
      }
    }
    ctx.cache.set<Json>("ppm", cal);
    return cal;
  }

  // python capture_signals: continuous carriers >= 6 dB (energy) are searched as always; bursty or weaker energy
  // (>= kCandSnrDb) too, widest first, skipping rasters already searched, and there only SSS-resolved cells count.
  std::vector<Signal> capture_signals(DecodeContext& ctx) const override {
    std::vector<const Signal*> inb, base, extra;
    for (const Signal& s : ctx.det->signals) {
      if (!searchable(s, ctx.cap) || !(s.snr_db >= kCandSnrDb) || !(s.bw() >= 1.0e6) ||
          !in_lte_band(bands::band_keys(s.f0, s.f1)))
        continue;
      inb.push_back(&s);
      bool cont = false;
      for (const Box& b : s.bursts) cont = cont || b.kind == "continuous";
      (s.snr_db >= 6 && cont ? base : extra).push_back(&s);
    }
    // weak regions (python _weak): pseudo energy signals inside LTE bands, below the energy detector
    std::vector<Signal> weak;
    for (const WeakRegion& r : weak_regions(*ctx.det, ctx.det->usable_hz.first, ctx.det->usable_hz.second)) {
      if (!in_lte_band(bands::band_keys(r.f0, r.f1))) continue;
      Signal w;
      w.f0 = r.f0;
      w.f1 = r.f1;
      w.snr_db = 10 * std::log10(std::max(std::pow(10.0, r.excess_db / 10) - 1, 1e-3));
      Box bx;
      bx.t0 = 0.0;
      bx.t1 = ctx.cap.duration();
      bx.f0 = r.f0;
      bx.f1 = r.f1;
      bx.kind = "continuous";
      w.bursts.push_back(bx);
      weak.push_back(std::move(w));
    }
    // python: weak energy (0 dB <= SNR < kCandSnrDb, strongest first), searched before the mean-power regions
    std::vector<const Signal*> wen;
    for (const Signal& s : ctx.det->signals)
      if (searchable(s, ctx.cap) && s.bw() >= 1.0e6 && s.snr_db >= kWeakEnergyMinDb && s.snr_db < kCandSnrDb &&
          in_lte_band(bands::band_keys(s.f0, s.f1)))
        wen.push_back(&s);
    std::stable_sort(wen.begin(), wen.end(), [](const Signal* a, const Signal* b) { return -a->snr_db < -b->snr_db; });
    if (inb.empty() && weak.empty() && wen.empty()) return {};
    std::stable_sort(extra.begin(), extra.end(), [](const Signal* a, const Signal* b) { return -a->bw() < -b->bw(); });
    const Json cal = ppm_cal(ctx, base.empty() ? inb : base);
    const bool have = truthy(&cal);
    const double ppm = have ? cal["ppm"].get<double>() : 0.0;
    std::vector<Signal> out;
    std::set<std::pair<int64_t, int>> seen;
    std::set<int64_t> done;
    std::vector<std::pair<const Signal*, int>> order;  // 0 base, 1 strict, 2 weak region, 3 weak energy
    for (const Signal* s : base) order.emplace_back(s, 0);
    for (const Signal* s : extra) order.emplace_back(s, 1);
    for (const Signal& s : weak) order.emplace_back(&s, 2);
    for (const Signal* s : wen) order.emplace_back(s, 3);
    int budgets[2] = {kWeakMaxRasters, kWeakEnergyMaxRasters};  // weak regions, weak energy
    std::vector<Signal> narrowed;
    narrowed.reserve(weak.size() + wen.size());
    for (auto [sig, kind] : order) {
      const bool strict = kind != 0;
      std::string trigger;
      if (kind == 2)
        trigger = "trigger: no energy signal; the 34 ms mean power rises >= " + fmt("%g", kWeakExcessDb) +
                  fmt(" dB over the floor across %.2f-%.2f MHz (weak carrier)", (sig->f0 + 0.55e6) / 1e6,
                      (sig->f1 - 0.55e6) / 1e6);
      else if (kind == 3)
        trigger = fmt("trigger: weak energy signal %.2f-%.2f MHz (%.1f dB, below the ", sig->f0 / 1e6, sig->f1 / 1e6,
                      sig->snr_db) +
                  fmt("%g", kCandSnrDb) + " dB candidate gate)";
      if (kind == 2 || kind == 3) {
        // a carrier's PSS sits at the centre of its raised band: a wide region is narrowed around its centre to the
        // rasters left in the budget (python capture_signals)
        int& budget = budgets[kind == 2 ? 0 : 1];
        if (budget <= 0) continue;
        auto n_new = [&](const Signal& s) {
          int n = 0;
          for (double r : raster_grid(s)) n += !done.count(py_round_int(r / 100e3));
          return n;
        };
        int nn = n_new(*sig);
        if (nn > budget) {
          const double h = (budget - 1) / 2.0 * 100e3 + 50e3, fc = sig->fc();
          Signal s2 = *sig;
          s2.f0 = fc - h - 0.55e6;
          s2.f1 = fc + h + 0.55e6;
          narrowed.push_back(std::move(s2));
          sig = &narrowed.back();
          nn = n_new(*sig);
        }
        budget -= nn;
      }
      const std::vector<Cell> cells = search_cells(ctx.ch, *sig, ppm, strict ? &done : nullptr, have, strict);
      if (!strict)
        for (double r : raster_grid(*sig)) done.insert(py_round_int(r / 100e3));
      for (const Cell& c : cells) {
        if (band_of(c.raster_hz) == "?") continue;  // an LTE downlink carrier lies in an LTE band
        const auto key = std::make_pair(py_round_int(c.raster_hz / 100e3), c.nid2);
        if (seen.count(key)) continue;
        seen.insert(key);
        out.push_back(make_signal(ctx, *sig, c, have ? &cal : nullptr, trigger));
      }
    }
    return out;
  }

  // python _band(raster)
  static std::string band_of(double raster) {
    const auto ea = bands::lte_earfcn_dl(raster);
    if (ea) return "B" + std::to_string(ea->first);
    const auto keys = bands::band_keys(raster, raster);
    for (const auto& [k, v] : lte_bands())
      if (std::find(keys.begin(), keys.end(), k) != keys.end()) return v;
    return "?";
  }

  Signal make_signal(DecodeContext& ctx, const Signal& sig, const Cell& c, const Json* cal,
                     const std::string& trigger = "") const {
    std::vector<std::string> steps;
    if (!trigger.empty()) steps.push_back(trigger);
    if (cal) {
      steps.push_back(fmt("carrier hypotheses: 100 kHz EARFCN raster inside %.2f-%.2f MHz, receiver error %+.2f ppm "
                          "applied (",
                          sig.f0 / 1e6, sig.f1 / 1e6, (*cal)["ppm"].get<double>()) +
                      py_str((*cal)["source"]) + ")");
    } else {
      steps.push_back("carrier hypotheses: 100 kHz EARFCN raster (receiver ppm unknown, 0 assumed)");
    }
    steps.push_back(
        "PSS: 3.84 MSps slice, 3 roots, 0 Hz (receiver error known, < 3 kHz residual) or +-5 kHz, normalised "
        "correlation folded on 5 ms; z >= 15");
    steps.push_back(fmt("PSS N_ID2 %d z %.1f over %zu half-frames; CFO refined +-3 kHz", c.nid2, c.pss_z,
                        c.inst.size()));
    steps.push_back(
        "SSS: 168 N_ID1 x {SF0,SF5} at FDD/TDD x normal/extended CP, maximum-ratio combined with the PSS channel "
        "estimate (smoothed over 225 kHz), accumulated over half-frames");
    const double raster = c.raster_hz;
    const auto ea = bands::lte_earfcn_dl(raster);
    const std::string band = band_of(raster);
    const auto bw = bandwidth_from_energy(*ctx.det, c.carrier_hz);
    const double half = (bw ? occ(*bw) : 1.08e6) / 2;
    Json fields = Json::object();
    fields["carrier_hz"] = py_round_int(c.carrier_hz);
    fields["raster_carrier_hz"] = py_round_int(raster);
    fields["earfcn"] = ea ? Json(ea->second) : Json(nullptr);
    fields["band"] = band;
    fields["nid2"] = c.nid2;
    fields["pss_fold_z"] = py_round(c.pss_z, 1);
    fields["n_half_frames"] = c.inst.size();
    fields["pss_isolation"] = py_round(c.pss_isolation, 2);
    fields["receiver_freq_error_hz"] = py_round_int(c.err_hz);
    fields["receiver_freq_error_ppm"] = py_round(c.err_hz / raster * 1e6, 2);
    fields["channel_bandwidth_hz_from_energy"] = bw ? Json(*bw) : Json(nullptr);
    const auto& s = c.sss;
    const bool ok = sss_decisive(s);
    SystemInfo si;
    if (ok) si = system_info(ctx, c);
    std::pair<double, double> span{c.carrier_hz - half, c.carrier_hz + half};
    DecodeResult res;
    if (ok) {
      const int pci = 3 * s->nid1 + c.nid2;
      // subframe 0 among the PSS instances found (none when they all fall on subframe-5 half-frames)
      Json sf0 = nullptr;
      for (const auto& [k, p] : c.inst)
        if ((k + s->parity) % 2 == 0) {
          sf0 = py_round(static_cast<double>(p) / kOfs, 6);
          break;
        }
      fields["pci"] = pci;
      fields["nid1"] = s->nid1;
      fields["duplex"] = s->duplex;
      fields["cyclic_prefix"] = s->cp;
      fields["sss_z"] = py_round(s->z, 1);
      fields["sss_z_runner_up"] = py_round(s->z2, 1);
      fields["subframe0_time_s"] = sf0;
      steps.push_back(fmt("SSS N_ID1 %d (%s, %s CP): z %.1f vs runner-up %.1f -> PCI %d", s->nid1, s->duplex.c_str(),
                          s->cp.c_str(), s->z, s->z2, pci));
      std::string lab = fmt("LTE %s %s downlink PCI %d", band.c_str(), s->duplex.c_str(), pci) +
                        (ea ? fmt(" EARFCN %d", ea->second) : std::string()) +
                        (bw ? fmt(" %g MHz", *bw / 1e6) : std::string());
      std::string ev = fmt("LTE PSS (root %d) every 5 ms z %.1f; SSS N_ID1 %d z %.1f vs %.1f; carrier on EARFCN raster "
                           "within %+.1f kHz",
                           kRoots[c.nid2], c.pss_z, s->nid1, s->z, s->z2, c.err_hz / 1e3);
      std::string status = "partial", reason = "physical cell identity decoded; PBCH (MIB) not decoded in this block",
                  method = "LTE PSS/SSS cell search (this package)";
      if (!si.note.empty() && !si.mib) steps.push_back(si.note);
      if (si.mib) {
        const pbch::Mib& mib = *si.mib;
        const int nrb = mib.dl_bandwidth_n_rb;
        double bw_hz;
        switch (nrb) {
          case 6: bw_hz = 1.4e6; break;
          case 15: bw_hz = 3e6; break;
          case 25: bw_hz = 5e6; break;
          case 50: bw_hz = 10e6; break;
          case 75: bw_hz = 15e6; break;
          case 100: bw_hz = 20e6; break;
          default: throw std::out_of_range("None");  // python KeyError (reserved dl-Bandwidth)
        }
        Json mj = Json::object();
        mj["dl_bandwidth_n_rb"] = nrb;
        mj["dl_bandwidth_hz"] = bw_hz;
        mj["n_tx_ports"] = mib.n_ports;
        mj["phich_duration"] = mib.phich_duration;
        mj["phich_resource"] = mib.phich_resource;
        mj["sfn"] = mib.sfn;
        mj["frames_combined"] = mib.frames_combined;
        fields["mib"] = mj;
        steps.push_back(fmt("PBCH: CRS channel estimate, SFBC combining, descrambling (4 frame offsets), tail-biting "
                            "Viterbi, CRC-16 with the antenna mask -> MIB: %d RB, %d TX ports, SFN %d",
                            nrb, mib.n_ports, mib.sfn));
        const double hm = 15e3 * 12 * nrb / 2 + 7.5e3;
        span = {c.carrier_hz - hm, c.carrier_hz + hm};
        if (!bw || *bw == 0.0) lab += fmt(" %g MHz", bw_hz / 1e6);
        status = "partial";
        reason = "MIB decoded; SIB1 not decoded in this block";
        method = "LTE cell search + PBCH / MIB (this package)";
        const sib1::Sib1Result* r1 = si.r1 ? &*si.r1 : nullptr;
        const std::vector<sib1::Occasion> no_occ;
        const auto& occ = r1 ? r1->occasions : no_occ;
        auto crc_ok = [](const sib1::Occasion& o) {
          return o.f.contains("crc24a_ok") && o.f["crc24a_ok"].get<bool>();
        };
        if (r1 && r1->sib1 && !r1->sib1->empty()) {
          const Json& sib = *r1->sib1;
          const Json plist = jget(sib, "plmn_identity_list");
          const Json p0 = (plist.is_array() && !plist.empty()) ? plist[0] : Json::object();
          const Json mcc = jget(p0, "mcc"), mnc = jget(p0, "mnc");
          const auto op = network::operator_of(mcc, mnc);
          const Json chk = network::checks(sib, band);
          fields["mcc"] = mcc;
          fields["mnc"] = mnc;
          fields["operator"] = op ? Json(*op) : Json(nullptr);
          Json plmns = Json::array();
          if (plist.is_array())
            for (const auto& q : plist) plmns.push_back(py_str(q["mcc"]) + "-" + py_str(q["mnc"]));
          fields["plmns"] = plmns;
          fields["tac"] = jget(sib, "tracking_area_code");
          fields["cell_identity"] = jget(sib, "cell_identity");
          fields["enb_id"] = jget(sib, "enb_id");
          fields["cell_id_in_enb"] = jget(sib, "cell_id_in_enb");
          fields["cell_barred"] = jget(sib, "cell_barred");
          fields["q_rx_lev_min_dbm"] = jget(sib, "q_rx_lev_min_dbm");
          fields["freq_band_indicator"] = jget(sib, "freq_band_indicator");
          fields["tdd_config"] = jget(sib, "tdd_config");
          fields["si_window_length_ms"] = jget(sib, "si_window_length_ms");
          fields["system_info_value_tag"] = jget(sib, "system_info_value_tag");
          Json sched = Json::array();
          const Json sl = jget(sib, "scheduling_info_list");
          if (sl.is_array())
            for (const auto& q : sl) {
              Json e = Json::object();
              e["period_frames"] = q["si_periodicity_rf"];
              e["sibs"] = q["sibs"];
              sched.push_back(e);
            }
          fields["sib_schedule"] = sched;
          const sib1::Occasion* good = nullptr;
          for (const auto& o : occ)
            if (crc_ok(o)) {
              good = &o;
              break;
            }
          fields["sib1_source"] = good ? "single" : "combined";
          fields["network_checks"] = chk;
          std::string st = "SIB1: PCFICH (CFI), PDCCH common search space DCI 1A / 1C with SI-RNTI, PDSCH (QPP turbo, "
                           "8 iterations, CRC-24A)";
          if (good) {
            const Json& gd = good->f;
            const Json dci = jget(gd, "dci");
            const Json fm = jget(dci, "format");
            st += ": CFI " + py_str(gd["cfi"]) + ", DCI " + (fm.is_null() ? std::string() : py_str(fm)) + " TBS " +
                  py_str(gd["tbs"]) + ", RV " + py_str(gd["rv"]);
          } else {
            st += fmt(": %zu transmissions soft-combined", occ.size());
          }
          st += " -> PLMN " + py_str(mcc) + "-" + py_str(mnc) + (op ? " (" + *op + ")" : std::string()) + ", TAC " +
                py_str(jget(sib, "tracking_area_code")) + ", cell identity " + py_str(jget(sib, "cell_identity"));
          steps.push_back(st);
          status = "success";
          reason = "";
          method = "LTE cell search + PBCH / MIB + PDCCH / PDSCH SIB1 (this package, 3GPP TS 36.211 / 212 / 213 / 331)";
          lab += " " + (op ? *op : "PLMN " + py_str(mcc) + "-" + py_str(mnc));
          ev += "; SIB1 CRC-24A valid: PLMN " + py_str(mcc) + "-" + py_str(mnc) + ", TAC " +
                py_str(jget(sib, "tracking_area_code")) + ", cell identity " + py_str(jget(sib, "cell_identity"));
          for (const auto& k : chk)
            if (k["result"] == "anomaly")
              ev += "; NETWORK CHECK " + k["check"].get<std::string>() + ": " + k["detail"].get<std::string>();
        } else {
          std::string why = !si.note.empty() ? si.note : "no SIB1 occasion in the block";
          if (si.note.empty())
            for (const auto& o : occ)
            if (o.f.contains("fail") && !o.f["fail"].get<std::string>().empty()) {
              why = o.f["fail"].get<std::string>();
              break;
            }
          steps.push_back(fmt("SIB1: %zu occasion(s) (subframe 5, even SFN); ", occ.size()) + why);
          reason = "MIB decoded; SIB1: " + why;
        }
      }
      res = result(status, method, steps, fields, reason, lab, status == "success" ? 0.97 : 0.95,
                   std::string("OFDMA 15 kHz SCS (PSS/SSS sync)"), ev, span);
    } else {
      steps.push_back("SSS not decisive" + (s ? fmt(" (best z %.1f vs %.1f)", s->z, s->z2) : std::string()));
      res = result("partial", "LTE PSS/SSS cell search (this package)", steps, fields,
                   "LTE PSS found but SSS ambiguous: N_ID1 not resolved",
                   fmt("LTE %s downlink (PSS N_ID2 %d)", band.c_str(), c.nid2), 0.85, std::string("OFDMA 15 kHz SCS"),
                   fmt("LTE PSS root %d every 5 ms (z %.1f)", kRoots[c.nid2], c.pss_z), span);
    }
    const bool tdd = ok && s->duplex == "TDD";
    std::vector<std::pair<double, double>> bursts;
    if (tdd) {
      for (const Box& b : sig.bursts) bursts.emplace_back(b.t0, b.t1);
    } else {
      bursts.emplace_back(0.0, ctx.cap.duration());
    }
    Signal o = receiver_signal(bursts, span.first, span.second, res, sig.snr_db, name());
    for (Box& b : o.bursts) b.kind = tdd ? "burst" : "continuous";
    o.features["owns_band"] = true;
    if (ok && fields.contains("network_checks") && !fields["network_checks"].empty()) {
      bool anomaly = false;
      for (const auto& k : fields["network_checks"]) anomaly = anomaly || k["result"] == "anomaly";
      if (anomaly) o.flags.push_back("lte_network_anomaly");
    }
    return o;
  }
};

}  // namespace

void register_plugins(PluginList& out) { out.push_back(std::make_unique<LteDecoder>()); }

}  // namespace si::rx::lte
