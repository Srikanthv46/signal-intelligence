// Hopping links of any modulation from their energy bursts (python: receivers/digital_vtx/hoptrain.py), step by
// step with numpy's arithmetic: PSD in float64 (complex64 x float64 window), the band-limited envelope in float64
// too (the floor is below float32 FFT rounding), sequential cumsum, half-even rounding.
#include "receivers/digital_vtx/hoptrain.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <tuple>

#include "core/fft.hpp"
#include "core/npcompat.hpp"
#include "core/signal.hpp"

namespace si::rx::digital_vtx::hoptrain {
namespace {

constexpr double HOP_BW_MHZ[2] = {0.8, 12.0};
constexpr double HOP_ON_MS[2] = {0.1, 4.0};
constexpr double WIDTH_TOL = 0.15, ON_TOL = 0.2;
constexpr size_t MIN_BURSTS = 4;
constexpr double LATTICE_FIT = 0.7, LATTICE_TOL_S = 30e-6, EDGE_S = 50e-6;
constexpr double REFINE_PAD_S = 0.2e-3;
constexpr size_t REFINE_NFFT = 1024;
constexpr double REFINE_SMOOTH_S = 10e-6, REFINE_SNR = 4.0, REFINE_MIN_S = 50e-6;
constexpr double GATE_BW_MHZ[2] = {0.6, 16.0}, GATE_ON_MS[2] = {0.08, 5.0}, GATE_TOL = 0.4;
constexpr size_t MAX_REFINE = 120;

using Run = std::pair<size_t, size_t>;

// python _runs(mask, close)
template <class P>
std::vector<Run> runs(size_t n, P above, size_t close = 0) {
  std::vector<Run> out;
  bool open = false;
  size_t a = 0, last = 0;
  for (size_t i = 0; i < n; ++i) {
    if (!above(i)) continue;
    if (open && i - last > close + 1) {
      out.emplace_back(a, last + 1);
      open = false;
    }
    if (!open) {
      a = i;
      open = true;
    }
    last = i;
  }
  if (open) out.emplace_back(a, last + 1);
  return out;
}

const Run& longest(const std::vector<Run>& r) {  // python max(key=length): the first longest
  size_t k = 0;
  for (size_t i = 1; i < r.size(); ++i)
    if (r[i].second - r[i].first > r[k].second - r[k].first) k = i;
  return r[k];
}

// python _psd(seg, fs, fc) -> (psd, freqs)
dvec psd_of(const cf* seg, size_t len) {
  const size_t m = len / REFINE_NFFT;
  static const dvec win = np::hanning(REFINE_NFFT);
  dvec acc(REFINE_NFFT, 0.0);
  cdvec blk(REFINE_NFFT);
  for (size_t r = 0; r < m; ++r) {
    for (size_t k = 0; k < REFINE_NFFT; ++k) {
      const cf v = seg[r * REFINE_NFFT + k];
      blk[k] = cd(static_cast<double>(v.real()) * win[k], static_cast<double>(v.imag()) * win[k]);
    }
    const cdvec F = fft::fft(blk);
    for (size_t k = 0; k < REFINE_NFFT; ++k) acc[k] += np::cabs2(F[k]);
  }
  for (double& v : acc) v /= static_cast<double>(m);
  const dvec sh = fft::fftshift(acc);
  dvec out(REFINE_NFFT);
  const double k3 = 1.0 / 3.0;
  for (size_t i = 0; i < REFINE_NFFT; ++i)  // np.convolve(psd, ones(3)/3, "same")
    out[i] = (i > 0 ? sh[i - 1] * k3 : 0.0) + sh[i] * k3 + (i + 1 < REFINE_NFFT ? sh[i + 1] * k3 : 0.0);
  return out;
}

dvec freqs_of(double fs, double fc) {
  dvec f(REFINE_NFFT);
  for (size_t i = 0; i < REFINE_NFFT; ++i)
    f[i] = fc + (static_cast<double>(i) - static_cast<double>(REFINE_NFFT / 2)) * (fs / REFINE_NFFT);
  return f;
}

// python _edges(psd, freqs, lo, hi, floor)
std::optional<std::pair<double, double>> edges(const dvec& psd, const dvec& freqs, double lo, double hi,
                                               double floor) {
  const double df = freqs[1] - freqs[0];
  std::vector<size_t> sel;
  for (size_t i = 0; i < freqs.size(); ++i)
    if (freqs[i] >= lo && freqs[i] <= hi) sel.push_back(i);
  if (sel.size() < 3) return std::nullopt;
  size_t k = sel[0];
  for (size_t i : sel)
    if (psd[i] > psd[k]) k = i;
  auto above = [&](size_t i) { return psd[i] > REFINE_SNR * floor; };
  if (!above(k)) return std::nullopt;
  size_t a = k, b = k + 1;
  while (a > sel.front() && above(a - 1)) --a;
  while (b <= sel.back() && above(b)) ++b;
  const double level = np::median(psd.data() + a, b - a);
  const double thr = floor + 0.5 * (level - floor);
  const Run r = longest(runs(b - a, [&](size_t i) { return psd[a + i] > thr; }));
  return std::make_pair(freqs[a + r.first] - df / 2, freqs[a + r.second - 1] + df / 2);
}

bool overlap_half(const HBox& r, const HBox& q) {
  return std::min(r.t1, q.t1) - std::max(r.t0, q.t0) > 0.5 * std::min(r.t1 - r.t0, q.t1 - q.t0) &&
         std::min(r.f1, q.f1) - std::max(r.f0, q.f0) > 0.5 * std::min(r.f1 - r.f0, q.f1 - q.f0);
}

}  // namespace

bool HBox::operator<(const HBox& o) const {
  return std::tie(t0, t1, f0, f1, snr) < std::tie(o.t0, o.t1, o.f0, o.f1, o.snr);
}

std::pair<std::optional<double>, double> period(const dvec& starts) {
  dvec d;
  for (size_t i = 1; i < starts.size(); ++i)
    if (starts[i] - starts[i - 1] > 0) d.push_back(starts[i] - starts[i - 1]);
  if (d.size() < 3) return {std::nullopt, 0.0};
  std::set<double> cands;
  for (double v : d) cands.insert(np::round(v, 6));
  double best = 0.0;
  for (double c : cands) {
    double num = 0, den = 0;
    size_t nok = 0;
    for (double v : d) {
      const double n = std::nearbyint(v / c);
      if (n >= 1 && std::fabs(v - n * c) <= std::max(LATTICE_TOL_S, 0.01 * c)) {
        ++nok;
        num += v * n;
        den += n * n;
      }
    }
    const double fit = static_cast<double>(nok) / static_cast<double>(d.size());
    if (fit >= LATTICE_FIT) return {num / den, fit};
    if (fit > best) best = fit;
  }
  return {std::nullopt, best};
}

std::vector<HBox> gate(const std::vector<HBox>& boxes) {
  std::vector<HBox> c, keep;
  for (const auto& b : boxes) {
    const double w = (b.f1 - b.f0) / 1e6, t = (b.t1 - b.t0) * 1e3;
    if (GATE_BW_MHZ[0] <= w && w <= GATE_BW_MHZ[1] && GATE_ON_MS[0] <= t && t <= GATE_ON_MS[1]) c.push_back(b);
  }
  for (const auto& b : c) {
    const double w = b.f1 - b.f0, t = b.t1 - b.t0;
    size_t np_ = 0;
    bool other = false;
    for (const auto& q : c)
      if (std::fabs((q.f1 - q.f0) - w) <= GATE_TOL * w && std::fabs((q.t1 - q.t0) - t) <= GATE_TOL * t) {
        ++np_;
        other = other || std::fabs((q.f0 + q.f1) - (b.f0 + b.f1)) / 2 > 0.5 * w;
      }
    if (np_ >= MIN_BURSTS && other) keep.push_back(b);
  }
  std::stable_sort(keep.begin(), keep.end(), [](const HBox& x, const HBox& y) { return -x.snr < -y.snr; });
  if (keep.size() > MAX_REFINE) keep.resize(MAX_REFINE);
  return keep;
}

std::vector<HBox> refine(const cfvec& iq, double fs, double fc, const HBox& box) {
  const auto n = static_cast<int64_t>(iq.size());
  const int64_t a = std::max<int64_t>(0, static_cast<int64_t>((box.t0 - REFINE_PAD_S) * fs));
  const int64_t want = static_cast<int64_t>((box.t1 + REFINE_PAD_S) * fs) - a;
  const int64_t b = std::min<int64_t>(n, a + static_cast<int64_t>(sig::next_fast_len(static_cast<size_t>(want), false)));
  const int64_t i0 = static_cast<int64_t>(box.t0 * fs) - a, i1 = static_cast<int64_t>(box.t1 * fs) - a;
  if (i1 - i0 < static_cast<int64_t>(REFINE_NFFT)) return {};
  const cfvec seg(iq.begin() + a, iq.begin() + b);
  const size_t L = seg.size();
  const dvec psd = psd_of(seg.data() + i0, static_cast<size_t>(i1 - i0));
  const dvec freqs = freqs_of(fs, fc);
  const double floor = np::percentile(psd, 30.0);
  const double pad_f = 0.25 * (box.f1 - box.f0);
  std::vector<std::pair<double, double>> comps;
  for (const Run& r : runs(REFINE_NFFT, [&](size_t i) { return psd[i] > REFINE_SNR * floor; }, 1))
    if (r.second - r.first >= 3 && freqs[r.second - 1] >= box.f0 - pad_f && freqs[r.first] <= box.f1 + pad_f)
      comps.emplace_back(freqs[r.first], freqs[r.second - 1]);
  cdvec segd(L);  // the envelope in float64: the floor sits ~40 dB under the burst, below float32 FFT rounding
  for (size_t k = 0; k < L; ++k) segd[k] = cd(seg[k].real(), seg[k].imag());
  const cdvec X = fft::fft(segd);
  const dvec fx0 = fft::fftfreq(L, 1 / fs);
  std::vector<HBox> out;
  for (const auto& [lo, hi] : comps) {
    auto e = edges(psd, freqs, lo, hi, floor);
    if (!e) continue;
    cdvec Y(L, cd(0, 0));
    for (size_t k = 0; k < L; ++k) {
      const double f = fc + fx0[k];
      if (f >= e->first && f <= e->second) Y[k] = X[k];
    }
    const cdvec y = fft::ifft(Y);
    dvec c(L + 1, 0.0);
    for (size_t k = 0; k < L; ++k) c[k + 1] = c[k] + np::cabs2(y[k]);
    const auto w = static_cast<size_t>(
        std::max<int64_t>(1, static_cast<int64_t>(std::max(REFINE_SMOOTH_S, 20.0 / (e->second - e->first)) * fs)));
    dvec p(L);
    for (size_t k = 0; k < L; ++k) {
      const size_t hi_i = std::min(k + (w + 1) / 2, L);
      const size_t lo_i = k >= w / 2 ? k - w / 2 : 0;
      p[k] = (c[hi_i] - c[lo_i]) / static_cast<double>(w);
    }
    const double pfloor = std::max(np::percentile(p, 10.0), 1e-30);
    for (const Run& rr : runs(L, [&](size_t i) { return p[i] > REFINE_SNR * pfloor; }, w)) {
      const size_t ra = rr.first, rb = rr.second;
      if (static_cast<double>(rb - ra) < REFINE_MIN_S * fs) continue;
      const double level = np::median(p.data() + ra, rb - ra);
      const double thr = pfloor + 0.5 * (level - pfloor);
      const Run r = longest(runs(rb - ra, [&](size_t i) { return p[ra + i] > thr; }, w));
      const size_t ta = ra + r.first, tb = ra + r.second;
      if (tb - ta >= REFINE_NFFT) {  // width over this burst only
        const dvec sp = psd_of(seg.data() + ta, tb - ta);
        const auto ee = edges(sp, freqs, e->first - pad_f, e->second + pad_f, np::percentile(sp, 30.0));
        if (ee) e = ee;
      }
      out.push_back({static_cast<double>(a + static_cast<int64_t>(ta)) / fs,
                     static_cast<double>(a + static_cast<int64_t>(tb)) / fs, e->first, e->second,
                     10 * std::log10(level / pfloor)});
    }
  }
  return out;
}

std::vector<HBox> refine_all(const cfvec& iq, double fs, double fc, const std::vector<HBox>& boxes) {
  std::vector<HBox> all, out;
  for (const auto& b : boxes)
    for (const auto& r : refine(iq, fs, fc, b)) all.push_back(r);
  std::stable_sort(all.begin(), all.end(), [](const HBox& x, const HBox& y) { return -x.snr < -y.snr; });
  for (const auto& r : all) {
    bool dup = false;
    for (const auto& q : out) dup = dup || overlap_half(r, q);
    if (!dup) out.push_back(r);
  }
  std::sort(out.begin(), out.end());
  return out;
}

std::vector<Train> hop_trains(const std::vector<HBox>& boxes, double duration_s) {
  std::vector<HBox> cand;
  for (const auto& b : boxes) {
    const double w = (b.f1 - b.f0) / 1e6, t = (b.t1 - b.t0) * 1e3;
    if (HOP_BW_MHZ[0] <= w && w <= HOP_BW_MHZ[1] && HOP_ON_MS[0] <= t && t <= HOP_ON_MS[1] && b.t0 > EDGE_S &&
        b.t1 < duration_s - EDGE_S)
      cand.push_back(b);
  }
  std::vector<bool> used(cand.size(), false);
  auto peers = [&](const HBox& s) {
    const double w = s.f1 - s.f0, t = s.t1 - s.t0;
    std::vector<size_t> g;
    for (size_t i = 0; i < cand.size(); ++i)
      if (!used[i] && std::fabs((cand[i].f1 - cand[i].f0) - w) <= WIDTH_TOL * w &&
          std::fabs((cand[i].t1 - cand[i].t0) - t) <= ON_TOL * t)
        g.push_back(i);
    return g;
  };
  std::vector<size_t> order(cand.size());
  std::vector<size_t> npeer(cand.size());
  for (size_t i = 0; i < cand.size(); ++i) {
    order[i] = i;
    npeer[i] = peers(cand[i]).size();
  }
  std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) {
    return std::make_pair(-static_cast<int64_t>(npeer[x]), cand[x].t0) <
           std::make_pair(-static_cast<int64_t>(npeer[y]), cand[y].t0);
  });
  std::vector<Train> out;
  for (size_t i : order) {
    if (used[i]) continue;
    const auto grp = peers(cand[i]);
    if (grp.size() < MIN_BURSTS) continue;
    std::vector<HBox> bs;
    for (size_t j : grp) bs.push_back(cand[j]);
    std::stable_sort(bs.begin(), bs.end(), [](const HBox& x, const HBox& y) { return x.t0 < y.t0; });
    dvec ws, ons, cen, starts;
    for (const auto& b : bs) {
      ws.push_back(b.f1 - b.f0);
      ons.push_back(b.t1 - b.t0);
      cen.push_back((b.f0 + b.f1) / 2);
      starts.push_back(b.t0);
    }
    const double w = np::median(ws);
    std::sort(cen.begin(), cen.end());
    std::vector<dvec> chans;
    for (double c : cen) {
      if (chans.empty() || c - chans.back().back() > 0.5 * w)
        chans.push_back({c});
      else
        chans.back().push_back(c);
    }
    if (chans.size() < 2) continue;
    const auto [T, fit] = period(starts);
    for (size_t j : grp) used[j] = true;
    Train tr;
    tr.bursts = bs;
    tr.bw_mhz = py_round(w / 1e6, 2);
    tr.on_us = py_round(np::median(ons) * 1e6, 1);
    if (T) tr.period_ms = py_round(*T * 1e3, 3);
    tr.lattice_fit = py_round(fit, 2);
    tr.n_channels = static_cast<int>(chans.size());
    for (const auto& c : chans) tr.channels_mhz.push_back(py_round(np::mean(c) / 1e6, 2));
    out.push_back(std::move(tr));
  }
  return out;
}

bool unknown_train_ok(const Train& tr) {
  constexpr size_t kMinHops = 6;          // UNKNOWN_MIN_HOPS
  constexpr int kMinChannels = 3;         // UNKNOWN_MIN_CHANNELS
  constexpr double kMinFit = 0.8;         // UNKNOWN_MIN_FIT
  constexpr double kBtSlot = 625e-6, kBtMaxBw = 1.6, kBtTol = 0.02;
  if (!tr.period_ms || tr.bursts.size() < kMinHops || tr.n_channels < kMinChannels || tr.lattice_fit < kMinFit)
    return false;
  if (tr.bw_mhz <= kBtMaxBw) {            // Bluetooth BR/EDR hops on the 625 us slot lattice
    const double k = *tr.period_ms * 1e-3 / kBtSlot;
    const double r = std::nearbyint(k);   // python round(): half to even, as nearbyint
    if (k >= 0.5 && k <= 6.5 && std::fabs(k - r) <= kBtTol * r) return false;
  }
  return true;
}

}  // namespace si::rx::digital_vtx::hoptrain
