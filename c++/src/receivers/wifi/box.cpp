// Box mode (python receivers/wifi/box.py); see box.hpp.
#include "receivers/wifi/box.hpp"

#include <algorithm>
#include <cmath>

#include "core/npcompat.hpp"
#include "receivers/wifi/pyutil.hpp"

namespace si::rx::wifi::box {

namespace {
// python ofdm_rx.OFFGRID_REF_LAGS_S / OFFGRID_RATIO / OFFGRID_MIN_CORR (the block flow's off-grid trigger)
constexpr double kRefLagsS[] = {2.1e-6, 2.3e-6, 2.5e-6, 2.7e-6, 3.7e-6, 3.9e-6, 4.1e-6, 4.3e-6};
constexpr double kOffgridRatio = 4.0, kOffgridMinCorr = 0.02;

ofdm::Packet& unpad(ofdm::Packet& p, int64_t n, int64_t n_box, double fs) {
  p.start_sample = std::min(std::max<int64_t>(p.start_sample - n, 0), n_box);
  p.end_sample = std::min(std::max<int64_t>(p.end_sample - n, 0), n_box);
  p.start_us = py_round(static_cast<double>(p.start_sample) / fs * 1e6, 3);
  p.end_us = py_round(p.start_us + p.duration_us, 3);
  return p;
}
}  // namespace

std::vector<ofdm::Channel> box_ofdm_channels(double fc, double fs, double lo, double hi) {
  std::vector<ofdm::Channel> out;
  if (hi - lo < kMinStandardSpanHz) return out;
  // the box's passband about fc: subcarriers outside it are erased (ofdm_rx keeps |f| <= usable_half - 0.4 MHz)
  const double half = (hi - lo) / 2 + kUsableMarginHz;
  for (auto c : ofdm::channel_plan(fc, fs, fs)) {
    const double f = c.freq_hz;
    const double ov = std::min(hi, f + 8.3e6) - std::max(lo, f - 8.3e6);
    if (ov >= kMinOverlap * 16.6e6) {
      c.usable_half_hz = std::min(c.usable_half_hz, half);
      c.partial = true;
      out.push_back(c);
    }
  }
  return out;
}

std::vector<ofdm::Channel> box_offgrid_channels(const cfvec& y, double fs, double fc, double lo, double hi,
                                                int64_t n_pad, const std::vector<double>& tried) {
  if (hi - lo < kMinStandardSpanHz) return {};
  const int64_t n = static_cast<int64_t>(y.size()) - 2 * n_pad;
  const int64_t L = py_round_int(3.2e-6 * fs);
  std::vector<int64_t> refs;
  for (double t : kRefLagsS) refs.push_back(py_round_int(t * fs));
  int64_t mx = L + 1;
  for (int64_t r : refs) mx = std::max(mx, r);
  if (n <= mx + 16) return {};
  const cf* x = y.data() + n_pad;
  double e = 0;
  for (int64_t i = 0; i < n; ++i) e += std::norm(cd(x[i].real(), x[i].imag()));
  e += 1e-30;
  auto r = [&](int64_t lag) {
    cd acc(0, 0);
    for (int64_t i = 0; i + lag < n; ++i)
      acc += std::conj(cd(x[i].real(), x[i].imag())) * cd(x[i + lag].real(), x[i + lag].imag());
    return std::abs(acc) / e;
  };
  const double pk = std::max({r(L - 1), r(L), r(L + 1)});
  dvec ref;
  for (int64_t lag : refs) ref.push_back(r(lag));
  const double rm = np::median(ref.data(), ref.size());
  if (!(pk >= kOffgridMinCorr && pk >= kOffgridRatio * rm)) return {};
  const double half = (hi - lo) / 2 + kUsableMarginHz;
  std::vector<ofdm::Channel> out;
  for (auto c : ofdm::scan_plan(fc, fs, fs)) {
    const double f = c.freq_hz;
    if (std::any_of(tried.begin(), tried.end(), [&](double t) { return std::fabs(f - t) < 0.5e6; })) continue;
    if (std::min(hi, f + 8.3e6) - std::max(lo, f - 8.3e6) >= kMinOverlap * 16.6e6) {
      c.usable_half_hz = std::min(c.usable_half_hz, half);
      c.partial = true;
      out.push_back(c);
    }
  }
  const double mid = (lo + hi) / 2;  // nearest the box centre first
  std::stable_sort(out.begin(), out.end(), [&](const ofdm::Channel& a, const ofdm::Channel& b) {
    return std::fabs(a.freq_hz - mid) < std::fabs(b.freq_hz - mid);
  });
  return out;
}

OfdmBox box_ofdm(const cfvec& y, double fs, double fc, double lo, double hi, int64_t n_pad) {
  OfdmBox out;
  const int64_t n_box = static_cast<int64_t>(y.size()) - 2 * n_pad;
  ofdm::DetectorConfig cfg;
  cfg.gate_power = false;
  const auto ch = box_ofdm_channels(fc, fs, lo, hi);
  if (!ch.empty()) {
    ofdm::WifiDetector det(fs, fc, cfg, ch);
    out.packets = det.run(y, 0, nullptr, n_pad + n_box);
    out.n_rejects += det.n_rejects();
  }
  if (out.packets.empty()) {
    // the block flow's off-grid search, nearest centre first, stopping at the first that decodes (a PPDU decodes on
    // the centres within the STF CFO range of its own, +-625 kHz, and the block flow keeps one of them)
    std::vector<double> tried;
    for (const auto& c : ch) tried.push_back(c.freq_hz);
    for (const auto& c : box_offgrid_channels(y, fs, fc, lo, hi, n_pad, tried)) {
      ofdm::WifiDetector d2(fs, fc, cfg, std::vector<ofdm::Channel>{c});
      out.packets = d2.run(y, 0, nullptr, n_pad + n_box);
      out.n_rejects += d2.n_rejects();
      if (!out.packets.empty()) break;
    }
  }
  for (auto& p : out.packets) unpad(p, n_pad, n_box, fs);
  return out;
}

std::vector<scaled::Link> box_scaled(const cfvec& y, double fs, double fc, double lo, double hi, int64_t n_pad) {
  if (fs < 4e6 || hi <= lo) return {};
  const int64_t n_box = static_cast<int64_t>(y.size()) - 2 * n_pad;
  scaled::ScanOpts o;
  o.gate_power = false;
  o.valid_end = n_pad + n_box;
  o.half_hz = (hi - lo) / 2;
  o.box = true;
  auto links = scaled::scan_bands(y, fs, fc, {scaled::box_band(y.size(), fs, lo, hi)}, o);
  for (auto& ln : links)
    for (auto& p : ln.packets) unpad(p, n_pad, n_box, fs);
  return links;
}

std::vector<std::pair<int, double>> box_dsss_channels(double lo, double hi,
                                                      const std::vector<std::pair<int, double>>& table) {
  std::vector<std::pair<int, double>> out;
  for (const auto& [c, f] : table)
    if (lo <= f && f <= hi) out.push_back({c, f});
  return out;
}

}  // namespace si::rx::wifi::box
