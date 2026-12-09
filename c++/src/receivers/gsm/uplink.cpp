#include "receivers/gsm/uplink.hpp"

#include <algorithm>
#include <cmath>

#include "core/fft.hpp"
#include "core/npcompat.hpp"

namespace si::rx::gsm::uplink {

const std::array<std::array<uint8_t, 26>, 8> kTsc = {{
    {0, 0, 1, 0, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 1, 1, 1},
    {0, 0, 1, 0, 1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 0, 0, 0, 1, 0, 1, 1, 0, 1, 1, 1},
    {0, 1, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 0, 1, 0, 0, 1, 0, 0, 0, 0, 1, 1, 1, 0},
    {0, 1, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1, 0},
    {0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1},
    {0, 1, 0, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 0},
    {1, 0, 1, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 1},
    {1, 1, 1, 0, 1, 1, 1, 1, 0, 0, 0, 1, 0, 0, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 0, 0},
}};

std::optional<std::tuple<int, double, double>> ul_arfcn(double f_hz) {
  const double f = f_hz / 1e6;
  if (880.1 <= f && f < 890.1) {
    const int n = static_cast<int>(py_round_int((f - 890.0) / 0.2));
    return std::make_tuple(n < 0 ? ((n % 1024) + 1024) % 1024 : 0, 890e6 + 0.2e6 * n, 935e6 + 0.2e6 * n);
  }
  if (890.1 <= f && f <= 914.9) {
    const int n = static_cast<int>(py_round_int((f - 890.0) / 0.2));
    return std::make_tuple(n, 890e6 + 0.2e6 * n, 935e6 + 0.2e6 * n);
  }
  if (1710.1 <= f && f <= 1784.9) {
    const int n = static_cast<int>(py_round_int((f - 1710.2) / 0.2));
    return std::make_tuple(512 + n, 1710.2e6 + 0.2e6 * n, 1805.2e6 + 0.2e6 * n);
  }
  return std::nullopt;
}

cdvec gmsk(const std::vector<uint8_t>& b, int sps, double bt) {
  const size_t nb = b.size();
  std::vector<double> a(nb * static_cast<size_t>(sps));
  for (size_t i = 0; i < nb; ++i) {
    const int d = i == 0 ? b[0] : (b[i] ^ b[i - 1]);
    for (int k = 0; k < sps; ++k) a[i * static_cast<size_t>(sps) + static_cast<size_t>(k)] = 1.0 - 2.0 * d;
  }
  const int ng = 4 * sps + 1;
  const double s = std::sqrt(std::log(2.0)) / (2 * kPi * bt);
  std::vector<double> g(static_cast<size_t>(ng));
  double gs = 0;
  for (int i = 0; i < ng; ++i) {
    const double t = static_cast<double>(i - 2 * sps) / sps;
    g[static_cast<size_t>(i)] = std::exp(-t * t / (2 * s * s));
    gs += g[static_cast<size_t>(i)];
  }
  for (auto& v : g) v /= gs;
  // np.convolve(a, g, "same"): full convolution, centred slice of len(a)
  const int64_t na = static_cast<int64_t>(a.size()), off = (ng - 1) / 2;
  cdvec out(a.size());
  double acc = 0;
  for (int64_t n = 0; n < na; ++n) {
    double v = 0;
    const int64_t m = n + off;   // index into the full convolution
    for (int64_t k = 0; k < ng; ++k) {
      const int64_t j = m - k;
      if (j >= 0 && j < na) v += a[static_cast<size_t>(j)] * g[static_cast<size_t>(k)];
    }
    acc += v;
    const double ph = acc * kPi / 2 / sps;
    out[static_cast<size_t>(n)] = cd(std::cos(ph), std::sin(ph));
  }
  return out;
}

namespace {
// references: bits 1..25 of each TSC (the first differential bit depends on the data bit before it)
const std::vector<cdvec>& refs() {
  static const std::vector<cdvec> r = [] {
    std::vector<cdvec> v;
    for (const auto& t : kTsc) v.push_back(gmsk(std::vector<uint8_t>(t.begin() + 1, t.end())));
    return v;
  }();
  return r;
}
}  // namespace

std::optional<Match> tsc_match(const cfvec& y, double ofs, double t_center_s, double span_s, double cfo_max_hz) {
  const auto& R0 = refs();
  const int64_t L = static_cast<int64_t>(R0[0].size());
  const int64_t c = py_round_int(t_center_s * ofs);
  const int64_t h = py_round_int(span_s * ofs) + L;
  const int64_t i0 = std::max<int64_t>(0, c - h), i1 = std::min<int64_t>(static_cast<int64_t>(y.size()), c + h);
  if (i1 - i0 < 2 * L) return std::nullopt;
  const int64_t n = i1 - i0;
  cdvec seg(static_cast<size_t>(n));
  for (int64_t i = 0; i < n; ++i) seg[static_cast<size_t>(i)] = cd(y[static_cast<size_t>(i0 + i)].real(), y[static_cast<size_t>(i0 + i)].imag());
  size_t nfft = 1;
  while (nfft < static_cast<size_t>(n + L)) nfft <<= 1;
  std::vector<cdvec> R;
  for (const auto& r : R0) {
    cdvec f = fft::fft(r, nfft);
    for (auto& v : f) v = std::conj(v);
    R.push_back(std::move(f));
  }
  const int64_t nv = n - L + 1;
  dvec en(static_cast<size_t>(nv));
  for (int64_t j = 0; j < nv; ++j) {
    double s = 0;
    for (int64_t k = 0; k < L; ++k) s += std::norm(seg[static_cast<size_t>(j + k)]);
    en[static_cast<size_t>(j)] = std::sqrt(s * static_cast<double>(L)) + 1e-20;
  }
  const std::vector<double> grid =
      cfo_max_hz > 0 ? np::arange<double>(-cfo_max_hz, cfo_max_hz + 1.0, kCfoStep) : std::vector<double>{0.0};
  std::array<double, 8> best{};
  std::array<std::pair<int64_t, double>, 8> arg{};
  cdvec z(static_cast<size_t>(n)), P(nfft);
  for (double df : grid) {
    const double ar = -(2.0 * kPi) * df;
    for (int64_t i = 0; i < n; ++i) {
      const double ph = (ar * static_cast<double>(i)) / ofs;
      z[static_cast<size_t>(i)] = seg[static_cast<size_t>(i)] * cd(std::cos(ph), std::sin(ph));
    }
    const cdvec Z = fft::fft(z, nfft);
    for (size_t k = 0; k < 8; ++k) {
      for (size_t i = 0; i < nfft; ++i) P[i] = Z[i] * R[k][i];
      const cdvec cc = fft::ifft(P);
      double v = -1;
      int64_t jb = 0;
      for (int64_t j = 0; j < nv; ++j) {
        const double x = std::abs(cc[static_cast<size_t>(j)]) / en[static_cast<size_t>(j)];
        if (x > v) v = x, jb = j;
      }
      if (v > best[k]) best[k] = v, arg[k] = {jb, df};
    }
  }
  size_t k = 0;
  for (size_t i = 1; i < 8; ++i)
    if (best[i] > best[k]) k = i;
  Match m;
  m.tsc = static_cast<int>(k);
  m.corr = best[k];
  m.runner_up = 0;
  for (size_t i = 0; i < 8; ++i)
    if (i != k) m.runner_up = std::max(m.runner_up, best[i]);
  m.t_s = (static_cast<double>(i0 + arg[k].first) + static_cast<double>(L) / 2) / ofs;
  m.cfo_hz = arg[k].second;
  return m;
}

}  // namespace si::rx::gsm::uplink
