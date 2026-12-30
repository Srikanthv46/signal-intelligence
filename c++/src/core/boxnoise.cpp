// Noise padding for box mode (python core/boxnoise.py); see boxnoise.hpp.
#include "core/boxnoise.hpp"

#include <algorithm>
#include <cmath>

#include "core/fft.hpp"
#include "core/npcompat.hpp"

namespace si::boxnoise {
namespace {

uint64_t splitmix64(uint64_t k, uint64_t seed) {
  uint64_t z = seed + (k + 1) * 0x9E3779B97F4A7C15ULL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

cdvec band_noise(size_t n, double fs, double fc, double lo, double hi, double power, uint64_t seed) {
  const cdvec z = pseudo_normal(n, seed);
  const double a = std::sqrt(power);
  cdvec w(n);
  for (size_t i = 0; i < n; ++i) w[i] = cd(z[i].real() * a, z[i].imag() * a);
  cdvec W = fft::fft(w);
  const dvec f = fft::fftfreq(n, 1.0 / fs);
  for (size_t i = 0; i < n; ++i) {
    const double fi = f[i] + fc;
    if (fi < lo || fi > hi) W[i] = cd(0, 0);
  }
  return fft::ifft(W);
}

}  // namespace

cdvec pseudo_normal(size_t n, uint64_t seed) {
  cdvec out(n);
  const double s = 1.0 / std::sqrt(2.0);
  for (size_t i = 0; i < n; ++i) {
    const double u1 = (static_cast<double>(splitmix64(2 * i, seed) >> 11) + 1.0) * 0x1p-53;
    const double u2 = (static_cast<double>(splitmix64(2 * i + 1, seed) >> 11) + 1.0) * 0x1p-53;
    const double r = std::sqrt(-2.0 * std::log(u1)) * s;
    const double th = 2.0 * kPi * u2;
    out[i] = cd(r * std::cos(th), r * std::sin(th));
  }
  return out;
}

double box_floor(const cfvec& x, double fs, double fc, double lo, double hi) {
  const size_t n = x.size();
  if (n == 0) return 0.0;
  cdvec xd(n);
  for (size_t i = 0; i < n; ++i) xd[i] = cd(x[i].real(), x[i].imag());
  const cdvec X = fft::fft(xd);
  const dvec f = fft::fftfreq(n, 1.0 / fs);
  dvec p;
  for (size_t i = 0; i < n; ++i) {
    const double fi = f[i] + fc;
    if (fi >= lo && fi <= hi) {
      const double a = std::abs(X[i]);
      p.push_back(a * a / static_cast<double>(n));
    }
  }
  if (p.size() < 8) {
    p.clear();
    for (size_t i = 0; i < n; ++i) {
      const double a = std::abs(X[i]);
      p.push_back(a * a / static_cast<double>(n));
    }
  }
  const double m = np::mean(p);
  return std::min(np::percentile(p, 20.0) / kP20Exp, m * std::pow(10.0, -kMinSnrDb / 10));
}

std::pair<cfvec, double> noise_padded(const cfvec& x, double fs, double fc, double lo, double hi, size_t n_pad,
                                      uint64_t seed) {
  const double p = box_floor(x, fs, fc, lo, hi);
  if (n_pad == 0) return {x, p};
  const cdvec a = band_noise(n_pad, fs, fc, lo, hi, p, seed), b = band_noise(n_pad, fs, fc, lo, hi, p, seed + 1);
  cfvec y;
  y.reserve(x.size() + 2 * n_pad);
  for (const auto& v : a) y.push_back(cf(static_cast<float>(v.real()), static_cast<float>(v.imag())));
  y.insert(y.end(), x.begin(), x.end());
  for (const auto& v : b) y.push_back(cf(static_cast<float>(v.real()), static_cast<float>(v.imag())));
  return {std::move(y), p};
}

}  // namespace si::boxnoise
