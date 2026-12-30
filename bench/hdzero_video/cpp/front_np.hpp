// numpy-exact numeric primitives for the HDZero front end (internal header).
//
// Measured on this machine's numpy 2.2.6 (arm64 wheel, NEON) and scipy 1.13.1:
//  * complex multiply a*b (complex64 and complex128): re = fma(ar, br, -(ai*bi)), im = fma(ar, bi, ai*br).
//    numpy's temporary elision turns `x * f(y)` (right operand a temporary of >= 256 KiB, same shape and dtype)
//    into `tmp *= x`, i.e. cmul(tmp, x): only the imaginary part's rounding changes.
//  * complex divide: Smith's algorithm with fused multiply-adds (cdiv below). Dividing by a real number d
//    (promoted to d+0j) gives exactly a * (1/d); array means are sum * (1/n).
//  * abs(complex): larger * sqrt(fma(r, r, 1)), r = smaller/larger (numpy's SIMD loop), not hypot.
//  * exp(i*t) == (cos t, sin t) of the system libm; arctan2 == atan2.
//  * add.reduce along a contiguous axis: pairwise sum (8 accumulators, blocks of 128); along axis 0 of a 2-D
//    array: sequential per column. cumsum: sequential.
//  * np.interp: slope = (fp[j+1]-fp[j])/(xp[j+1]-xp[j]); y = fma(slope, x - xp[j], fp[j]).
//  * np.fft.fft of complex64 is computed in double and rounded to complex64.
#pragma once
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <complex>
#include <cstdint>
#include <vector>

namespace hdz { namespace detail {

using cf = std::complex<float>;
using cd = std::complex<double>;

constexpr size_t kElideBytes = 256 * 1024;   // NPY_MIN_ELIDE_BYTES

template <class T>
static inline std::complex<T> cmul(std::complex<T> a, std::complex<T> b) {
  const T ar = a.real(), ai = a.imag(), br = b.real(), bi = b.imag();
  const T t = ai * bi, u = ai * br;
  return {std::fma(ar, br, -t), std::fma(ar, bi, u)};
}
template <class T>
static inline std::complex<T> cdiv(std::complex<T> a, std::complex<T> b) {
  // branch-free form of numpy's two Smith branches (the branch is data dependent and mispredicts)
  const T ar = a.real(), ai = a.imag(), br = b.real(), bi = b.imag();
  const bool b1 = std::fabs(br) >= std::fabs(bi);
  const T n = b1 ? bi : br, d = b1 ? br : bi;
  const T rat = n / d, scl = T(1) / std::fma(n, rat, d);
  // b1: re = fma(ai, rat, ar), im = fma(-ar, rat, ai);  b2: re = fma(ar, rat, ai), im = fma(ai, rat, -ar)
  const T p = b1 ? ai : ar, q = b1 ? ar : ai;
  const T u = b1 ? -ar : ai, w = b1 ? ai : -ar;
  return {std::fma(p, rat, q) * scl, std::fma(u, rat, w) * scl};
}
// a / b with b fixed: the b-only terms of cdiv precomputed (bit-identical to cdiv)
struct DivBy {
  bool rbranch;
  double rat, scl;
  explicit DivBy(cd b) {
    const double br = b.real(), bi = b.imag();
    rbranch = std::fabs(br) >= std::fabs(bi);
    if (rbranch) { rat = bi / br; scl = 1.0 / std::fma(bi, rat, br); }
    else { rat = br / bi; scl = 1.0 / std::fma(br, rat, bi); }
  }
  inline cd operator()(cd a) const {
    const double ar = a.real(), ai = a.imag();
    if (rbranch) return {std::fma(ai, rat, ar) * scl, std::fma(-ar, rat, ai) * scl};
    return {std::fma(ar, rat, ai) * scl, std::fma(ai, rat, -ar) * scl};
  }
};
// complex / real (numpy promotes the real to complex): a * (1/d)
static inline cd cdivr(cd a, double d) {
  const double s = 1.0 / d;
  return {a.real() * s, a.imag() * s};
}
static inline double npabs(cd z) {
  const double re = std::fabs(z.real()), im = std::fabs(z.imag());
  const double L = std::fmax(re, im), S = std::fmin(re, im);
  if (L == 0) return 0.0;
  const double r = S / L;
  return std::sqrt(std::fma(r, r, 1.0)) * L;
}
static inline double npangle(cd z) { return std::atan2(z.imag(), z.real()); }
static inline cd conj(cd z) { return {z.real(), -z.imag()}; }

// stage timer: HDZ_PROF=1 prints per-stage milliseconds to stderr
struct Prof {
  bool on;
  std::chrono::steady_clock::time_point t;
  Prof() : on(std::getenv("HDZ_PROF") != nullptr), t(std::chrono::steady_clock::now()) {}
  void lap(const char* what) {
    if (!on) return;
    const auto n = std::chrono::steady_clock::now();
    std::fprintf(stderr, "  %-16s %7.2f ms\n", what, std::chrono::duration<double, std::milli>(n - t).count());
    t = n;
  }
};

// numpy pairwise sum of n values get(i) (real).
template <class F>
static double pw_sum(F&& get, long off, long n) {
  if (n < 8) {
    double r = -0.0;
    for (long i = 0; i < n; i++) r += get(off + i);
    return r;
  }
  if (n <= 128) {
    double r[8];
    for (int k = 0; k < 8; k++) r[k] = get(off + k);
    long i;
    for (i = 8; i < n - (n % 8); i += 8)
      for (int k = 0; k < 8; k++) r[k] += get(off + i + k);
    double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; i++) res += get(off + i);
    return res;
  }
  long n2 = n / 2;
  n2 -= n2 % 8;
  return pw_sum(get, off, n2) + pw_sum(get, off + n2, n - n2);
}
template <class F>
static inline double pw_sum(F&& get, long n) { return 0.0 + pw_sum(get, 0, n); }

// numpy pairwise sum of m complex values get(i); numpy counts n = 2m scalars.
template <class F>
static cd pw_csum_(F&& get, long off, long n) {
  if (n < 8) {
    double rr = -0.0, ri = -0.0;
    for (long i = 0; i < n; i += 2) {
      const cd v = get(off + i / 2);
      rr += v.real();
      ri += v.imag();
    }
    return {rr, ri};
  }
  if (n <= 128) {
    double r[8];
    for (int k = 0; k < 4; k++) {
      const cd v = get(off + k);
      r[2 * k] = v.real();
      r[2 * k + 1] = v.imag();
    }
    long i;
    for (i = 8; i < n - (n % 8); i += 8)
      for (int k = 0; k < 4; k++) {
        const cd v = get(off + i / 2 + k);
        r[2 * k] += v.real();
        r[2 * k + 1] += v.imag();
      }
    double rr = (r[0] + r[2]) + (r[4] + r[6]);
    double ri = (r[1] + r[3]) + (r[5] + r[7]);
    for (; i < n; i += 2) {
      const cd v = get(off + i / 2);
      rr += v.real();
      ri += v.imag();
    }
    return {rr, ri};
  }
  long n2 = n / 2;
  n2 -= n2 % 8;
  const cd a = pw_csum_(get, off, n2), b = pw_csum_(get, off + n2 / 2, n - n2);
  return {a.real() + b.real(), a.imag() + b.imag()};
}
template <class F>
static inline cd pw_csum(F&& get, long m) {
  const cd s = pw_csum_(get, 0, 2 * m);
  return {0.0 + s.real(), 0.0 + s.imag()};
}

// np.interp at integer points 0..nx-1 (xp increasing integers).
static inline void interp_int(int nx, const int* xp, const double* fp, int nxp, double* out) {
  int j = 0;
  for (int x = 0; x < nx; x++) {
    if (x < xp[0]) { out[x] = fp[0]; continue; }
    if (x >= xp[nxp - 1]) { out[x] = fp[nxp - 1]; continue; }
    while (!(xp[j] <= x && x < xp[j + 1])) j++;
    if (xp[j] == x) { out[x] = fp[j]; continue; }
    const double slope = (fp[j + 1] - fp[j]) / (double)(xp[j + 1] - xp[j]);
    out[x] = std::fma(slope, (double)x - (double)xp[j], fp[j]);
  }
}
// np.interp at one point x (double) over increasing integer xp.
static inline double interp1(double x, const int* xp, const double* fp, int nxp) {
  if (x < xp[0]) return fp[0];
  if (x >= xp[nxp - 1]) return fp[nxp - 1];
  int lo = 0, hi = nxp - 1;               // xp[lo] <= x < xp[hi]
  while (hi - lo > 1) {
    const int m = (lo + hi) / 2;
    if (xp[m] <= x) lo = m; else hi = m;
  }
  if ((double)xp[lo] == x) return fp[lo];
  const double slope = (fp[lo + 1] - fp[lo]) / (double)(xp[lo + 1] - xp[lo]);
  return std::fma(slope, x - (double)xp[lo], fp[lo]);
}

// e^{i a K} for the exact real product a*K (K integer): libm (cos, sin) of fl(a*K), corrected by the exactly known
// rounding error d = a*K - fl(a*K) (one fma): e^{i(t+d)} = e^{it} (1 + i d), |d| <= ulp/2.
static inline cd exp_iak(double a, double K) {
  const double t = a * K;
  const double d = std::fma(a, K, -t);
  const double c = std::cos(t), s = std::sin(t);
  return {std::fma(-s, d, c), std::fma(c, d, s)};
}

// e^{i a k} for integers k in [kmin, kmin + count): two libm-built tables (64-step blocks x 64 offsets), one
// complex multiply per value; accurate to ~2 ulp. at(k, t) returns e^{i t} for t = any double close to a*k (the
// value Python actually exponentiates, e.g. fl(a*k)): e^{i a k} (1 + i (t - a k)), t - a k from one fma when
// t = fl(a*k), else passed in as `d`.
struct Ramp {
  double a = 0;
  long kmin = 0;
  std::vector<cd> B, S;
  // fast: the 64 offsets by repeated multiplication (error grows to ~1e-14; for complex128 consumers only)
  Ramp(double a_, long kmin_, long count, bool fast = false) : a(a_), kmin(kmin_) {
    S.resize(64);
    if (fast) {
      S[0] = cd(1.0, 0.0);
      S[1] = exp_iak(a, 1.0);
      for (int i = 2; i < 64; i++) S[i] = cmul(S[i - 1], S[1]);
    } else {
      for (int i = 0; i < 64; i++) S[i] = exp_iak(a, (double)i);
    }
    const long nb = (count + 63) / 64 + 1;
    B.resize((size_t)nb);
    for (long m = 0; m < nb; m++) B[(size_t)m] = exp_iak(a, (double)(kmin + 64 * m));
  }
  inline cd base(long k) const {               // e^{i a k}
    const long u = k - kmin;
    return cmul(B[(size_t)(u >> 6)], S[(size_t)(u & 63)]);
  }
  // e^{i fl(a*k)} (what numpy computes for exp(1j * (a * k)))
  inline cd fl(long k) const {
    const double K = (double)k;
    const double t = a * K;
    const double d = -std::fma(a, K, -t);     // t - a*k, exact
    const cd P = base(k);
    return {std::fma(-P.imag(), d, P.real()), std::fma(P.real(), d, P.imag())};
  }
  // out[i] = e^{i fl(a*k)}, k = k0 + i, i < count (k0 >= kmin): loops over 64-blocks so the compiler vectorizes
  void fill_fl(long k0, long count, cd* out) const {
    long i = 0;
    while (i < count) {
      const long k = k0 + i;
      const long u = k - kmin;
      const long m = u >> 6, s0 = u & 63;
      const long len = std::min<long>(64 - s0, count - i);
      const double br = B[(size_t)m].real(), bi = B[(size_t)m].imag();
      const cd* Sp = S.data() + s0;
      cd* o = out + i;
      for (long j = 0; j < len; j++) {
        const double sr = Sp[j].real(), si = Sp[j].imag();
        const double pr = std::fma(br, sr, -(bi * si)), pi = std::fma(br, si, bi * sr);
        const double K = (double)(k + j);
        const double t = a * K;
        const double d = -std::fma(a, K, -t);
        o[j] = cd(std::fma(-pi, d, pr), std::fma(pr, d, pi));
      }
      i += len;
    }
  }
  // e^{i t} for t close to a*k: d = t - a*k computed by the caller (exactly or to ~1e-30)
  static inline cd corr(cd P, double d) {
    return {std::fma(-P.imag(), d, P.real()), std::fma(P.real(), d, P.imag())};
  }
};

}}  // namespace hdz::detail
