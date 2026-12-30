// live.to_27msps: mix by exp(-2j*pi*off/fs*n) (complex64), then scipy.signal.resample_poly(y, up, down) with
// up/down = Fraction(27e6/fs).limit_denominator(2048).
//
// scipy 1.13 resample_poly on complex64 input: h = firwin(2*half_len+1, 1/max(up,down), window=('kaiser', 5.0))
// cast to complex64 (float32 taps), h *= up in float32, zero-padded in front by n_pre_pad = down - half_len % down;
// upfirdn runs in complex64: y[o] = sum over input samples m ascending of x[m] * h[t + up*(xi - m)], accumulated
// sequentially in float32 (the Cython loop, one product then one add per tap), xi = o*down // up, t = o*down % up;
// the output keeps y[n_pre_remove : n_pre_remove + ceil(n*up/down)].
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#if defined(__ARM_NEON)
#include <arm_neon.h>
#endif

#include "front.hpp"
#include "front_np.hpp"

namespace hdz {
using namespace detail;

namespace {

// Python fractions.Fraction(x).limit_denominator(maxd) for a finite double x > 0.
void limit_denominator(double x, int64_t maxd, int64_t& num, int64_t& den) {
  int e;
  const double mant = std::frexp(x, &e);                 // x = mant * 2^e, 0.5 <= mant < 1
  __int128 n = (__int128)std::ldexp(mant, 53);           // exact 53-bit integer
  int sh = e - 53;
  __int128 d = 1;
  if (sh >= 0) {
    n <<= sh;
  } else {
    int s = -sh;
    while (s > 0 && (n % 2) == 0) { n /= 2; s--; }
    d = (__int128)1 << s;
  }
  if (d <= maxd) { num = (int64_t)n; den = (int64_t)d; return; }
  const __int128 N0 = n, D0 = d;
  __int128 p0 = 0, q0 = 1, p1 = 1, q1 = 0;
  while (true) {
    const __int128 a = n / d;
    const __int128 q2 = q0 + a * q1;
    if (q2 > maxd) break;
    const __int128 np1 = p0 + a * p1;
    p0 = p1; q0 = q1; p1 = np1; q1 = q2;
    const __int128 nd = n - a * d;
    n = d; d = nd;
  }
  const __int128 k = (maxd - q0) / q1;
  const __int128 bp = p0 + k * p1, bq = q0 + k * q1;    // bound1
  // |p1/q1 - N0/D0| <= |bp/bq - N0/D0|  <=>  |p1*D0 - N0*q1| * bq <= |bp*D0 - N0*bq| * q1
  __int128 e2 = p1 * D0 - N0 * q1; if (e2 < 0) e2 = -e2;
  __int128 e1 = bp * D0 - N0 * bq; if (e1 < 0) e1 = -e1;
  if (e2 * bq <= e1 * q1) { num = (int64_t)p1; den = (int64_t)q1; }
  else { num = (int64_t)bp; den = (int64_t)bq; }
}

double i0_series(double x) {   // modified Bessel I0 (scipy uses cephes; agrees to ~1e-15, below float32 rounding)
  const double q = 0.25 * x * x;
  double t = 1, s = 1;
  for (int k = 1; k < 500; k++) {
    t *= q / ((double)k * k);
    s += t;
    if (t < 1e-17 * s) break;
  }
  return s;
}

// scipy firwin(numtaps, 1/max_rate, window=('kaiser', 5.0)) -> float32, times up (float32).
std::vector<float> design_filter(int up, int down, int& half_len) {
  const int max_rate = std::max(up, down);
  half_len = 10 * max_rate;
  const int M = 2 * half_len + 1;
  const double fc = 1.0 / max_rate;
  const double alpha = 0.5 * (M - 1);
  const double walpha = (M - 1) / 2.0;
  const double i0b = i0_series(5.0);
  std::vector<double> h(M);
  for (int i = 0; i < M; i++) {
    const double m = (double)i - alpha;
    const double x = fc * m;
    const double y = M_PI * (x == 0 ? 1.0e-20 : x);
    const double s = std::sin(y) / y;
    const double r = ((double)i - walpha) / walpha;
    const double w = i0_series(5.0 * std::sqrt(1 - r * r)) / i0b;
    h[i] = ((fc * s) - 0.0) * w;
  }
  const double S = pw_sum([&](long i) { return h[i]; }, M);
  std::vector<float> hf(M);
  for (int i = 0; i < M; i++) hf[i] = (float)(h[i] / S) * (float)up;
  return hf;
}

}  // namespace

std::vector<std::complex<float>> to_27msps(const std::complex<float>* x, size_t n, double fs, double offset_hz) {
  // mix: theta_n = fl(b * n), b = (-2*pi*off)/fs; exp(1j*theta).astype(complex64); x * tmp (elided -> tmp * x)
  Prof prof;
  const double b = (-6.283185307179586 * offset_hz) / fs;
  const bool swap = n * sizeof(cf) >= kElideBytes;
  int64_t up, down;
  limit_denominator(27e6 / fs, 2048, up, down);
  const int64_t g = std::gcd(up, down);
  up /= g; down /= g;
  // mixed samples go straight into the zero-padded planes the filter reads (x[m] at p[m + pad])
  auto mix_into = [&](float* dr, float* di) {
    const Ramp ramp(b, 0, (long)n);
    constexpr long CH = 4096;
    std::vector<cd> e(CH);
    for (size_t i0 = 0; i0 < n; i0 += CH) {
      const long len = (long)std::min<size_t>(CH, n - i0);
      ramp.fill_fl((long)i0, len, e.data());
      for (long j = 0; j < len; j++) {
        const cf ef((float)e[j].real(), (float)e[j].imag());
        const cf y = swap ? cmul(ef, x[i0 + j]) : cmul(x[i0 + j], ef);
        dr[i0 + j] = y.real();
        di[i0 + j] = y.imag();
      }
    }
  };
  if (up == 1 && down == 1) {
    std::vector<float> xr(n), xi(n);
    mix_into(xr.data(), xi.data());
    std::vector<cf> out(n);
    for (size_t i = 0; i < n; i++) out[i] = cf(xr[i], xi[i]);
    return out;
  }
  int half_len;
  std::vector<float> hloc;
  if (up == 225 && down == 512) {        // 61.44 -> 27 MSps: design once (immutable after first use)
    static const std::vector<float> h225 = [] { int hl; return design_filter(225, 512, hl); }();
    half_len = 10 * 512;
    hloc = h225;
  } else {
    hloc = design_filter((int)up, (int)down, half_len);
  }
  const std::vector<float>& h = hloc;
  const int64_t n_in = (int64_t)n;
  int64_t n_out = n_in * up;
  n_out = n_out / down + (n_out % down ? 1 : 0);
  const int64_t n_pre_pad = down - half_len % down;
  const int64_t n_pre_remove = (half_len + n_pre_pad) / down;
  auto out_len = [&](int64_t len_h) { return ((n_in - 1) * up + len_h - 1) / down + 1; };
  int64_t n_post_pad = 0;
  while (out_len((int64_t)h.size() + n_pre_pad + n_post_pad) < n_out + n_pre_remove) n_post_pad++;
  // nonzero taps occupy full-filter indices [n_pre_pad, n_pre_pad + M); per phase t the taps j with
  // t + up*j in that range. Common window j in [0, jhi], ordered by descending j (= ascending input index);
  // missing taps are zero (adding x*0 is exact).
  const int64_t M = (int64_t)h.size();
  const int64_t lo = n_pre_pad, hi = n_pre_pad + M - 1;
  int64_t jhi = 0, jlo = INT64_MAX;
  for (int64_t t = 0; t < up; t++) {
    jhi = std::max(jhi, (hi - t) / up);
    jlo = std::min(jlo, (lo - t + up - 1) / up);
  }
  const int64_t L = jhi - jlo + 1;
  std::vector<float> G((size_t)(up * L), 0.0f);
  for (int64_t t = 0; t < up; t++)
    for (int64_t q = 0; q < L; q++) {
      const int64_t j = jhi - q;
      const int64_t idx = t + up * j;
      if (idx >= lo && idx <= hi) G[(size_t)(t * L + q)] = h[(size_t)(idx - lo)];
    }
  // padded input: x index m maps to xp[m + pad]
  const int64_t pad = jhi + 1;
  const int64_t xi_max = ((n_pre_remove + n_out - 1) * down) / up;
  const int64_t len_p = std::max(n_in, xi_max - jlo + 1) + pad + 1;
  std::vector<float> pr((size_t)len_p, 0.0f), pi((size_t)len_p, 0.0f);
  mix_into(pr.data() + pad, pi.data() + pad);
  prof.lap("mix");
  std::vector<cf> out((size_t)n_out);
  // one output: sequential float32 sum over the taps (as scipy's loop)
  auto one = [&](int64_t o) {
    const int64_t tot = (n_pre_remove + o) * down;
    const int64_t xi_ = tot / up, t = tot % up;
    const float* a = pr.data() + (xi_ - jhi + pad);
    const float* c = pi.data() + (xi_ - jhi + pad);
    const float* g = G.data() + t * L;
    float sr = 0.f, si = 0.f;
    for (int64_t q = 0; q < L; q++) {
      const float u = a[q] * g[q], v = c[q] * g[q];
      sr = sr + u;
      si = si + v;
    }
    out[(size_t)o] = cf(sr, si);
  };
  // super-blocks of 4*up outputs: outputs o + k*up (k = 0..3) share the phase and taps, their inputs are
  // `down` apart -> 4 lanes of independent sequential sums over a lane-interleaved copy of the input.
  constexpr int LN = 4;
  const int64_t sb = LN * up;
  int64_t o0 = 0;
  {
    const int64_t span = down + L + 4;    // >= (m0 of the last - m0 of the first output in a block) + L
    std::vector<float> x4r((size_t)(span * LN)), x4i((size_t)(span * LN));
    for (; o0 + sb <= n_out; o0 += sb) {
      const int64_t base = ((n_pre_remove + o0) * down) / up - jhi;      // m0 of the first output
      const int64_t sp = (((n_pre_remove + o0 + up - 1) * down) / up - jhi) - base + L;
      for (int64_t i = 0; i < sp; i++)
        for (int k = 0; k < LN; k++) {
          const int64_t m = base + i + k * down + pad;
          x4r[(size_t)(i * LN + k)] = pr[(size_t)m];
          x4i[(size_t)(i * LN + k)] = pi[(size_t)m];
        }
      // 4 phases at a time: 8 independent accumulator chains (the adds are latency-bound otherwise)
      constexpr int NU = 4;
      for (int64_t u0 = 0; u0 < up; u0 += NU) {
        const int nu = (int)std::min<int64_t>(NU, up - u0);
        const float* g[NU];
        const float* ar[NU];
        const float* ai[NU];
        for (int v = 0; v < NU; v++) {
          const int64_t u = u0 + (v < nu ? v : 0);
          const int64_t tot = (n_pre_remove + o0 + u) * down;
          const int64_t idx = tot / up - jhi - base, t = tot % up;
          g[v] = G.data() + t * L;
          ar[v] = x4r.data() + idx * LN;
          ai[v] = x4i.data() + idx * LN;
        }
        float sr[NU][LN], si[NU][LN];
#if defined(__ARM_NEON)
        float32x4_t vr[NU], vi[NU];
        for (int v = 0; v < NU; v++) { vr[v] = vdupq_n_f32(0.f); vi[v] = vdupq_n_f32(0.f); }
        for (int64_t q = 0; q < L; q++) {
          for (int v = 0; v < NU; v++) {
            const float32x4_t gq = vdupq_n_f32(g[v][q]);
            vr[v] = vaddq_f32(vr[v], vmulq_f32(vld1q_f32(ar[v] + q * LN), gq));   // separate multiply and add
            vi[v] = vaddq_f32(vi[v], vmulq_f32(vld1q_f32(ai[v] + q * LN), gq));
          }
        }
        for (int v = 0; v < NU; v++) { vst1q_f32(sr[v], vr[v]); vst1q_f32(si[v], vi[v]); }
#else
        for (int v = 0; v < NU; v++)
          for (int k = 0; k < LN; k++) sr[v][k] = si[v][k] = 0.f;
        for (int64_t q = 0; q < L; q++)
          for (int v = 0; v < NU; v++) {
            const float gq = g[v][q];
            for (int k = 0; k < LN; k++) {
              const float pu = ar[v][q * LN + k] * gq, pv = ai[v][q * LN + k] * gq;
              sr[v][k] = sr[v][k] + pu;
              si[v][k] = si[v][k] + pv;
            }
          }
#endif
        for (int v = 0; v < nu; v++)
          for (int k = 0; k < LN; k++) out[(size_t)(o0 + u0 + v + k * up)] = cf(sr[v][k], si[v][k]);
      }
    }
  }
  for (int64_t o = o0; o < n_out; o++) one(o);
  prof.lap("resample");
  return out;
}

}  // namespace hdz
