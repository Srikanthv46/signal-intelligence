// python: receivers/analog_vtx/video.py
#include "receivers/analog_vtx/video.hpp"

#include <algorithm>
#include <array>
#include <future>
#include <cmath>
#include <limits>
#include <map>
#include <mutex>

#include "core/fft.hpp"
#include "core/ndimage.hpp"
#include "core/npcompat.hpp"
#include "core/parallel.hpp"
#include "core/signal.hpp"

namespace si::rx::analog_vtx {

namespace {

using cd = std::complex<double>;
using cdv = std::vector<cd>;

// python CHROMA / LINE_GRID / BURST_MIN / ...
struct Chroma {
  double k, burst_us0, burst_us1, burst_per_sync, white_per_sync, black_per_sync;
};
const Chroma& chroma_standard(const std::string& s) {
  static const Chroma ntsc{227.5, 5.6, 7.6, 0.5, 2.5, 0.1875};
  static const Chroma pal{283.7516, 5.9, 8.0, 0.5, 7.0 / 3, 0.0};
  return s == "pal" ? pal : ntsc;
}
constexpr int kLineGrid = 1024;
constexpr double kBurstMin = 4.0;
constexpr double kBurstHold = 3.0;    // colour kept down to this once on (python BURST_HOLD)
// PAL: or the burst's line-to-line swing |mean (-1)^l unit(zb[l] zb*[l-1])| (1: a +-45 deg PAL burst, 0: anything
// the same on every line, as sync ringing) at least this (python SWING_MIN / SWING_HOLD)
constexpr double kSwingMin = 0.35;
constexpr double kSwingHold = 0.25;
constexpr double kVbiLooseMean = 0.45, kVbiLooseMin = 0.25, kVbiLooseQuiet = 0.35;   // python VBI_LOOSE
constexpr int kBurstSmooth = 3;
constexpr double kBurstShiftUs[] = {0.0, 0.2, 0.4};   // burst gate offsets tried (python BURST_SHIFT_US)
constexpr double kPriorPpm = 2.0;          // the detector's line rate as a prior of this width
constexpr double kSyncCompressed = 1.3;    // colour: luma white / the sync depth's white: compressed sync
constexpr double kSyncCompressedMono = 1.45;   // luma only (chroma peaks included)
constexpr double kNoisy = 0.09;            // sync-tip noise / (white - black): 3x3 median above
constexpr double kNoisyColor = 0.25;       // ... colour killed above
constexpr double kBandMargin = 1.5e6;      // slice half-width = own band + this
constexpr double kGuardInHz = 5.0e6;       // band guard (python GUARD_*)
constexpr double kGuardDb = 4.0;
constexpr double kGuardQ = 0.15;
constexpr double kToneDb = 15.0;           // interference tones (python TONE_*)
constexpr double kToneLockHz = 1500.0;
constexpr double kToneBand0 = 30e3, kToneBand1 = 3.2e6;
constexpr size_t kToneMax = 6;
constexpr double kToneWinS = 2e-3;
constexpr double kToneRefineS = 0.25e-3;
constexpr double kToneBlankMin = 0.5;
constexpr double kToneBlankMax = 3.0;     // mean blanking amplitude / spectrum amplitude at most this
constexpr double kToneAmpHz = 1000.0;     // spectrum amplitude: the energy within +-this of the peak
constexpr double kVbiDepth = 0.35;        // field-sync threshold below black, of the sync depth (python VBI_DEPTH)
// blind zero-phase CMA equaliser of the slice (python EQ_*)
constexpr int kEqTaps = 9;
constexpr double kEqMu = 0.1;
constexpr size_t kEqBlock = 128;
constexpr int kEqPasses = 2;
constexpr double kEqClip = 4.0, kEqSkip = 3.0, kEqGateDb = 0.8;
constexpr int kEqGateBins = 24;
constexpr size_t kEqGateAvg = 16;
// interference bursts (python HIT_*, CONCEAL_LINES): Wi-Fi on the VTX channel captures the discriminator
constexpr double kHitDb = 10.0, kHitAvgUs = 2.0, kHitPadUs = 2.0;
constexpr double kClockJitUs = 0.65;        // the prior's line rate alone when the sync edges jitter this much (us)
constexpr double kVbiLevelHi = 0.6, kVbiLevelGap = 0.45;   // field sync by level (python VBI_LEVEL)
constexpr int64_t kVbiLevelPre = 4;
constexpr int kVbiGrid = 256;               // field sync: samples per line of the half-line tests (python VBI_GRID)
constexpr bool kVbiRefine = true;           // python VBI_REFINE / VBI_MATCH / LEVEL_MEDIAN
constexpr bool kVbiMatch = true;
constexpr bool kLevelMedian = true;
constexpr double kVbiMatchZ = 8.0, kVbiMatchMad = 0.03, kVbiMatchClip = -0.25, kVbiMatchMin = 0.3;
constexpr double kNoisyHard = 0.3;          // 5x5 median above (python NOISY_HARD)
constexpr double kNoisyLumaHz = 3.5e6;      // noisy luma low-passed along the line (python NOISY_LUMA_HZ / _TAPS)
constexpr size_t kNoisyLumaTaps = 15;
constexpr double kColorGainK = 2.0;         // soft colour killer (python COLOR_GAIN_K)
constexpr double kGuardFloorDb = 3.0;       // band guard: over the slice's M2M4 noise floor or the core (GUARD_FLOOR_DB)
constexpr double kSyncWUs = 5.1;            // weak block: line start = folded sync trailing edge - this (SYNC_W_US)
constexpr double kRiseGate = 0.35;          // ... weak: folded sync-tip noise / sync depth above this (RISE_GATE)
constexpr double kPicWPalUs = 10.0;         // ... line start to the picture until a clean block measured it (PIC_W_US)
constexpr double kPicWNtscUs = 9.1;
constexpr double kPicStep = 0.25;           // ... a clean block's picture step counts if this of the sync depth (PIC_STEP)
constexpr double kVbiAgree = 0;             // field sync: threshold run kept this many half-lines from the pattern (VBI_AGREE)
constexpr double kBlankSpanUs = 7.0;        // weak block: blanking template searched this far (BLANK_SPAN_US)
constexpr double kBlankAgreeUs = 1.0;       // ... the sync trailing edge if within this of it (BLANK_AGREE_US)
constexpr double kBlankFineUs = 0.5;        // ... else the template, then the trailing edge if within this (BLANK_FINE_US)
constexpr bool kNoisyWhite = true;          // noisy: span = max(sync-depth span, white - black) (NOISY_WHITE)
constexpr double kNoisyWhitePct = 95.0;     // ... compressed sync: white from this percentile (NOISY_WHITE_PCT)
constexpr double kNoisyWhiteQ = 0.76;       // ... which sits this far up the black-white span (NOISY_WHITE_Q)
constexpr double kNoPicture = 0.15;         // noisy: field detail correlation below this = noise only (NO_PICTURE)
constexpr int kHoldMax = 5;                 // ... the last frame held this many blocks in a row (HOLD_MAX)
constexpr float kNoPictureDim = 0.35f;      // ... then the noise at this contrast about its mean (NO_PICTURE_DIM)
constexpr int64_t kHoldGap = 8;             // rows no field fills in a longer run: held from the last frame (HOLD_GAP)

// python _hits: interference bursts on the slice -> per sample (kHitDb over the median kHitAvgUs power, padded by
// kHitPadUs); empty: none
std::vector<uint8_t> find_hits(const cfvec& y, double ofs) {
  const int64_t n = static_cast<int64_t>(y.size());
  const int64_t w = std::max<int64_t>(py_round_int(kHitAvgUs * 1e-6 * ofs), 1);
  if (n < 4 * w) return {};
  dvec c(static_cast<size_t>(n) + 1, 0.0);
  for (int64_t i = 0; i < n; ++i) {
    const double re = y[i].real(), im = y[i].imag();
    c[i + 1] = c[i] + (re * re + im * im);
  }
  const int64_t ns = n - w + 1;
  dvec sm(static_cast<size_t>(ns));
  for (int64_t i = 0; i < ns; ++i) sm[i] = (c[i + w] - c[i]) / static_cast<double>(w);
  const double m = np::median(sm);
  if (!(m > 0)) return {};
  const double thr = m * std::pow(10.0, kHitDb / 10);
  std::vector<int64_t> ci(static_cast<size_t>(ns) + 1, 0);
  for (int64_t i = 0; i < ns; ++i) ci[i + 1] = ci[i] + (sm[i] > thr ? 1 : 0);
  if (ci[ns] == 0) return {};
  const int64_t pad = py_round_int(kHitPadUs * 1e-6 * ofs);
  std::vector<uint8_t> out(static_cast<size_t>(n));
  for (int64_t i = 0; i < n; ++i) {
    const int64_t a = std::min(std::max<int64_t>(i - w + 1 - pad, 0), ns), b = std::min(std::max<int64_t>(i + pad + 1, 0), ns);
    out[i] = ci[b] - ci[a] > 0;
  }
  return out;
}

// python _env_spread_db: mean envelope power per bin of the averaged instantaneous frequency, max / min (dB)
double env_spread_db(const cdv& x, const std::vector<uint8_t>* hit) {
  const size_t k = kEqGateAvg;
  if (x.size() < 4 * k) return 0.0;
  const size_t m = x.size() - 1;
  dvec f(m), cf(m + 1, 0.0), cp(m + 1, 0.0);
  const size_t nch = 64;   // the angles in parallel (atan2 is most of the cost), the sums in order
  parallel_for(nch, [&](size_t c) {
    for (size_t i = m * c / nch; i < m * (c + 1) / nch; ++i) f[i] = std::arg(x[i + 1] * std::conj(x[i]));
  });
  for (size_t i = 0; i < m; ++i) {
    cf[i + 1] = cf[i] + f[i];
    cp[i + 1] = cp[i] + (x[i + 1].real() * x[i + 1].real() + x[i + 1].imag() * x[i + 1].imag());
  }
  size_t na = m + 1 - k;
  dvec fa(na), pa(na);
  for (size_t i = 0; i < na; ++i) {
    fa[i] = (cf[i + k] - cf[i]) / static_cast<double>(k);
    pa[i] = (cp[i + k] - cp[i]) / static_cast<double>(k);
  }
  if (hit && !hit->empty()) {   // windows touching an interference burst: left out
    std::vector<int64_t> ch(m + 1, 0);
    for (size_t i = 0; i < m; ++i) ch[i + 1] = ch[i] + (*hit)[i + 1];
    size_t o = 0;
    for (size_t i = 0; i < na; ++i)
      if (ch[i + k] - ch[i] == 0) {
        fa[o] = fa[i];
        pa[o] = pa[i];
        ++o;
      }
    fa.resize(o);
    pa.resize(o);
    na = o;
    if (na < 4 * k) return 0.0;
  }
  double mean = 0;
  for (double v : fa) mean += v;
  mean /= static_cast<double>(na);
  double var = 0;
  for (double v : fa) var += (v - mean) * (v - mean);
  const double sd = std::sqrt(var / static_cast<double>(na));
  if (!(sd > 0)) return 0.0;
  const double lo = mean - 2.5 * sd;
  std::vector<int64_t> cnt(kEqGateBins, 0);
  dvec sm(kEqGateBins, 0.0);
  for (size_t i = 0; i < na; ++i) {
    double bf = std::floor((fa[i] - lo) / (5.0 * sd) * kEqGateBins);
    bf = std::min(std::max(bf, 0.0), static_cast<double>(kEqGateBins - 1));
    const auto b = static_cast<size_t>(bf);
    ++cnt[b];
    sm[b] += pa[i];
  }
  double mx = -1, mn = std::numeric_limits<double>::infinity();
  int nok = 0;
  for (int b = 0; b < kEqGateBins; ++b)
    if (static_cast<double>(cnt[b]) > static_cast<double>(na) / kEqGateBins / 10) {
      const double v = sm[b] / static_cast<double>(cnt[b]);
      mx = std::max(mx, v);
      mn = std::min(mn, v);
      ++nok;
    }
  if (nok < 2) return 0.0;
  return 10 * std::log10(mx / std::max(mn, 1e-30));
}

// python _cma: blind constant-modulus equaliser (block LMS, zero phase: conjugate-symmetric taps), in place
// -> (envelope spread dB, applied)
std::pair<double, bool> cma_eq(cfvec& y, const std::vector<uint8_t>* hit = nullptr) {
  const size_t n = y.size();
  if (n < kEqBlock * 4) return {0.0, false};
  cdv x(n);
  dvec a2(n);
  parallel_for(64, [&](size_t c) {
    for (size_t i = n * c / 64; i < n * (c + 1) / 64; ++i) {
      x[i] = cd(y[i].real(), y[i].imag());
      const double a = std::abs(x[i]);
      a2[i] = a * a;
    }
  });
  const double s2 = np::median(a2);
  if (!(s2 > 0)) return {0.0, false};
  const double spread = env_spread_db(x, hit);
  if (spread < kEqGateDb) return {spread, false};
  const double sc = std::sqrt(s2);
  for (auto& v : x) v /= sc;
  constexpr int T = kEqTaps, h = kEqTaps / 2;
  const size_t nb = (n + kEqBlock - 1) / kEqBlock;
  dvec pb(nb);
  for (size_t b = 0; b < nb; ++b) {
    const size_t a = b * kEqBlock, e = std::min(a + kEqBlock, n);
    double s = 0;
    for (size_t i = a; i < e; ++i) {
      const double v = std::abs(x[i]);
      s += v * v;
    }
    pb[b] = s / static_cast<double>(e - a);
  }
  const double ref = np::median(pb);
  // split re / im, zero padded by 2h on the left and h on the right: x[j] at xr[j + 2h]; X[i, k] = x[i + h - k]
  // = xr[i + 3h - k] (SIMD-friendly loops: the filter over i per tap, the gradient in 4 partial sums)
  const size_t P = 2 * h;
  dvec xr(n + P + h + kEqBlock, 0.0), xi(n + P + h + kEqBlock, 0.0);
  for (size_t j = 0; j < n; ++j) {
    xr[j + P] = x[j].real();
    xi[j + P] = x[j].imag();
  }
  double wr[T] = {}, wi[T] = {};
  wr[h] = 1.0;
  cdv out(n);
  double orr[kEqBlock], oii[kEqBlock], er[kEqBlock], ei[kEqBlock];
  for (int pass = 0; pass < kEqPasses; ++pass) {
    for (size_t b = 0; b < nb; ++b) {
      const size_t a = b * kEqBlock, len = std::min(kEqBlock, n - a);
      for (size_t i = 0; i < len; ++i) orr[i] = oii[i] = 0.0;
      for (int k = 0; k < T; ++k) {
        const double* pr = &xr[a + h + P - k];
        const double* pi = &xi[a + h + P - k];
        const double a_r = wr[k], a_i = wi[k];
        for (size_t i = 0; i < len; ++i) {
          orr[i] += pr[i] * a_r - pi[i] * a_i;
          oii[i] += pr[i] * a_i + pi[i] * a_r;
        }
      }
      for (size_t i = 0; i < len; ++i) out[a + i] = cd(orr[i], oii[i]);
      if (pb[b] > kEqSkip * ref || pb[b] < ref / kEqSkip) continue;
      for (size_t i = 0; i < len; ++i) {
        const double pw = std::min(orr[i] * orr[i] + oii[i] * oii[i], kEqClip) - 1.0;
        er[i] = orr[i] * pw;
        ei[i] = oii[i] * pw;
      }
      const double step = kEqMu / std::max(pb[b] * T, 1e-6) / static_cast<double>(len);
      double nr[T], ni[T];
      for (int k = 0; k < T; ++k) {
        const double* pr = &xr[a + h + P - k];
        const double* pi = &xi[a + h + P - k];
        double sr[4] = {0, 0, 0, 0}, si[4] = {0, 0, 0, 0};
        size_t i = 0;
        for (; i + 4 <= len; i += 4)
          for (int j = 0; j < 4; ++j) {
            sr[j] += pr[i + j] * er[i + j] + pi[i + j] * ei[i + j];   // conj(x) e
            si[j] += pr[i + j] * ei[i + j] - pi[i + j] * er[i + j];
          }
        for (; i < len; ++i) {
          sr[0] += pr[i] * er[i] + pi[i] * ei[i];
          si[0] += pr[i] * ei[i] - pi[i] * er[i];
        }
        nr[k] = wr[k] - step * ((sr[0] + sr[1]) + (sr[2] + sr[3]));
        ni[k] = wi[k] - step * ((si[0] + si[1]) + (si[2] + si[3]));
      }
      double g0 = 0;
      for (int k = 0; k < T; ++k) {            // zero phase: w = (w + conj(w reversed)) / 2
        wr[k] = 0.5 * (nr[k] + nr[T - 1 - k]);
        wi[k] = 0.5 * (ni[k] - ni[T - 1 - k]);
        g0 += wr[k];
      }
      if (std::fabs(g0) > 1e-12 && g0 < 0)
        for (int k = 0; k < T; ++k) {
          wr[k] = -wr[k];
          wi[k] = -wi[k];
        }
    }
  }
  for (size_t i = 0; i < n; ++i) {
    const cd v = out[i] * sc;
    y[i] = cf(static_cast<float>(v.real()), static_cast<float>(v.imag()));
  }
  return {spread, true};
}
constexpr double kHarmSnr = 3.0;
constexpr int kHarmBins = 64;
constexpr double kHarmTrack = 20.0;
constexpr float kWeaveLo = 0.04f, kWeaveHi = 0.12f;
constexpr int kElaMax = 2;                 // edge-directed line average (python ELA_*)
constexpr double kElaBias = 0.02;
constexpr double kCombLo = 0.05, kCombHi = 0.12;   // comb Y/C separation (python COMB_*)
constexpr size_t kCombSmooth = 9;
constexpr int kChromaGfRy = 3, kChromaGfRx = 6;      // guided-filter noise reduction (python CHROMA_GF, LUMA_GF)
constexpr double kChromaGfEps = 0.03 * 0.03;
constexpr int kLumaGfRy = 2, kLumaGfRx = 2;
constexpr double kLumaGfK = 2.0;

// python lowpass(x, fs, cutoff, ntaps): firwin + 'same' convolution, direct in float64 (scipy:
// oaconvolve; equal to rounding), tap-major per block of outputs (the inner loop vectorises), parallel
fvec lowpass_f(const fvec& d, double fs, double cutoff, size_t ntaps) {
  const dvec h = sig::firwin(ntaps, std::min(cutoff / (fs / 2), 0.99));
  const int64_t N = static_cast<int64_t>(d.size()), H = static_cast<int64_t>(h.size()), off = (H - 1) / 2;
  fvec out(d.size());
  constexpr int64_t B = 16384;
  parallel_for(static_cast<size_t>((N + B - 1) / B), [&](size_t blk) {
    const int64_t a = static_cast<int64_t>(blk) * B, b = std::min<int64_t>(N, a + B);
    std::vector<double> acc(static_cast<size_t>(b - a), 0.0);
    for (int64_t j = 0; j < H; ++j) {   // out[i] += d[i + off - j] h[j], 0 <= i + off - j < N
      const int64_t i0 = std::max(a, j - off), i1 = std::min(b, N + j - off);
      const double hj = h[j];
      const float* src = d.data() + (off - j);
      for (int64_t i = i0; i < i1; ++i) acc[i - a] += static_cast<double>(src[i]) * hj;
    }
    for (int64_t i = a; i < b; ++i) out[i] = static_cast<float>(acc[i - a]);
  });
  return out;
}

// scipy.ndimage.uniform_filter(A, (2 ry + 1, 2 rx + 1), mode="nearest"), in float: running sums along
// axis 0 (64 columns at a time), then axis 1, in parallel (python: float64; equal to rounding)
void box_mean(const fmat& A, int ry, int rx, fmat& out, fmat& T) {
  const int64_t R = static_cast<int64_t>(A.rows), Cn = static_cast<int64_t>(A.cols);
  T.rows = out.rows = A.rows;
  T.cols = out.cols = A.cols;
  T.data.resize(A.data.size());
  out.data.resize(A.data.size());
  if (R == 0 || Cn == 0) return;
  auto cl = [](int64_t i, int64_t n) { return std::min(std::max<int64_t>(i, 0), n - 1); };
  constexpr int64_t CB = 64;
  parallel_for(static_cast<size_t>((Cn + CB - 1) / CB), [&](size_t blk) {
    const int64_t c0 = static_cast<int64_t>(blk) * CB, c1 = std::min(Cn, c0 + CB), w = c1 - c0;
    float sum[CB] = {};
    for (int64_t k = -ry; k <= ry; ++k) {
      const float* a = A.row(static_cast<size_t>(cl(k, R))) + c0;
      for (int64_t c = 0; c < w; ++c) sum[c] += a[c];
    }
    const float inv = 1.0f / static_cast<float>(2 * ry + 1);
    for (int64_t r = 0; r < R; ++r) {
      float* t = T.row(static_cast<size_t>(r)) + c0;
      for (int64_t c = 0; c < w; ++c) t[c] = sum[c] * inv;
      if (r + 1 < R) {
        const float* add = A.row(static_cast<size_t>(cl(r + 1 + ry, R))) + c0;
        const float* sub = A.row(static_cast<size_t>(cl(r - ry, R))) + c0;
        for (int64_t c = 0; c < w; ++c) sum[c] += add[c] - sub[c];
      }
    }
  });
  parallel_for(A.rows, [&](size_t r) {
    const float* t = T.row(r);
    float* o = out.row(r);
    float sum = 0;
    for (int64_t k = -rx; k <= rx; ++k) sum += t[cl(k, Cn)];
    const float inv = 1.0f / static_cast<float>(2 * rx + 1);
    for (int64_t c = 0; c < Cn; ++c) {
      o[c] = sum * inv;
      if (c + 1 < Cn) sum += t[cl(c + 1 + rx, Cn)] - t[cl(c - rx, Cn)];
    }
  });
}

// elementwise over rows, in parallel
template <class F>
void each(size_t n, F&& f) {
  parallel_for((n + 32767) / 32768, [&](size_t blk) {
    for (size_t i = blk * 32768; i < std::min(n, (blk + 1) * 32768); ++i) f(i);
  });
}

// python _guided(I, p, ry, rx, eps): guided filter of p by I (float); the guide's box statistics are
// shared by the channels it guides
struct Guide {
  const fmat* I;
  fmat mI, var;
  int ry, rx;
};
Guide make_guide(const fmat& I, int ry, int rx) {
  Guide g{&I, {}, {}, ry, rx};
  fmat II(I.rows, I.cols), T;
  each(I.data.size(), [&](size_t i) { II.data[i] = I.data[i] * I.data[i]; });
  box_mean(I, ry, rx, g.mI, T);
  box_mean(II, ry, rx, g.var, T);
  each(I.data.size(), [&](size_t i) { g.var.data[i] -= g.mI.data[i] * g.mI.data[i]; });
  return g;
}
// q = box(a) I + box(b), into `q` (may be p); p == nullptr: p = I
void guided(const Guide& g, const fmat* p, double eps_d, fmat& q) {
  const float eps = static_cast<float>(std::max(eps_d, 1e-8));
  const fmat& I = *g.I;
  const size_t n = I.data.size();
  fmat a(I.rows, I.cols), b(I.rows, I.cols), T, ma, mb;
  if (p) {
    fmat Ip(I.rows, I.cols), mp, mIp;
    each(n, [&](size_t i) { Ip.data[i] = I.data[i] * p->data[i]; });
    box_mean(*p, g.ry, g.rx, mp, T);
    box_mean(Ip, g.ry, g.rx, mIp, T);
    each(n, [&](size_t i) {
      a.data[i] = (mIp.data[i] - g.mI.data[i] * mp.data[i]) / (g.var.data[i] + eps);
      b.data[i] = mp.data[i] - a.data[i] * g.mI.data[i];
    });
  } else {
    each(n, [&](size_t i) {
      a.data[i] = g.var.data[i] / (g.var.data[i] + eps);
      b.data[i] = g.mI.data[i] - a.data[i] * g.mI.data[i];
    });
  }
  box_mean(a, g.ry, g.rx, ma, T);
  box_mean(b, g.ry, g.rx, mb, T);
  q.rows = I.rows;
  q.cols = I.cols;
  q.data.resize(n);
  each(n, [&](size_t i) { q.data[i] = ma.data[i] * I.data[i] + mb.data[i]; });
}

// scipy.ndimage.median_filter(A, 3, mode="nearest"): the 5th of the 3x3 neighbourhood (edges
// repeated), rows in parallel; exact. Each column's three values sorted once (lo <= md <= hi); the median of
// the nine is med3(max of the three lo, med3 of the three md, min of the three hi) (exact for any values)
dmat median3x3(const dmat& A) {
  dmat out(A.rows, A.cols);
  if (A.rows == 0 || A.cols == 0) return out;
  const int64_t R = static_cast<int64_t>(A.rows), Cn = static_cast<int64_t>(A.cols);
  auto med3 = [](double a, double b, double c) { return std::max(std::min(a, b), std::min(std::max(a, b), c)); };
  parallel_for(A.rows, [&](size_t r) {
    const int64_t r0 = std::max<int64_t>(static_cast<int64_t>(r) - 1, 0), r2 = std::min<int64_t>(static_cast<int64_t>(r) + 1, R - 1);
    const double *p0 = A.row(r0), *p1 = A.row(r), *p2 = A.row(r2);
    std::vector<double> lo(static_cast<size_t>(Cn) + 2), md(static_cast<size_t>(Cn) + 2), hi(static_cast<size_t>(Cn) + 2);
    for (int64_t c = 0; c < Cn; ++c) {   // at c + 1: one column of padding each side (edges repeated)
      const double a = p0[c], b = p1[c], d = p2[c];
      const double mn = std::min(a, b), mx = std::max(a, b);
      lo[c + 1] = std::min(mn, d);
      hi[c + 1] = std::max(mx, d);
      md[c + 1] = std::max(mn, std::min(mx, d));
    }
    lo[0] = lo[1]; md[0] = md[1]; hi[0] = hi[1];
    lo[Cn + 1] = lo[Cn]; md[Cn + 1] = md[Cn]; hi[Cn + 1] = hi[Cn];
    double* o = out.row(r);
    for (int64_t c = 0; c < Cn; ++c) {
      const double L = std::max(std::max(lo[c], lo[c + 1]), lo[c + 2]);
      const double H = std::min(std::min(hi[c], hi[c + 1]), hi[c + 2]);
      o[c] = med3(L, med3(md[c], md[c + 1], md[c + 2]), H);
    }
  });
  return out;
}

// scipy.ndimage.median_filter(A, 5, mode="nearest"): the 13th of the 5x5 neighbourhood (edges repeated), rows in
// parallel; exact
dmat median5x5(const dmat& A) {
  dmat out(A.rows, A.cols);
  if (A.rows == 0 || A.cols == 0) return out;
  const int64_t R = static_cast<int64_t>(A.rows), Cn = static_cast<int64_t>(A.cols);
  parallel_for(A.rows, [&](size_t r) {
    const double* p[5];
    for (int i = 0; i < 5; ++i)
      p[i] = A.row(static_cast<size_t>(std::min<int64_t>(std::max<int64_t>(static_cast<int64_t>(r) + i - 2, 0), R - 1)));
    double win[25];
    double* o = out.row(r);
    for (int64_t c = 0; c < Cn; ++c) {
      int k = 0;
      for (int j = -2; j <= 2; ++j) {
        const int64_t cc = std::min<int64_t>(std::max<int64_t>(c + j, 0), Cn - 1);
        for (int i = 0; i < 5; ++i) win[k++] = p[i][cc];
      }
      std::nth_element(win, win + 12, win + 25);
      o[c] = win[12];
    }
  });
  return out;
}

// python _long_gaps: frame rows [H] in runs of more than kHoldGap rows that neither field fills (empty: none)
std::vector<uint8_t> long_gaps(const FieldDemodulator::FrameMap& fm, size_t H) {
  std::vector<uint8_t> have(H, 0), out(H, 0);
  for (size_t j = 0; j < fm.pri.size(); ++j)
    if (fm.pri[j] >= 0) have[static_cast<size_t>(fm.pri_rows[j])] = 1;
  for (size_t j = 0; j < fm.sec.size(); ++j)
    if (fm.sec[j] >= 0) have[static_cast<size_t>(fm.sec_rows[j])] = 1;
  bool any_have = false, any_out = false;
  for (uint8_t v : have) any_have |= v != 0;
  if (!any_have) return {};
  size_t a = 0;
  while (a < H) {
    if (have[a]) {
      ++a;
      continue;
    }
    size_t b = a;
    while (b < H && !have[b]) ++b;
    if (static_cast<int64_t>(b - a) > kHoldGap) {
      for (size_t q = a; q < b; ++q) out[q] = 1;
      any_out = true;
    }
    a = b;
  }
  return any_out ? out : std::vector<uint8_t>{};
}

// np.hanning(n) as float32, cached per length (the tone search's window is the same every block)
const std::vector<float>& hanning_f(size_t n) {
  static std::mutex mu;
  static std::map<size_t, std::vector<float>> cache;
  std::lock_guard<std::mutex> lk(mu);
  auto it = cache.find(n);
  if (it == cache.end()) {
    const dvec w = np::hanning(n);
    it = cache.emplace(n, std::vector<float>(w.begin(), w.end())).first;
  }
  return it->second;
}

// np.interp(x, arange(len(d)), d) at one point
inline double interp_index(const fvec& d, double xs) {
  const size_t N = d.size();
  if (!(xs > 0)) return d[0];
  if (xs >= static_cast<double>(N - 1)) return d[N - 1];
  const size_t j = static_cast<size_t>(xs);
  return xs == static_cast<double>(j) ? static_cast<double>(d[j])
                                      : (static_cast<double>(d[j + 1]) - d[j]) * (xs - static_cast<double>(j)) + d[j];
}

// np.interp(arange(n) / ofs, tc, v): a track sampled on the block grid (tc increasing)
template <class T>
std::vector<T> track_on_grid(size_t n, double ofs, const dvec& tc, const std::vector<T>& v) {
  std::vector<T> out(n);
  const size_t m = tc.size();
  size_t j = 0;
  for (size_t i = 0; i < n; ++i) {
    const double t = static_cast<double>(i) / ofs;
    if (m == 1 || t <= tc[0]) {
      out[i] = v[0];
      continue;
    }
    if (t >= tc[m - 1]) {
      out[i] = v[m - 1];
      continue;
    }
    while (j + 1 < m && tc[j + 1] <= t) ++j;
    const double s = (t - tc[j]) / (tc[j + 1] - tc[j]);
    out[i] = v[j] + (v[j + 1] - v[j]) * s;
  }
  return out;
}

// python FieldDemodulator._fold(d, fs, rate, nbf)
dvec fold_f(const fvec& d, double fs, double rate, int nbf) {
  dvec S(nbf, 0.0);
  std::vector<int64_t> N(nbf, 0);
  for (size_t i = 0; i < d.size(); ++i) {
    const double v = static_cast<double>(i) / fs * rate;
    const double ph = v - std::floor(v);   // np.mod(v, 1.0), bit-identical for finite v
    const int64_t b = static_cast<int64_t>(ph * nbf);
    S[b] += static_cast<double>(d[i]);
    ++N[b];
  }
  for (int i = 0; i < nbf; ++i) S[i] = S[i] / static_cast<double>(std::max<int64_t>(N[i], 1));
  return S;
}

// numpy temporary elision: in `y[1:] * np.conj(y[:-1])` the conj() temporary, when it holds
// >= 256 KiB, receives the product in place, i.e. numpy computes conj(prev) * cur; the
// fma-based complex multiply is not symmetric in its last bit, so the order is mirrored.
cfvec lag1_product(const cfvec& y) {
  const size_t n = y.size();
  cfvec z(n > 0 ? n - 1 : 0);
  const bool elide = (n - 1) * sizeof(cf) >= 256 * 1024;
  for (size_t i = 1; i < n; ++i)
    z[i - 1] = elide ? np::cmul(std::conj(y[i - 1]), y[i]) : np::cmul(y[i], std::conj(y[i - 1]));
  return z;
}

// python fm_discriminate (plain) * polarity
fvec discriminate_plain(const cfvec& y, double ofs, float pol) {
  const cfvec z = lag1_product(y);
  const float sc = static_cast<float>(ofs / (2 * kPi));
  fvec d(z.size());
  for (size_t i = 0; i < z.size(); ++i) d[i] = std::atan2(z[i].imag(), z[i].real()) * sc * pol;
  return d;
}

// python fm_discriminate_weighted(y, ofs) * polarity: the lag-1 product low-passed by a 7-tap
// 6 MHz FIR (symmetric, complex64) before the angle, so each phase step counts by its power
fvec discriminate_weighted(const cfvec& y, double ofs, float pol, double cutoff = 6e6, size_t ntaps = 7) {
  const cfvec z = lag1_product(y);
  const dvec hd = sig::firwin(ntaps, std::min(cutoff / (ofs / 2), 0.99));
  std::vector<float> h(hd.begin(), hd.end());
  const int64_t N = static_cast<int64_t>(z.size()), c = static_cast<int64_t>(ntaps / 2);
  const float sc = static_cast<float>(ofs / (2 * kPi));
  fvec d(z.size());
  parallel_for((z.size() + 65535) / 65536, [&](size_t blk) {
    const int64_t a = static_cast<int64_t>(blk) * 65536, b = std::min<int64_t>(N, a + 65536);
    auto at = [&](int64_t q) { return q >= 0 && q < N ? z[q] : cf(0, 0); };
    for (int64_t n = a; n < b; ++n) {
      cf acc = h[c] * z[n];
      for (int64_t i = 0; i < c; ++i) acc += h[i] * (at(n + i - c) + at(n + c - i));
      d[n] = std::atan2(acc.imag(), acc.real()) * sc * pol;
    }
  });
  return d;
}

// python _weave(Lines, base, fm): frame [2 NL, W*C] from per-line values Lines[n - base] (C channels
// interleaved per pixel; channel 0 decides motion): the primary field on its rows, the adjacent
// field where it agrees with the primary's line average (weave), the average where not (bob);
// rows not in the block interpolated from their neighbours
// python _ela(U, D): edge-directed line average of the rows above (U) and below (D) (Wc = W*C
// values, C channels interleaved; channel 0 picks the direction), kept between U[x] and D[x]
void ela(const float* U, const float* D, float* out, size_t Wc, int C) {
  const int64_t W = static_cast<int64_t>(Wc / C);
  auto cl = [&](int64_t x) { return std::min(std::max<int64_t>(x, 0), W - 1); };
  std::vector<float> dv(static_cast<size_t>(W));
  std::vector<float> best(static_cast<size_t>(W));
  std::vector<int> bd(static_cast<size_t>(W), 0);
  auto box3 = [&](std::vector<float>& c) {   // c[x] = dv[x-1] + dv[x] + dv[x+1], edges repeated
    for (int64_t x = 0; x < W; ++x) c[x] = dv[cl(x - 1)] + dv[x] + dv[cl(x + 1)];
  };
  for (int64_t x = 0; x < W; ++x) dv[x] = std::fabs(U[x * C] - D[x * C]);
  box3(best);
  std::vector<float> c(static_cast<size_t>(W));
  for (int s = -kElaMax; s <= kElaMax; ++s) {
    if (s == 0) continue;
    for (int64_t x = 0; x < W; ++x) dv[x] = std::fabs(U[cl(x + s) * C] - D[cl(x - s) * C]);
    box3(c);
    const float bias = static_cast<float>(3 * kElaBias * std::abs(s));
    for (int64_t x = 0; x < W; ++x) {
      const float v = c[x] + bias;
      if (v < best[x]) {
        best[x] = v;
        bd[x] = s;
      }
    }
  }
  for (int64_t x = 0; x < W; ++x) {
    const int64_t iu = cl(x + bd[x]), id = cl(x - bd[x]);
    for (int q = 0; q < C; ++q) {
      const float e = 0.5f * (U[iu * C + q] + D[id * C + q]);
      const float a = U[x * C + q], b = D[x * C + q];
      out[x * C + q] = std::min(std::max(e, std::min(a, b)), std::max(a, b));
    }
  }
}

fmat weave(const fmat& Lines, int64_t base, const FieldDemodulator::FrameMap& fm_in, int C) {
  // lines outside Lines count as missing
  FieldDemodulator::FrameMap fm = fm_in;
  const int64_t top = base + static_cast<int64_t>(Lines.rows);
  for (auto* v : {&fm.pri, &fm.sec})
    for (int64_t& x : *v)
      if (x < base || x >= top) x = -1;
  const size_t NL = fm.pri.size(), H = 2 * NL, Wc = Lines.cols;
  fmat out(H, Wc, 0.0f);
  std::vector<uint8_t> have(H, 0);
  auto put = [&](int64_t row, int64_t line) {
    std::copy(Lines.row(static_cast<size_t>(line - base)), Lines.row(static_cast<size_t>(line - base)) + Wc,
              out.row(static_cast<size_t>(row)));
  };
  if (fm.prog) {
    for (size_t j = 0; j < NL; ++j) {
      const int64_t src = fm.pri[j] >= 0 ? fm.pri[j] : fm.sec[j];
      if (src < 0) continue;
      put(fm.pri_rows[j], src);
      have[fm.pri_rows[j]] = 1;
    }
  } else {
    for (size_t j = 0; j < NL; ++j)
      if (fm.pri[j] >= 0) {
        put(fm.pri_rows[j], fm.pri[j]);
        have[fm.pri_rows[j]] = 1;
      }
    std::vector<uint8_t> both(NL, 0);
    for (size_t j = 0; j < NL; ++j) {
      const int64_t rs = fm.sec_rows[j];
      both[j] = fm.sec[j] >= 0 && rs - 1 >= 0 && rs + 1 < static_cast<int64_t>(H) && have[rs - 1] && have[rs + 1];
    }
    for (size_t j = 0; j < NL; ++j)
      if (fm.sec[j] >= 0) put(fm.sec_rows[j], fm.sec[j]);
    parallel_for(NL, [&](size_t j) {
      if (!both[j]) return;
      float* o = out.row(static_cast<size_t>(fm.sec_rows[j]));
      const float* u = out.row(static_cast<size_t>(fm.sec_rows[j] - 1));
      const float* dn = out.row(static_cast<size_t>(fm.sec_rows[j] + 1));
      std::vector<float> bob(Wc);
      ela(u, dn, bob.data(), Wc, C);
      for (size_t p = 0; p < Wc; p += C) {
        const float diff = std::fabs(o[p] - bob[p]);
        const float wgt = std::min(std::max((diff - kWeaveLo) / (kWeaveHi - kWeaveLo), 0.0f), 1.0f);
        for (int c = 0; c < C; ++c) o[p + c] = o[p + c] * (1 - wgt) + bob[p + c] * wgt;
      }
    });
    for (size_t j = 0; j < NL; ++j)
      if (fm.sec[j] >= 0) have[fm.sec_rows[j]] = 1;
  }
  std::vector<int64_t> vr;
  for (size_t r = 0; r < H; ++r)
    if (have[r]) vr.push_back(static_cast<int64_t>(r));
  if (vr.empty()) return out;
  for (size_t r = 0; r < H; ++r) {
    if (have[r]) continue;
    const int64_t m = static_cast<int64_t>(r);
    const size_t k = static_cast<size_t>(std::lower_bound(vr.begin(), vr.end(), m) - vr.begin());
    const int64_t a = vr[k == 0 ? 0 : std::min(k - 1, vr.size() - 1)], b = vr[std::min(k, vr.size() - 1)];
    float wb = b != a ? static_cast<float>(static_cast<double>(m - a) / static_cast<double>(std::max<int64_t>(b - a, 1)))
                      : 0.0f;
    if (m < vr.front()) wb = 1.0f;
    else if (m > vr.back()) wb = 0.0f;
    float* o = out.row(r);
    const float* pa = out.row(static_cast<size_t>(a));
    const float* pb = out.row(static_cast<size_t>(b));
    for (size_t p = 0; p < Wc; ++p) o[p] = pa[p] * (1 - wb) + pb[p] * wb;
  }
  // a single row between two: along the edge (rows a, b are original, not filled)
  parallel_for(H, [&](size_t r) {   // reads only original rows: independent
    if (!have[r] && r >= 1 && r + 1 < H && have[r - 1] && have[r + 1]) ela(out.row(r - 1), out.row(r + 1), out.row(r), Wc, C);
  });
  return out;
}

// python _comb_weights(Yr, s, span): per line and grid sample (L x G), the weight of the line s above
// (a) and s below (b): 1 where their luma (|difference| smoothed over kCombSmooth samples, / span)
// is within kCombLo, 0 beyond kCombHi
void comb_weights(const std::vector<double>& Yr, size_t L, size_t G, size_t s, double span, dvec& a, dvec& b) {
  a.assign(L * G, 0.0);
  b.assign(L * G, 0.0);
  if (L <= s || !(span > 0)) return;
  // per row: |difference|, its running mean over kCombSmooth (scipy uniform_filter1d, nearest), the weight
  parallel_for(L - s, [&](size_t n) {
    std::vector<double> dv(G);
    for (size_t j = 0; j < G; ++j) dv[j] = std::fabs(Yr[(n + s) * G + j] - Yr[n * G + j]);
    const dmat row = [&] {
      dmat m(1, G);
      std::copy(dv.begin(), dv.end(), m.row(0));
      return ndi::uniform_filter1d(m, kCombSmooth, 1, ndi::Mode::Nearest);
    }();
    for (size_t j = 0; j < G; ++j) {
      const double w = std::min(std::max((kCombHi - row(0, j) / span) / (kCombHi - kCombLo), 0.0), 1.0);
      a[(n + s) * G + j] = w;
      b[n * G + j] = w;
    }
  });
}

// python _comb(Cx, a, b, s): Cx + (a (Cx[n-s] - Cx) + b (Cx[n+s] - Cx)) / (2 max(1, a + b))
void comb(const std::vector<std::complex<double>>& X, const dvec& a, const dvec& b, size_t L, size_t G, size_t s,
          std::vector<std::complex<double>>& out) {
  out.resize(X.size());
  parallel_for(L, [&](size_t n) {
    for (size_t j = 0; j < G; ++j) {
      const size_t i = n * G + j;
      const std::complex<double> up = n >= s ? X[i - s * G] - X[i] : std::complex<double>(0, 0);
      const std::complex<double> dn = n + s < L ? X[i + s * G] - X[i] : std::complex<double>(0, 0);
      out[i] = X[i] + (a[i] * up + b[i] * dn) / (2 * std::max(1.0, a[i] + b[i]));
    }
  });
}

// chroma()'s line-grid buffers (tens of MB), kept per thread between frames: allocating and zeroing
// them anew each frame cost more than the arithmetic
struct ChromaScratch {
  dvec R, Rw, Yr, ca, cb;
  std::vector<std::complex<double>> lo, Cx, Cw, tmp;
};
ChromaScratch& chroma_scratch() {
  thread_local ChromaScratch sc;
  return sc;
}

// python _chroma_median(A): 3x3 median at half the width, back to full width (linear)
dmat chroma_median(const dmat& A) {
  const size_t w = A.cols, hw = w / 2;
  dmat h(A.rows, hw);
  parallel_for(A.rows, [&](size_t r) {
    for (size_t c = 0; c < hw; ++c) h(r, c) = 0.5 * (A(r, 2 * c) + A(r, 2 * c + 1));
  });
  h = median3x3(h);
  dmat out(A.rows, w);
  const int64_t last = static_cast<int64_t>(hw) - 1;
  std::vector<int64_t> i0v(w), i1v(w);
  dvec frv(w);
  for (size_t c = 0; c < w; ++c) {
    const double x = static_cast<double>(c) / 2.0 - 0.25, fl = std::floor(x);
    i0v[c] = std::min(std::max<int64_t>(static_cast<int64_t>(fl), 0), last);
    i1v[c] = std::min<int64_t>(i0v[c] + 1, last);
    frv[c] = std::min(std::max(x - fl, 0.0), 1.0);
  }
  parallel_for(A.rows, [&](size_t r) {
    for (size_t c = 0; c < w; ++c) out(r, c) = h(r, static_cast<size_t>(i0v[c])) * (1 - frv[c]) + h(r, static_cast<size_t>(i1v[c])) * frv[c];
  });
  return out;
}

// The block's slices as Channelizer::slice, without its one serial full-length FFT: P (4 or 2) polyphase FFTs of L / P
// in parallel, then only the slice's bins combined, X[i] = sum_p e^{-2 pi j p i / L} Y_p[i mod L/P] (twiddles and sums
// in double): the same bins (float rounding apart), ~4x less serial work (61.44 MSps, 2 M samples: 25 -> ~6 ms)
class PolySlicer {
 public:
  PolySlicer(const cf* x, size_t L, double fs, double fc) : fs_(fs), fc_(fc), L_(L) {
    P_ = L % 4 == 0 ? 4 : (L % 2 == 0 ? 2 : 1);
    Q_ = L / P_;
    Y_.resize(P_);
    parallel_for(P_, [&](size_t p) {
      cfvec v(Q_);
      for (size_t q = 0; q < Q_; ++q) v[q] = x[q * P_ + p];
      Y_[p] = fft::fft(v);
    });
    val_ = 1.0 / (static_cast<double>(L_) * (1.0 / fs));   // fftfreq's step: f(k) = k val, as numpy
  }
  // select_bins(fftfreq(L, 1/fs), f_off, half_bw) without the L-long table (the same doubles: f(k) = k val)
  std::vector<size_t> select(double f_off, double half_bw) const {
    std::vector<size_t> out;
    const int64_t L = static_cast<int64_t>(L_);
    if (L == 0 || !(half_bw >= 0)) return out;
    const int64_t N = (L - 1) / 2 + 1, kmin = -(L / 2), kmax = N - 1;
    auto in = [&](int64_t k) { return std::fabs(static_cast<double>(k) * val_ - f_off) <= half_bw; };
    const double df = L > 1 ? val_ : 1.0;   // f[1] - f[0]
    double kc_d = std::nearbyint(f_off / df);
    if (!std::isfinite(kc_d)) return out;
    kc_d = std::clamp(kc_d, static_cast<double>(kmin), static_cast<double>(kmax));
    const auto kc = static_cast<int64_t>(kc_d);
    int64_t start = kmax + 1;
    for (int64_t d : {0, -1, 1, -2, 2}) {
      const int64_t k = kc + d;
      if (k >= kmin && k <= kmax && in(k)) {
        start = k;
        break;
      }
    }
    if (start > kmax) return out;
    int64_t lo = start, hi = start;
    while (lo - 1 >= kmin && in(lo - 1)) --lo;
    while (hi + 1 <= kmax && in(hi + 1)) ++hi;
    for (int64_t k = std::max<int64_t>(lo, 0); k <= hi; ++k) out.push_back(static_cast<size_t>(k));
    for (int64_t k = lo; k <= std::min<int64_t>(hi, -1); ++k) out.push_back(static_cast<size_t>(k + L));
    return out;
  }
  Channelizer::Slice slice(double f_center_abs, double half_bw, double out_fs) const {
    const double f_off = f_center_abs - fc_;
    const int64_t M = std::max<int64_t>(16, py_round_int(static_cast<double>(L_) * out_fs / fs_));
    const std::vector<size_t> sel = select(f_off, half_bw);
    const int64_t k0 = py_round_int(f_off / fs_ * static_cast<double>(L_));
    const int64_t L = static_cast<int64_t>(L_);
    cfvec Y(static_cast<size_t>(M), cf(0.f, 0.f));
    constexpr size_t B = 4096;
    const double w0 = -2.0 * M_PI / static_cast<double>(L_);
    parallel_for((sel.size() + B - 1) / B, [&](size_t blk) {
      const size_t a = blk * B, e = std::min(sel.size(), a + B);
      std::complex<double> w1(1, 0), st = std::polar(1.0, w0);
      size_t prev = 0;
      for (size_t t = a; t < e; ++t) {
        const size_t i = sel[t];
        if (t == a || i != prev + 1) w1 = std::polar(1.0, w0 * static_cast<double>(i));   // exact restart
        else w1 *= st;
        prev = i;
        const size_t qi = i % Q_;
        std::complex<double> acc(Y_[0][qi].real(), Y_[0][qi].imag()), wp = w1;
        for (size_t p = 1; p < P_; ++p) {
          acc += wp * std::complex<double>(Y_[p][qi].real(), Y_[p][qi].imag());
          wp *= w1;
        }
        const int64_t k = static_cast<int64_t>(i) > L / 2 ? static_cast<int64_t>(i) - L : static_cast<int64_t>(i);
        int64_t j = (k - k0) % M;
        if (j < 0) j += M;
        Y[static_cast<size_t>(j)] = cf(static_cast<float>(acc.real()), static_cast<float>(acc.imag()));
      }
    });
    Channelizer::Slice s;
    s.y = fft::ifft(Y);
    const float sc = static_cast<float>(static_cast<double>(M) / static_cast<double>(L_));
    for (auto& v : s.y) v = cf(v.real() * sc, v.imag() * sc);
    s.fs = static_cast<double>(M) * fs_ / static_cast<double>(L_);
    return s;
  }

 private:
  double fs_, fc_;
  size_t L_, P_, Q_;
  std::vector<cfvec> Y_;
  double val_ = 1.0;
};


// python _field_detail: how much picture a noisy frame holds -- the correlation of the two fields' detail (each line
// minus its own mean, smoothed over 8 samples, scipy uniform_filter1d nearest) on the frame rows they share, the best of
// the pairing and its +-1 line neighbours; nullopt without two fields
std::optional<double> field_detail(const dmat& ras, const std::vector<int64_t>& pri, const std::vector<int64_t>& sec) {
  const int64_t R = static_cast<int64_t>(ras.rows);
  const size_t W = ras.cols;
  auto detail = [&](int64_t r, std::vector<double>& out) {   // smoothed (window i-4 .. i+3), minus its mean
    const double* x = ras.row(static_cast<size_t>(r));
    const int64_t n = static_cast<int64_t>(W);
    double m = 0;
    for (int64_t c = 0; c < n; ++c) {
      double acc = 0;
      for (int64_t q = c - 4; q <= c + 3; ++q) acc += x[std::min(std::max<int64_t>(q, 0), n - 1)];
      out[static_cast<size_t>(c)] = acc / 8.0;
      m += out[static_cast<size_t>(c)];
    }
    m /= static_cast<double>(n);
    for (auto& v : out) v -= m;
  };
  std::optional<double> best;
  std::vector<double> A(W), B(W);
  for (int k = -1; k <= 1; ++k) {
    std::vector<std::pair<int64_t, int64_t>> rows;
    for (size_t j = 0; j < pri.size() && j < sec.size(); ++j) {
      const int64_t p = pri[j], sk = sec[j] + k;
      if (p >= 0 && sec[j] >= 0 && sk >= 0 && sk < R && p < R) rows.emplace_back(p, sk);
    }
    if (rows.size() < 50) continue;
    double ab = 0, aa = 0, bb = 0;
    for (const auto& [p, sk] : rows) {
      detail(p, A);
      detail(sk, B);
      for (size_t c = 0; c < W; ++c) {
        ab += A[c] * B[c];
        aa += A[c] * A[c];
        bb += B[c] * B[c];
      }
    }
    const double den = std::sqrt(aa * bb);
    if (den > 0) {
      const double c = ab / den;
      best = best ? std::max(*best, c) : c;
    }
  }
  return best;
}

}  // namespace

const VideoStandard& video_standard(const std::string& s) {
  static const VideoStandard ntsc{10.9, 52.6, 8.0, 9.2, 240, 15734.264, 525, 18, 6};
  static const VideoStandard pal{10.2, 53.0, 8.5, 10.0, 288, 15625.0, 625, 22, 5};
  return s == "pal" ? pal : ntsc;
}

std::shared_ptr<Image> VideoFrame::to_image() const {
  auto im = std::make_shared<Image>();
  im->rows = rows;
  im->cols = cols;
  im->pixels.assign(image.begin(), image.end());
  return im;
}

FieldDemodulator::FieldDemodulator(double center_hz, double line_rate_hz, const std::string& standard,
                                   std::optional<double> sync_hz, std::optional<double> bw_hz,
                                   const std::string& polarity, bool color) {
  sync_w_ = kSyncWUs * 1e-6;
  std::string s = standard;
  std::transform(s.begin(), s.end(), s.begin(), ::tolower);
  std_ = s == "pal" ? "pal" : "ntsc";
  pic_w_ = (std_ == "pal" ? kPicWPalUs : kPicWNtscUs) * 1e-6;
  p_ = video_standard(std_);
  center_hz_ = center_hz;
  sync_hz_ = sync_hz ? *sync_hz : center_hz;
  const double bw = (bw_hz && *bw_hz != 0) ? *bw_hz : 12e6;
  own_hb_ = std::max(bw / 2, std::fabs(sync_hz_ - center_hz_));   // the VTX's own edge
  half_bw_ = own_hb_ + kBandMargin;
  rate0_ = rate_ = line_rate_hz;
  polarity_ = polarity == "sync_high" ? -1.0 : 1.0;
  color_ = color;
}

FieldDemodulator FieldDemodulator::from_fields(const Json& f) {
  auto num = [&](const char* k) -> std::optional<double> {
    if (!f.contains(k) || !f[k].is_number()) return std::nullopt;
    const double v = f[k].get<double>();
    return v != 0 ? std::optional<double>(v) : std::nullopt;   // python: `if f.get(k)` (truthy)
  };
  const auto bw = num("bw_mhz");
  const auto st = num("sync_tip_mhz");
  return FieldDemodulator(f.at("center_mhz").get<double>() * 1e6, f.at("line_rate_hz").get<double>(),
                          f.contains("standard") && f["standard"].is_string() ? f["standard"].get<std::string>() : "ntsc",
                          st ? std::optional<double>(*st * 1e6) : std::nullopt,
                          bw ? std::optional<double>(*bw * 1e6) : std::nullopt,
                          f.contains("polarity") && f["polarity"].is_string() ? f["polarity"].get<std::string>()
                                                                               : "sync_low");
}

FieldDemodulator FieldDemodulator::from_emission(const Emission& e) {
  Json f = e.features;
  if (!f.contains("center_mhz") || f["center_mhz"].is_null()) f["center_mhz"] = e.center_mhz;
  return from_fields(f);
}

bool FieldDemodulator::in_band(double fs, double fc) const { return std::fabs(center_hz_ - fc) + 2e6 < fs / 2; }

std::optional<VideoFrame> FieldDemodulator::process(const cfvec& iq, double fs, double fc, const Channelizer* chp) {
  if (!in_band(fs, fc)) return std::nullopt;
  const double hb = std::min(half_bw_, fs / 2 - std::fabs(center_hz_ - fc));
  std::unique_ptr<PolySlicer> own;
  size_t nblk = iq.size();
  if (!chp) {   // the block trimmed to a fast FFT length (python _fast_len_below: <= 1 % shorter)
    for (size_t m = nblk; static_cast<double>(m) > 0.99 * static_cast<double>(iq.size()); --m)
      if (sig::next_fast_len(m, false) == m) {
        nblk = m;
        break;
      }
    own = std::make_unique<PolySlicer>(iq.data(), nblk, fs, fc);
  }
  auto slice = [&](double c, double h, double o) { return chp ? chp->slice(c, h, o) : own->slice(c, h, o); };
  const float pol = static_cast<float>(polarity_);
  // python _fast_fs: the slice rate at or above the wanted one whose length has small prime factors only
  const double L = static_cast<double>(nblk);
  auto fast_fs = [&](double want) {
    const size_t M = sig::next_fast_len(std::max<size_t>(16, static_cast<size_t>(py_round_int(L * want / fs))), false);
    return static_cast<double>(M) * fs / L;
  };
  Channelizer::Slice sl = slice(center_hz_, hb, fast_fs(std::min(fs, std::max(2.4 * hb, 8e6))));
  const bool pal = std_ == "pal";
  cfvec y_raw = sl.y;   // the slice as received (python y_raw): NTSC chroma, a weak block's line clock
  double ofs = sl.fs;
  std::vector<uint8_t> hit = find_hits(sl.y, ofs);   // interference bursts (Wi-Fi on the channel)
  auto eq = cma_eq(sl.y, &hit);   // multipath (python EQ)
  fvec dw = discriminate_weighted(sl.y, ofs, pol);
  fvec d = lowpass_f(dw, ofs, 4.8e6, 31);
  const auto [lo_e, hi_e] = guard_edges(sl.y, ofs, hb, &hit);
  if (lo_e > -hb || hi_e < hb) {   // a strong neighbour at a band edge: cut that side
    const double c2 = center_hz_ + (lo_e + hi_e) / 2, hb2 = (hi_e - lo_e) / 2;
    sl = slice(c2, hb2, fast_fs(std::min(fs, std::max(2.4 * hb2, 8e6))));
    y_raw = sl.y;
    ofs = sl.fs;
    hit = find_hits(sl.y, ofs);
    eq = cma_eq(sl.y, &hit);
    dw = discriminate_weighted(sl.y, ofs, pol);
    d = lowpass_f(dw, ofs, 4.8e6, 31);
  }
  hit_.clear();   // per discriminator sample: either of its two slice samples hit
  if (!hit.empty()) {
    hit_.resize(hit.size() - 1);
    for (size_t i = 0; i + 1 < hit.size(); ++i) hit_[i] = hit[i] | hit[i + 1];
  }
  // colour's inputs (python d0 and dw, low-passed to 5.8 MHz) do not depend on raster(): computed meanwhile on another
  // thread, unless an interference burst must first be refilled (that needs raster()'s line clock)
  const double cut = std::min(5.8e6, 0.45 * ofs);
  auto chroma_in = [&, pal] {
    // chroma from the plain discriminator (the weighted one's short filter attenuates the subcarrier); luma from
    // the weighted one; 5.8 MHz keeps the chroma, drops the audio. NTSC chroma from the slice as received: the
    // equaliser's residual response puts phase errors on the subcarrier that NTSC shows as hue; PAL's delay line
    // cancels them (python d0)
    return std::make_pair(lowpass_f(conceal(discriminate_plain(pal ? sl.y : y_raw, ofs, pol), ofs), ofs, cut, 95),
                          lowpass_f(conceal(dw, ofs), ofs, cut, 95));
  };
  std::future<std::pair<fvec, fvec>> pre;
  if (color_ && hit_.empty()) pre = std::async(std::launch::async, chroma_in);
  auto fr = raster(d, ofs, &dw, eq.second ? &y_raw : nullptr);
  if (!fr) return std::nullopt;
  fr->meta["standard"] = std_;
  fr->meta["center_mhz"] = py_round(center_hz_ / 1e6, 3);
  fr->meta["band_mhz"] = Json::array({py_round(lo_e / 1e6, 2), py_round(hi_e / 1e6, 2)});
  fr->meta["eq_db"] = py_round(eq.first, 1);
  fr->meta["equalized"] = eq.second;
  if (color_) {
    const auto in = pre.valid() ? pre.get() : chroma_in();
    chroma(in.first, ofs, *fr, &in.second, !pal && eq.second);
  }
  // rows a long burst took from both fields: the last frame's (python process)
  if (!hold_.empty() && !last_img_.empty() && last_img_.size() == fr->image.size() && hold_.size() == fr->rows) {
    const size_t W = fr->cols;
    int64_t nheld = 0;
    for (size_t r = 0; r < fr->rows; ++r) {
      if (!hold_[r]) continue;
      ++nheld;
      std::copy(last_img_.begin() + r * W, last_img_.begin() + (r + 1) * W, fr->image.begin() + r * W);
      if (!fr->rgb.empty())
        for (size_t c = 0; c < W; ++c)
          for (size_t q = 0; q < 3; ++q)
            fr->rgb[(r * W + c) * 3 + q] = last_rgb_.empty() ? last_img_[r * W + c] : last_rgb_[(r * W + c) * 3 + q];
    }
    fr->meta["held_rows"] = nheld;
  }
  no_picture(*fr);
  return fr;
}

// python _no_picture: a frame with no picture (picture_score below kNoPicture) -> the last frame, up to kHoldMax in a
// row (held_frame true), else its noise at kNoPictureDim contrast about its mean; a picture is kept as the last one
void FieldDemodulator::no_picture(VideoFrame& fr) {
  const bool none = fr.meta.contains("picture_score") && fr.meta["picture_score"].get<double>() < kNoPicture;
  if (!none) {
    held_ = 0;
    last_img_ = fr.image;
    last_rgb_ = fr.rgb;
    return;
  }
  if (!last_img_.empty() && last_img_.size() == fr.image.size() && held_ < kHoldMax) {
    ++held_;
    fr.meta["held_frame"] = true;
    fr.image = last_img_;
    fr.rgb = last_rgb_;
    return;
  }
  auto calm = [](std::vector<uint8_t>& a) {
    if (a.empty()) return;
    double s = 0;
    for (uint8_t v : a) s += v;
    const float m = static_cast<float>(s / static_cast<double>(a.size()));
    for (auto& v : a) v = static_cast<uint8_t>(m + kNoPictureDim * (static_cast<float>(v) - m));
  };
  calm(fr.image);
  calm(fr.rgb);
  fr.meta["held_frame"] = false;
}

// python _guard_edges: band edges (Hz from the VTX centre) clear of a strong neighbour
std::pair<double, double> FieldDemodulator::guard_edges(const cfvec& y, double ofs, double hb,
                                                        const std::vector<uint8_t>* hit) const {
  constexpr size_t n = 64;
  size_t m = y.size() / n;
  const double g0 = std::max(kGuardInHz, own_hb_);
  if (hb <= g0 || m < 64) return {-hb, hb};
  const dvec hw = np::hanning(n);
  std::vector<float> win(hw.begin(), hw.end());
  dvec f(n);
  for (size_t k = 0; k < n; ++k) f[k] = (static_cast<double>(k) - static_cast<double>(n / 2)) * ofs / n;
  dmat P(m, n);
  parallel_for((m + 1023) / 1024, [&](size_t blk) {   // 1024 frames per batched FFT call
    const size_t i0 = blk * 1024, i1 = std::min(m, (blk + 1) * 1024);
    cfvec fr((i1 - i0) * n);
    for (size_t i = i0; i < i1; ++i)
      for (size_t k = 0; k < n; ++k) fr[(i - i0) * n + k] = y[i * n + k] * win[k];
    fft::c2c_rows(fr.data(), i1 - i0, n, true);
    for (size_t i = i0; i < i1; ++i)
      for (size_t k = 0; k < n; ++k) {   // fftshift
        const cf v = fr[(i - i0) * n + (k + n / 2) % n];
        const double a = std::abs(v);
        P(i, k) = a * a;
      }
  });
  std::vector<size_t> kept;   // frames used (for the noise floor)
  if (hit && !hit->empty()) {   // frames in an interference burst: left out
    size_t o = 0;
    for (size_t i = 0; i < m; ++i) {
      bool any = false;
      for (size_t k = 0; k < n && !any; ++k) any = (*hit)[i * n + k];
      if (any) continue;
      kept.push_back(i);
      if (o != i)
        for (size_t k = 0; k < n; ++k) P(o, k) = P(i, k);
      ++o;
    }
    if (o < 64) return {-hb, hb};
    m = o;
  }
  dvec Pm(n, 0.0);
  for (size_t i = 0; i < m; ++i)
    for (size_t k = 0; k < n; ++k) Pm[k] += P(i, k);
  dvec corev;
  for (size_t k = 0; k < n; ++k)
    if (std::fabs(f[k]) < 4e6) corev.push_back(Pm[k] / static_cast<double>(m));
  const double core = np::median(corev);
  // the noise floor per bin (python): the slice's noise power from the envelope's moments (M2M4, an FM VTX is
  // constant-envelope), x the window's energy
  double floor_p;
  {
    const size_t nf = kept.empty() ? m : kept.size();
    double s2 = 0, s4 = 0;
    for (size_t ii = 0; ii < nf; ++ii) {
      const size_t i = kept.empty() ? ii : kept[ii];
      for (size_t k = 0; k < n; ++k) {
        const float a = std::abs(y[i * n + k]);
        const float a2 = a * a;
        s2 += a2;
        s4 += static_cast<double>(a2) * a2;
      }
    }
    const double p2 = s2 / static_cast<double>(nf * n), p4 = s4 / static_cast<double>(nf * n);
    double ew = 0;
    for (float v : win) ew += static_cast<double>(v) * v;
    floor_p = (p2 - std::sqrt(std::max(2 * p2 * p2 - p4, 0.0))) * ew;
  }
  const double fthr = floor_p * std::pow(10.0, kGuardFloorDb / 10);
  // where the VTX is in each frame: its strongest bin inside its own band
  std::vector<size_t> inb;
  for (size_t k = 0; k < n; ++k)
    if (std::fabs(f[k]) < own_hb_) inb.push_back(k);
  dvec fm(m);
  for (size_t i = 0; i < m; ++i) {
    size_t best = inb[0];
    for (size_t k : inb)
      if (P(i, k) > P(i, best)) best = k;
    fm[i] = f[best];
  }
  const double q_lo = np::percentile(fm, 100 * kGuardQ), q_hi = np::percentile(fm, 100 * (1 - kGuardQ));
  const double thr = core * std::pow(10.0, -kGuardDb / 10);
  double out[2];
  for (int s = 0; s < 2; ++s) {
    const double sgn = s == 0 ? -1.0 : 1.0;
    dvec Pz(n, 0.0);
    size_t cnt = 0;
    for (size_t i = 0; i < m; ++i) {
      const bool far = sgn < 0 ? fm[i] >= q_hi : fm[i] <= q_lo;
      if (!far) continue;
      ++cnt;
      for (size_t k = 0; k < n; ++k) Pz[k] += P(i, k);
    }
    double e = hb, fmin = std::numeric_limits<double>::infinity();
    for (size_t k = 0; k < n; ++k) {
      const double sf = sgn * f[k];
      const double pz = Pz[k] / static_cast<double>(std::max<size_t>(cnt, 1));
      if (sf >= g0 && sf <= hb && pz > thr && (pz > fthr || pz > core)) fmin = std::min(fmin, sf);
    }
    if (std::isfinite(fmin)) e = std::max(fmin - 0.3e6, g0);
    out[s] = sgn * e;
  }
  return {out[0], out[1]};
}

// python _sync_rise: the block's folded line (per-sample median over the lines), the step up from the sync tip into
// the back porch (1 us windows, 3.5-7 us) -> (its time after t0 (s), sync-tip noise / sync depth, the step out of the
// porch into the picture (8-12.5 us) if PIC_STEP of the depth), or nullopt
std::optional<FieldDemodulator::Rise> FieldDemodulator::sync_rise(const fvec& d, double ofs, double t0, double T) const {
  const int64_t n_lines = static_cast<int64_t>((static_cast<double>(d.size()) / ofs - t0) / T) - 1;
  const int64_t a = py_round_int(1e-6 * ofs);
  const int64_t lo = static_cast<int64_t>(1.5e-6 * ofs), hi = static_cast<int64_t>(std::ceil(13.0e-6 * ofs));
  if (n_lines < 20 || a < 2) return std::nullopt;
  const int64_t N = static_cast<int64_t>(d.size());
  std::vector<int64_t> i0s;
  std::vector<float> frs;
  for (int64_t l = 0; l < n_lines; ++l) {
    const double tl = (t0 + static_cast<double>(l) * T) * ofs;
    const int64_t i0 = static_cast<int64_t>(std::floor(tl));
    if (i0 + lo >= 0 && i0 + hi + 1 < N) {
      i0s.push_back(i0);
      frs.push_back(static_cast<float>(tl - static_cast<double>(i0)));
    }
  }
  const size_t R = i0s.size(), C = static_cast<size_t>(hi - lo + 1);
  if (R < 20) return std::nullopt;
  std::vector<float> x(R * C);
  for (size_t r = 0; r < R; ++r) {
    const float f = frs[r], g = 1 - f;
    const float* src = d.data() + i0s[r] + lo;
    for (size_t q = 0; q < C; ++q) x[r * C + q] = src[q] * g + src[q + 1] * f;
  }
  dvec p(C);
  parallel_for(C, [&](size_t q) {
    std::vector<float> col(R);
    for (size_t r = 0; r < R; ++r) col[r] = x[r * C + q];
    p[q] = static_cast<double>(np::median_inplace(col.data(), R));
  });
  dvec c(C + 1, 0.0);
  for (size_t q = 0; q < C; ++q) c[q + 1] = c[q] + p[q];
  const int64_t j0 = std::max<int64_t>(a, static_cast<int64_t>(3.5e-6 * ofs) - lo);
  const int64_t j1 = std::min<int64_t>(static_cast<int64_t>(C) - a, static_cast<int64_t>(7.0e-6 * ofs) - lo);
  if (j1 - j0 < 3) return std::nullopt;
  dvec m(static_cast<size_t>(j1 - j0));
  for (int64_t j = j0; j < j1; ++j) m[j - j0] = (c[j + a] - c[j]) - (c[j] - c[j - a]);
  const int64_t q = std::clamp<int64_t>(static_cast<int64_t>(np::argmax(m.data(), m.size())), 1,
                                        static_cast<int64_t>(m.size()) - 2);
  const double y0 = m[q - 1], y1 = m[q], y2 = m[q + 1], den = y0 - 2 * y1 + y2;
  const double frac = den < 0 ? 0.5 * (y0 - y2) / den : 0.0;
  const size_t nt = static_cast<size_t>(2.0e-6 * ofs);   // 1.5-3.5 us: the sync tip
  const size_t b0 = static_cast<size_t>(static_cast<int64_t>(6.5e-6 * ofs) - lo);
  const size_t b1 = static_cast<size_t>(static_cast<int64_t>(7.5e-6 * ofs) - lo);
  if (nt < 2 || b1 <= b0 || b1 > C) return std::nullopt;
  const double bp = np::median(p.data() + b0, b1 - b0);
  std::vector<float> tip(R * nt), dev(R * nt);
  for (size_t r = 0; r < R; ++r) std::copy(x.begin() + r * C, x.begin() + r * C + nt, tip.begin() + r * nt);
  for (size_t r = 0; r < R; ++r) {
    std::vector<float> row(tip.begin() + r * nt, tip.begin() + (r + 1) * nt);
    const float md = np::median_inplace(row.data(), nt);
    for (size_t u = 0; u < nt; ++u) dev[r * nt + u] = std::fabs(tip[r * nt + u] - md);
  }
  const double depth = bp - static_cast<double>(np::median_inplace(tip.data(), tip.size()));
  if (!(depth > 0)) return std::nullopt;
  const double sn = 1.4826 * static_cast<double>(np::median_inplace(dev.data(), dev.size()));
  Rise out{(static_cast<double>(j0 + q) + frac + static_cast<double>(lo)) / ofs, sn / depth, std::nullopt};
  const int64_t k0 = static_cast<int64_t>(8.0e-6 * ofs) - lo;   // the step out of the back porch into the picture
  const int64_t k1 = std::min<int64_t>(static_cast<int64_t>(C) - a, static_cast<int64_t>(12.5e-6 * ofs) - lo);
  if (k1 - k0 >= 3) {
    dvec m2(static_cast<size_t>(k1 - k0));
    for (int64_t j = k0; j < k1; ++j) m2[j - k0] = (c[j + a] - c[j]) - (c[j] - c[j - a]);
    const int64_t q2 = std::clamp<int64_t>(static_cast<int64_t>(np::argmax(m2.data(), m2.size())), 1,
                                           static_cast<int64_t>(m2.size()) - 2);
    if (m2[q2] > kPicStep * depth * static_cast<double>(a)) {
      const double z0 = m2[q2 - 1], z1 = m2[q2], z2 = m2[q2 + 1], dz = z0 - 2 * z1 + z2;
      out.pw = (static_cast<double>(k0 + q2) + (dz < 0 ? 0.5 * (z0 - z2) / dz : 0.0) + static_cast<double>(lo)) / ofs;
    }
  }
  return out;
}

// python _blank_fit: a weak block's line-start shift from its folded line (per-sample median over the lines), the
// profile a - b box(tau, tau + sw) - c box(tau, tau + pw) (b, c >= 0, or b = 0 if the sync reads above the porch;
// least squares, sub-sample peak) over +-kBlankSpanUs, or nullopt. Far below the FM threshold the sync tip is pulled
// up to the back porch: sync and porch read as one low, and the sync trailing edge found is the porch's
std::optional<double> FieldDemodulator::blank_fit(const fvec& d, double ofs, double t0, double T, double sw,
                                                  double pw) {
  const double span = kBlankSpanUs * 1e-6;
  const int64_t n_lines = static_cast<int64_t>((static_cast<double>(d.size()) / ofs - t0) / T) - 1;
  const int64_t lo = static_cast<int64_t>(std::floor(-(span + 3e-6) * ofs));
  const int64_t hi = static_cast<int64_t>(std::ceil((span + pw + 3e-6) * ofs));
  const int64_t n1 = py_round_int(sw * ofs), n2 = py_round_int(pw * ofs);
  if (n_lines < 20 || n1 < 2 || n2 <= n1) return std::nullopt;
  const int64_t Nd = static_cast<int64_t>(d.size());
  std::vector<int64_t> i0s;
  std::vector<float> frs;
  for (int64_t l = 0; l < n_lines; ++l) {
    const double tl = (t0 + static_cast<double>(l) * T) * ofs;
    const int64_t i0 = static_cast<int64_t>(std::floor(tl));
    if (i0 + lo >= 0 && i0 + hi + 1 < Nd) {
      i0s.push_back(i0);
      frs.push_back(static_cast<float>(tl - static_cast<double>(i0)));
    }
  }
  const size_t R = i0s.size(), C = static_cast<size_t>(hi - lo + 1);
  if (R < 20) return std::nullopt;
  dvec p(C);
  parallel_for(C, [&](size_t q) {
    std::vector<float> col(R);
    for (size_t r = 0; r < R; ++r) {
      const float f = frs[r];
      const float* src = d.data() + i0s[r] + lo + static_cast<int64_t>(q);
      col[r] = src[0] * (1 - f) + src[1] * f;
    }
    p[q] = static_cast<double>(np::median_inplace(col.data(), R));
  });
  const double N = static_cast<double>(C), f1 = static_cast<double>(n1), f2 = static_cast<double>(n2);
  dvec c(C + 1, 0.0);
  for (size_t q = 0; q < C; ++q) c[q + 1] = c[q] + p[q];
  // normal equations of [1, -box1, -box2] (box1 inside box2): the same for every shift, solved once (Cramer)
  const double G[3][3] = {{N, -f1, -f2}, {-f1, f1, f1}, {-f2, f1, f2}};
  const double det = G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1]) - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0]) +
                     G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0]);
  const double det2 = N * f2 - f2 * f2;
  if (det == 0 || det2 == 0) return std::nullopt;
  double Gi[3][3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      const int r0 = (j + 1) % 3, r1 = (j + 2) % 3, c0 = (i + 1) % 3, c1 = (i + 2) % 3;
      Gi[i][j] = (G[r0][c0] * G[r1][c1] - G[r0][c1] * G[r1][c0]) / det;
    }
  const int64_t s0 = std::max<int64_t>(static_cast<int64_t>(std::ceil(-span * ofs)) - lo, 0);
  const int64_t s1 = std::min<int64_t>(static_cast<int64_t>(span * ofs) - lo, static_cast<int64_t>(C) - n2 + 1);
  if (s1 - s0 < 3) return std::nullopt;
  const double ninf = -std::numeric_limits<double>::infinity();
  dvec sc(static_cast<size_t>(s1 - s0), ninf);
  for (int64_t s = s0; s < s1; ++s) {
    const double r[3] = {c[C], c[s] - c[s + n1], c[s] - c[s + n2]};
    double th[3];
    for (int i = 0; i < 3; ++i) th[i] = Gi[i][0] * r[0] + Gi[i][1] * r[1] + Gi[i][2] * r[2];
    double v = ninf;
    if (th[1] >= 0 && th[2] >= 0) v = th[0] * r[0] + th[1] * r[1] + th[2] * r[2];
    if (th[1] < 0) {   // a sync pulled above the porch: blanking only
      const double a2 = (f2 * r[0] + f2 * r[2]) / det2, c2 = (f2 * r[0] + N * r[2]) / det2;
      if (c2 >= 0) v = a2 * r[0] + c2 * r[2];
    }
    sc[static_cast<size_t>(s - s0)] = v;
  }
  const size_t q = np::argmax(sc.data(), sc.size());
  if (!std::isfinite(sc[q])) return std::nullopt;
  double frac = 0.0;
  if (q > 0 && q + 1 < sc.size() && std::isfinite(sc[q - 1]) && std::isfinite(sc[q + 1])) {
    const double y0 = sc[q - 1], y1 = sc[q], y2 = sc[q + 1], den = y0 - 2 * y1 + y2;
    if (den < 0) frac = 0.5 * (y0 - y2) / den;
  }
  return (static_cast<double>(s0 + static_cast<int64_t>(q)) + frac + static_cast<double>(lo)) / ofs;
}

// python _noisy_luma: luma rows [.., kVideoWidth] below the FM threshold: low-passed to kNoisyLumaHz along the line
// (scipy convolve1d, mode nearest), then a med x med median
dmat FieldDemodulator::noisy_luma(const dmat& A, int med) const {
  const double px = kVideoWidth / (p_.active_len_us * 1e-6);
  const dvec h = sig::firwin(kNoisyLumaTaps, std::min(kNoisyLumaHz / (px / 2), 0.99));
  const dmat B = ndi::convolve1d(A, h, 1, ndi::Mode::Nearest);
  return med == 5 ? median5x5(B) : median3x3(B);
}

// python _clock: the line clock of d: sync phase from the fold at the detector's rate, then every line's own sync edge
// (an H-PLL over the block), weighted against the detector's rate; the folded sync trailing edge
FieldDemodulator::Clock FieldDemodulator::clock(const fvec& d, double ofs) const {
  const size_t k = std::max<size_t>(static_cast<size_t>(std::floor(ofs / 4e6)), 1);   // coarse copy (~4 MSps)
  fvec dc(d.size() / k);
  for (size_t i = 0; i < dc.size(); ++i) dc[i] = np::mean(d.data() + i * k, k);
  const int nbf = 512;
  Clock ck;
  ck.T = 1 / rate0_;
  const dvec prof = fold_f(dc, ofs / static_cast<double>(k), rate0_, nbf);
  const int w = std::max<int>(static_cast<int>(py_round_int(4.7e-6 / ck.T * nbf)), 1);
  dvec ext(prof);
  ext.insert(ext.end(), prof.begin(), prof.begin() + w);
  const dvec box = np::convolve(ext, dvec(w, 1.0 / w), np::ConvMode::Valid);
  ck.t0 = static_cast<double>(np::argmin(box.data(), static_cast<size_t>(nbf))) / nbf * ck.T;
  for (int it = 0; it < 2; ++it) {
    ck.tm = edge_fit(d, ofs, ck.t0, ck.T);
    if (!ck.tm) break;
    ck.t0 = ck.tm->t0;
    ck.T = ck.tm->T;
  }
  if (ck.tm) {
    prior_blend(ck.t0, ck.T, ck.tm->se, static_cast<double>(d.size()) / ofs, ck.tm->jitter_us);
    ck.rz = sync_rise(d, ofs, ck.t0, ck.T);
  }
  return ck;
}

std::optional<VideoFrame> FieldDemodulator::raster(const fvec& d_in, double ofs, const fvec* dw, const cfvec* yk) {
  const double T_nom = 1 / rate_;
  if (static_cast<double>(d_in.size()) / ofs < 4 * T_nom) return std::nullopt;
  const size_t k = std::max<size_t>(static_cast<size_t>(std::floor(ofs / 4e6)), 1);
  const double cfs = ofs / static_cast<double>(k);
  const int nbf = 512;
  Clock ck = clock(d_in, ofs);
  fvec dkbuf;   // the line clock's discriminator: the slice before the equaliser, on a weak equalised block
  const fvec* dk = &d_in;
  if (yk && yk->size() == d_in.size() + 1 && (!ck.rz || ck.rz->gate >= kRiseGate)) {
    // far below the FM threshold the equaliser can pull the sync tip up to the back porch and bend the blanking
    dkbuf = lowpass_f(discriminate_weighted(*yk, ofs, static_cast<float>(polarity_)), ofs, 4.8e6, 31);
    dk = &dkbuf;
    ck = clock(dkbuf, ofs);
  }
  double t0 = ck.t0, T = ck.T;
  const std::optional<EdgeFit>& tm = ck.tm;
  if (const auto& rz = ck.rz) {
    if (rz->gate < kRiseGate) {
      sync_w_ = rz->t;
      if (rz->pw) pic_w_ = *rz->pw;
    } else {   // weak: the sync trailing edge if the whole blanking agrees, else the blanking (the sync at the porch)
      std::optional<double> tr;
      if (std::fabs(rz->t - sync_w_) < 1.5e-6) tr = t0 + rz->t - sync_w_;
      const auto bf = blank_fit(*dk, ofs, t0, T, sync_w_, pic_w_);
      if (!bf) {
        if (tr) t0 = *tr;
      } else if (tr && std::fabs(t0 + *bf - *tr) < kBlankAgreeUs * 1e-6) {
        t0 = *tr;
      } else {
        t0 += *bf;
        const auto r2 = sync_rise(*dk, ofs, t0, T);
        if (r2 && std::fabs(r2->t - sync_w_) < kBlankFineUs * 1e-6) t0 += r2->t - sync_w_;
      }
    }
  }
  fvec dc(d_in.size() / k);
  for (size_t i = 0; i < dc.size(); ++i) dc[i] = np::mean(d_in.data() + i * k, k);
  dvec prof;
  rate_ = 1 / T;
  clk_ = std::make_pair(t0, T);
  fvec dconc, dwconc;   // interference bursts refilled (the line clock known)
  const fvec* dsrc = &d_in;
  if (!hit_.empty() && hit_.size() == d_in.size()) {
    dconc = conceal(d_in, ofs);
    dsrc = &dconc;
    if (dw) {
      dwconc = conceal(*dw, ofs);
      dw = &dwconc;
    }
    for (size_t i = 0; i < dc.size(); ++i) dc[i] = np::mean(dconc.data() + i * k, k);
  }
  prof = fold_f(dc, cfs, rate_, nbf);
  dvec tip, porch;
  for (int i = 0; i < nbf; ++i) {
    const double ph_us =
        np::mod((static_cast<double>(i) + 0.5) / nbf * T - (t0 - static_cast<double>(k - 1) / 2 / ofs), T) * 1e6;
    if (ph_us > 0.8 && ph_us < 4.0) tip.push_back(prof[i]);
    if (ph_us > p_.porch_us0 && ph_us < p_.porch_us1) porch.push_back(prof[i]);
  }
  double sync = np::median(tip);
  double black = np::median(porch);
  const int64_t n_lines = static_cast<int64_t>((static_cast<double>((*dsrc).size()) / ofs - t0) / T) - 1;
  if (n_lines < 20) return std::nullopt;
  if (kLevelMedian) {   // python LEVEL_MEDIAN: median over every line's samples (FM clicks pull the fold's mean)
    auto level = [&](double a_us, double b_us, size_t n) {
      dvec uu(n);
      const double step = (b_us - a_us) / static_cast<double>(n - 1);   // np.linspace
      for (size_t q = 0; q < n; ++q) uu[q] = static_cast<double>(q) * step + a_us;
      uu[n - 1] = b_us;
      dvec v(static_cast<size_t>(n_lines) * n);
      parallel_for(static_cast<size_t>(n_lines), [&](size_t r) {
        const double nl = static_cast<double>(r) * T + t0;
        for (size_t q = 0; q < n; ++q) v[r * n + q] = interp_index(*dsrc, (nl + uu[q] * 1e-6) * ofs);
      });
      return np::median(v);
    };
    sync = level(0.8, 4.0, 16);
    black = level(p_.porch_us0, p_.porch_us1, 8);
  }
  // interference tones (drone DC-DC ripple on the VTX), removed before anything uses the levels
  const dvec tones = cancel_tones((*dsrc), ofs, t0, T);
  have_harm_ = false;
  harm_.clear();
  e1_.clear();
  fvec dclean;
  const fvec* dp = &(*dsrc);
  if (!tracks_.empty()) {
    track_phasors((*dsrc).size(), ofs);
    refine_tracks((*dsrc), ofs);
    harm_ = harmonics(dw ? *dw : (*dsrc), ofs, std::min(5.8e6, 0.45 * ofs));
    have_harm_ = true;
    const fvec model = tone_synth(ofs, harm_, 31, 4.8e6);
    dclean.resize((*dsrc).size());
    for (size_t i = 0; i < (*dsrc).size(); ++i) dclean[i] = (*dsrc)[i] - model[i];
    dp = &dclean;
  }
  const fvec& d = *dp;
  dvec u(kVideoWidth);
  for (int j = 0; j < kVideoWidth; ++j) u[j] = (p_.active_us0 + j * (p_.active_len_us / kVideoWidth)) * 1e-6;
  dmat ras(static_cast<size_t>(n_lines), kVideoWidth);
  parallel_for(static_cast<size_t>(n_lines), [&](size_t r) {
    const double base = t0 + static_cast<double>(r) * T;
    for (int c = 0; c < kVideoWidth; ++c) ras(r, c) = interp_index(d, (base + u[c]) * ofs);
  });
  auto runs = vbi_runs(d, ofs, t0, T, n_lines, black, sync);
  if (runs.empty() && dk != &d_in) {   // equalised, none found: from the clock's discriminator, its own levels
    auto level_k = [&](double a_us, double b_us, size_t n) {
      dvec uu(n);
      const double step = (b_us - a_us) / static_cast<double>(n - 1);   // np.linspace
      for (size_t q = 0; q < n; ++q) uu[q] = static_cast<double>(q) * step + a_us;
      uu[n - 1] = b_us;
      dvec v(static_cast<size_t>(n_lines) * n);
      for (size_t r = 0; r < static_cast<size_t>(n_lines); ++r) {
        const double nl = static_cast<double>(r) * T + t0;
        for (size_t q = 0; q < n; ++q) v[r * n + q] = interp_index(*dk, (nl + uu[q] * 1e-6) * ofs);
      }
      return np::median(v);
    };
    runs = vbi_runs(*dk, ofs, t0, T, n_lines, level_k(p_.porch_us0, p_.porch_us1, 8), level_k(0.8, 4.0, 16));
  }
  FrameMap fmap = frame_map(runs, n_lines, ck.rz && ck.rz->gate < kRiseGate);   // learnt on clean blocks only
  const std::vector<uint8_t> hl = hit_lines(ofs, t0, T, n_lines);
  hold_.clear();
  if (!hl.empty()) {   // hit lines: the other field's lines fill their rows
    for (auto* r : {&fmap.pri, &fmap.sec})
      for (auto& v : *r)
        if (v >= 0 && hl[static_cast<size_t>(std::min<int64_t>(v, n_lines - 1))]) v = -1;
    hold_ = long_gaps(fmap, 2 * static_cast<size_t>(p_.lines));
  }
  // noise: robust spread of the (flat) sync tip; above NOISY FM clicks dominate: 3x3 median
  const double noise = sync_noise(d, ofs, t0, T, n_lines);
  std::vector<uint8_t> usedf(static_cast<size_t>(n_lines), 0);
  for (int64_t v : fmap.pri)
    if (v >= 0) usedf[v] = 1;
  for (int64_t v : fmap.sec)
    if (v >= 0) usedf[v] = 1;
  auto white_of = [&](const dmat& f) {
    dvec pool;
    for (int64_t r = 0; r < n_lines; ++r)
      if (usedf[r]) pool.insert(pool.end(), f.row(r), f.row(r) + kVideoWidth);
    return pool.empty() ? std::numeric_limits<double>::quiet_NaN() : np::percentile(pool, 99.5);
  };
  double white = white_of(ras);
  if (!(white - black >= 1e3)) return std::nullopt;
  double rel = noise / (white - black);
  int med = 0;
  if (rel > kNoisy) {   // FM clicks (python _noisy_luma); they do not set white
    med = rel > kNoisyHard ? 5 : 3;
    ras = noisy_luma(ras, med);
    white = white_of(ras);
    if (!(white - black >= 1e3)) return std::nullopt;
    rel = noise / (white - black);
  }
  // levels as a TV: from the sync depth, unless the picture shows the sync is compressed
  const Chroma& C = chroma_standard(std_);
  const double depth = black - sync;
  double blk = black + C.black_per_sync * depth;
  double span = (C.white_per_sync - C.black_per_sync) * depth;
  const bool compressed = depth <= 0 || white - blk > kSyncCompressedMono * span;
  if (compressed) {
    blk = black;
    span = white - black;
    if (med && kNoisyWhitePct < 99.5) {   // noisy: residual clicks inflate the top percentile
      dvec pool;
      for (int64_t r = 0; r < n_lines; ++r)
        if (usedf[r]) pool.insert(pool.end(), ras.row(r), ras.row(r) + kVideoWidth);
      span = std::max((np::percentile(pool, kNoisyWhitePct) - black) / kNoisyWhiteQ, span / 2);
    }
  } else if (med && kNoisyWhite) {   // the sync tip is pulled toward the band centre more than the picture
    span = std::max(span, white - blk);
  }
  timing_ = Timing{t0, T, sync, black, white, fmap, rel, med};
  const std::optional<double> pic = med ? field_detail(ras, fmap.pri, fmap.sec) : std::nullopt;
  fmat L(static_cast<size_t>(n_lines), kVideoWidth);
  for (size_t i = 0; i < L.data.size(); ++i) L.data[i] = static_cast<float>((ras.data[i] - blk) / span);
  fmat img = weave(L, 0, fmap, 1);
  {   // edge-preserving luma noise reduction (python _guided(img, img, *LUMA_GF, (LUMA_GF_K rel)^2))
    const fmat I = img;
    guided(make_guide(I, kLumaGfRy, kLumaGfRx), nullptr, (kLumaGfK * rel) * (kLumaGfK * rel), img);
  }
  VideoFrame fr;
  fr.rows = img.rows;
  fr.cols = kVideoWidth;
  fr.image.resize(img.data.size());
  for (size_t i = 0; i < img.data.size(); ++i)
    fr.image[i] = static_cast<uint8_t>(std::min(std::max(img.data[i], 0.0f), 1.0f) * 255.0f);
  const double ppm = (rate_ / p_.fl - 1) * 1e6;
  fr.meta["line_rate_hz"] = np::round(rate_, 3);
  fr.meta["line_rate_ppm"] = np::round(ppm, 1);
  {
    int64_t nh = 0;
    for (uint8_t v : hl) nh += v;
    fr.meta["interference_lines"] = nh;
  }
  fr.meta["vsync"] = fmap.vsync;
  fr.meta["lines"] = static_cast<int64_t>(img.rows);
  fr.meta["noise"] = py_round(rel, 3);
  fr.meta["denoise"] = med > 0;
  fr.meta["field"] = fmap.field;
  fr.meta["progressive"] = fmap.prog;
  Json th = Json::array();
  for (double f : tones) th.push_back(py_round(f, 1));
  fr.meta["tones_hz"] = th;
  fr.meta["sync_compressed"] = compressed;
  {
    int64_t nd = 0;
    for (int64_t r = 0; r < n_lines; ++r) nd += usedf[r] && dropout_[r];
    fr.meta["dropout_lines"] = nd;
  }
  if (pic) fr.meta["picture_score"] = py_round(*pic, 3);
  if (tm) fr.meta["sync_jitter_us"] = py_round(tm->jitter_us, 3);
  return fr;
}

// ---- interference tones -----------------------------------------------------------------------
// python _cancel_tones: steady tones that are not line-locked, confirmed and fitted on the blanking
// (sync tip, back porch) per kToneWinS window; sets tracks_, returns their frequencies
dvec FieldDemodulator::cancel_tones(const fvec& d, double ofs, double t0, double T) {
  tracks_.clear();
  const size_t n = d.size();
  const size_t N = size_t(1) << static_cast<int>(std::floor(std::log2(static_cast<double>(n))));
  fvec x(d.begin(), d.begin() + static_cast<std::ptrdiff_t>(N));
  const float xm = np::mean(x);
  const std::vector<float>& win = hanning_f(N);
  double wsum2 = 0;
  for (float v : win) wsum2 += static_cast<double>(v) * static_cast<double>(v);
  for (size_t i = 0; i < N; ++i) x[i] = (x[i] - xm) * win[i];
  const cfvec X = fft::rfft(x);
  dvec S(X.size());
  for (size_t i = 0; i < X.size(); ++i) {
    const double a = static_cast<double>(std::abs(X[i]));
    S[i] = a * a;
  }
  const double binhz = ofs / static_cast<double>(N);
  const int64_t i0 = std::max<int64_t>(static_cast<int64_t>(kToneBand0 / binhz), 2);
  const int64_t i1 = std::min<int64_t>(static_cast<int64_t>(kToneBand1 / binhz), static_cast<int64_t>(S.size()) - 2);
  if (i1 <= i0) return {};
  const size_t ns = static_cast<size_t>(i1 - i0);
  const size_t chk = std::max<size_t>(static_cast<size_t>(10e3 / binhz), 16);
  const size_t m = ns / chk;
  if (m < 3) return {};
  dvec med(m), xp(m);
  for (size_t i = 0; i < m; ++i) {
    med[i] = np::median(S.data() + i0 + i * chk, chk);
    xp[i] = (static_cast<double>(i) + 0.5) * static_cast<double>(chk);
  }
  dvec r(ns);
  {   // np.interp(arange(ns), xp, med) in one sweep (xp increasing)
    size_t q = 0;
    for (size_t i = 0; i < ns; ++i) {
      const double x = static_cast<double>(i);
      double base;
      if (x <= xp[0]) base = med[0];
      else if (x >= xp[m - 1]) base = med[m - 1];
      else {
        while (q + 1 < m && xp[q + 1] <= x) ++q;
        base = (med[q + 1] - med[q]) / (xp[q + 1] - xp[q]) * (x - xp[q]) + med[q];
      }
      r[i] = S[i0 + i] / std::max(base, 1e-30);
    }
  }
  const double rthr = std::pow(10.0, kToneDb / 10);
  std::vector<size_t> pk;
  for (size_t i = 1; i + 1 < ns; ++i)
    if (r[i] > r[i - 1] && r[i] >= r[i + 1] && r[i] > rthr) pk.push_back(i);
  std::stable_sort(pk.begin(), pk.end(), [&](size_t a, size_t b) { return r[a] < r[b]; });
  std::reverse(pk.begin(), pk.end());
  const double half = rate_ / 2;
  std::vector<std::pair<double, double>> cands;
  for (size_t q = 0; q < std::min<size_t>(pk.size(), 40); ++q) {
    const size_t j = pk[q] + static_cast<size_t>(i0);
    const double la = std::log(S[j - 1] + 1e-30), lb = std::log(S[j] + 1e-30), lc = std::log(S[j + 1] + 1e-30);
    const double den = la - 2 * lb + lc;
    const double f = (static_cast<double>(j) + (den < 0 ? 0.5 * (la - lc) / den : 0.0)) * binhz;
    const double qq = f / half;
    if (std::fabs(qq - std::nearbyint(qq)) * half < kToneLockHz) continue;
    bool skip = false;
    for (const auto& [g, a] : cands) {   // line-rate sideband of a chosen tone
      const double v = (f - g) / rate_;
      if (std::fabs(v - std::nearbyint(v)) * rate_ < kToneLockHz) skip = true;
    }
    for (const auto& [g, a] : cands) {   // a harmonic of a chosen tone, or its line-rate sideband (fitted with it)
      const int hmax = std::max(static_cast<int>(f / g + 1.5), 2);
      for (int h = 2; h <= hmax; ++h) {
        const double v = (f - h * g) / rate_;
        if (std::fabs(v - std::nearbyint(v)) * rate_ < 200.0 * h) skip = true;
      }
    }
    if (skip) continue;
    // spectrum amplitude (Hz) from the energy within +-kToneAmpHz (Parseval)
    const size_t ka = std::max<size_t>(static_cast<size_t>(kToneAmpHz / binhz), 1);
    double es = 0;
    for (size_t i = j >= ka ? j - ka : 0; i <= std::min(j + ka, S.size() - 1); ++i) es += S[i];
    cands.emplace_back(f, 2 * std::sqrt(es / (static_cast<double>(N) * wsum2)));
    if (cands.size() >= kToneMax) break;
  }
  if (cands.empty()) return {};
  // blanking samples: per line the sync tip and the back porch after the burst, each a segment
  const int64_t n_lines = static_cast<int64_t>((static_cast<double>(n) / ofs - t0) / T) - 1;
  const double us[2][2] = {{0.8e-6, 4.2e-6}, {p_.porch_us0 * 1e-6 + 0.1e-6, p_.porch_us1 * 1e-6 - 0.2e-6}};
  std::vector<int64_t> sa[2];
  int64_t sL[2];
  for (int s = 0; s < 2; ++s) {
    sa[s].resize(static_cast<size_t>(std::max<int64_t>(n_lines, 0)));
    for (int64_t l = 0; l < n_lines; ++l)
      sa[s][l] = static_cast<int64_t>(std::nearbyint((t0 + static_cast<double>(l) * T + us[s][0]) * ofs));
    sL[s] = static_cast<int64_t>(std::nearbyint((us[s][1] - us[s][0]) * ofs));
  }
  const size_t nf = cands.size();
  const int64_t nw = std::max<int64_t>(static_cast<int64_t>(std::nearbyint(static_cast<double>(n) / ofs / kToneWinS)), 1);
  const double dur = static_cast<double>(n) / ofs;
  std::vector<int64_t> line_win(static_cast<size_t>(std::max<int64_t>(n_lines, 0)));
  for (int64_t l = 0; l < n_lines; ++l)
    line_win[l] = static_cast<int64_t>(
        std::min((static_cast<double>(l) * T + t0) / dur * static_cast<double>(nw), static_cast<double>(nw - 1)));
  std::vector<cdv> A(static_cast<size_t>(nw), cdv(nf));
  std::vector<uint8_t> ok_w(static_cast<size_t>(nw), 0);
  parallel_for(static_cast<size_t>(nw), [&](size_t wi) {
    // segments of this window: (start, length)
    std::vector<std::pair<int64_t, int64_t>> segs;
    for (int s = 0; s < 2; ++s) {
      if (sL[s] < 2) continue;
      for (int64_t l = 0; l < n_lines; ++l) {
        if (line_win[l] != static_cast<int64_t>(wi)) continue;
        const int64_t a = sa[s][l];
        if (a >= 0 && a + sL[s] < static_cast<int64_t>(n)) segs.emplace_back(a, sL[s]);
      }
    }
    size_t rows = 0;
    for (const auto& sg : segs) rows += static_cast<size_t>(sg.second);
    const size_t cols = 2 * nf;
    if (rows == 0 || rows < 4 * cols) return;
    dmat Xm(rows, cols);
    dvec yv(rows);
    size_t o = 0;
    for (const auto& [a, L] : segs) {
      double ym = 0;
      std::vector<double> cm(cols, 0.0);
      for (int64_t q = 0; q < L; ++q) {
        const double tt = static_cast<double>(a + q) / ofs;
        yv[o + q] = static_cast<double>(d[a + q]);
        ym += yv[o + q];
        for (size_t c = 0; c < nf; ++c) {
          const double ph = 2 * kPi * cands[c].first * tt;
          Xm(o + q, 2 * c) = std::cos(ph);
          Xm(o + q, 2 * c + 1) = std::sin(ph);
          cm[2 * c] += Xm(o + q, 2 * c);
          cm[2 * c + 1] += Xm(o + q, 2 * c + 1);
        }
      }
      ym /= static_cast<double>(L);
      for (size_t c = 0; c < cols; ++c) cm[c] /= static_cast<double>(L);
      for (int64_t q = 0; q < L; ++q) {   // each segment's own level removed
        yv[o + q] -= ym;
        for (size_t c = 0; c < cols; ++c) Xm(o + q, c) -= cm[c];
      }
      o += static_cast<size_t>(L);
    }
    const np::Lstsq ls = np::lstsq(Xm, yv);
    for (size_t c = 0; c < nf; ++c) A[wi][c] = cd(ls.x[2 * c], -ls.x[2 * c + 1]);   // Re(A e^{j w t})
    ok_w[wi] = 1;
  });
  size_t nok = 0;
  for (auto v : ok_w) nok += v;
  if (nok == 0) return {};
  dvec freqs;
  for (size_t c = 0; c < nf; ++c) {
    double sum = 0;
    for (int64_t wi = 0; wi < nw; ++wi)
      if (ok_w[wi]) sum += std::abs(A[wi][c]);
    const double amp_s = cands[c].second, amp_b = sum / static_cast<double>(nok);
    if (!(amp_b >= kToneBlankMin * amp_s && amp_b <= kToneBlankMax * amp_s)) continue;
    Track t;
    t.f = cands[c].first;
    for (int64_t wi = 0; wi < nw; ++wi)
      if (ok_w[wi]) {
        t.tc.push_back((static_cast<double>(wi) + 0.5) * (dur / static_cast<double>(nw)));
        t.A.push_back(A[wi][c]);
      }
    tracks_.push_back(std::move(t));
    freqs.push_back(cands[c].first);
  }
  return freqs;
}

// python _track_phasors: per tone the unit phasor of w t + arg A(t) and |A(t)|, A interpolated
void FieldDemodulator::track_phasors(size_t n, double ofs) {
  e1_.clear();
  for (const Track& t : tracks_) {
    dvec ang(t.A.size()), mag(t.A.size());
    for (size_t i = 0; i < t.A.size(); ++i) {
      ang[i] = std::arg(t.A[i]);
      mag[i] = std::abs(t.A[i]);
    }
    const dvec ua = track_on_grid(n, ofs, t.tc, np::unwrap(ang));
    const dvec am = track_on_grid(n, ofs, t.tc, mag);
    Phasor p;
    p.z.resize(n);
    p.a.resize(n);
    const double w = 2 * kPi * t.f;
    parallel_for((n + 65535) / 65536, [&](size_t blk) {
      for (size_t i = blk * 65536; i < std::min(n, (blk + 1) * 65536); ++i) {
        const double ph = w * (static_cast<double>(i) / ofs) + ua[i];
        p.z[i] = cf(static_cast<float>(std::cos(ph)), static_cast<float>(std::sin(ph)));
        p.a[i] = static_cast<float>(am[i]);
      }
    });
    e1_.push_back(std::move(p));
  }
}

// python _refine_tracks: each tone's complex amplitude corrected per kToneRefineS window from all
// samples (the blanking fit misjudges it: the VTX's clamp resets the porch every line)
void FieldDemodulator::refine_tracks(const fvec& d, double ofs) {
  const size_t n = d.size();
  const size_t L = std::max<size_t>(static_cast<size_t>(kToneRefineS * ofs), 16);
  const size_t nw = n / L;
  if (nw < 2) return;
  dvec tc(nw);
  for (size_t i = 0; i < nw; ++i) tc[i] = (static_cast<double>(i) + 0.5) * static_cast<double>(L) / ofs;
  dvec res(n);
  parallel_for((n + 65535) / 65536, [&](size_t blk) {
    for (size_t i = blk * 65536; i < std::min(n, (blk + 1) * 65536); ++i) {
      double m = 0;
      for (const Phasor& p : e1_) m += static_cast<double>(p.a[i]) * static_cast<double>(p.z[i].real());
      res[i] = static_cast<double>(d[i]) - m;
    }
  });
  for (Phasor& p : e1_) {
    cdv E(nw);
    parallel_for(nw, [&](size_t w) {
      double ar = 0, ai = 0;   // sum 2 res conj(z)
      for (size_t i = w * L; i < (w + 1) * L; ++i) {
        ar += 2 * res[i] * static_cast<double>(p.z[i].real());
        ai -= 2 * res[i] * static_cast<double>(p.z[i].imag());
      }
      E[w] = cd(ar / static_cast<double>(L), ai / static_cast<double>(L));
    });
    const cdv Eg = track_on_grid(n, ofs, tc, E);
    parallel_for((n + 65535) / 65536, [&](size_t blk) {
      for (size_t i = blk * 65536; i < std::min(n, (blk + 1) * 65536); ++i) {
        const double are = static_cast<double>(p.a[i]) + Eg[i].real(), aim = Eg[i].imag();
        const double m = std::max(std::hypot(are, aim), 1e-9);
        const double ur = are / m, ui = aim / m, zr = p.z[i].real(), zi = p.z[i].imag();
        p.z[i] = cf(static_cast<float>(zr * ur - zi * ui), static_cast<float>(zr * ui + zi * ur));   // the refined phase carries the harmonics too
        p.a[i] = static_cast<float>(m);
      }
    });
  }
}

// python _harmonics: synchronous averaging on each tone's tracked phase (kHarmBins bins), DFT bin h
// = harmonic h (bin-width corrected), kept above kHarmSnr x the fold noise; strong ones tracked
std::vector<FieldDemodulator::Harm> FieldDemodulator::harmonics(const fvec& x, double ofs, double f_max) const {
  const size_t n = std::min(x.size(), e1_.empty() ? x.size() : e1_[0].z.size());
  dvec xs(n);
  for (size_t i = 0; i < n; ++i) xs[i] = static_cast<double>(x[i]);
  const double mu = np::mean(xs);
  for (double& v : xs) v -= mu;
  const double noise = 2 * np::stddev(xs) / std::sqrt(static_cast<double>(n));
  std::vector<Harm> out;
  for (size_t t = 0; t < tracks_.size(); ++t) {
    const double f = tracks_[t].f;
    const cfvec& z = e1_[t].z;
    dvec S(kHarmBins, 0.0);
    std::vector<int64_t> cnt(kHarmBins, 0);
    {   // the fold, per block in parallel, blocks added in order
      const size_t nb = (n + 65535) / 65536;
      std::vector<dvec> Sb(nb, dvec(kHarmBins, 0.0));
      std::vector<std::vector<int64_t>> cb(nb, std::vector<int64_t>(kHarmBins, 0));
      parallel_for(nb, [&](size_t blk) {
        for (size_t i = blk * 65536; i < std::min(n, (blk + 1) * 65536); ++i) {
          const double th = static_cast<double>(std::atan2(z[i].imag(), z[i].real()));
          const int64_t b = std::min<int64_t>(static_cast<int64_t>((th + kPi) * (kHarmBins / (2 * kPi))), kHarmBins - 1);
          Sb[blk][b] += xs[i];
          ++cb[blk][b];
        }
      });
      for (size_t blk = 0; blk < nb; ++blk)
        for (int b = 0; b < kHarmBins; ++b) {
          S[b] += Sb[blk][b];
          cnt[b] += cb[blk][b];
        }
    }
    for (int b = 0; b < kHarmBins; ++b) S[b] /= static_cast<double>(std::max<int64_t>(cnt[b], 1));
    const int H = std::min(static_cast<int>(std::floor(f_max / f)), kHarmBins / 2 - 1);
    Harm hm;
    hm.f = f;
    std::vector<size_t> strong;
    for (int h = 2; h <= H; ++h) {
      cd acc = 0;
      for (int b = 0; b < kHarmBins; ++b) {
        const double thc = -kPi + (b + 0.5) * (2 * kPi / kHarmBins);
        acc += std::exp(cd(0, -h * thc)) * S[b];
      }
      cd c = 2.0 / kHarmBins * acc / np::sinc(static_cast<double>(h) / kHarmBins);
      if (!(std::abs(c) > kHarmSnr * noise)) c = 0;
      Coef co;
      co.c = c;
      if (std::abs(c) > kHarmTrack * noise) strong.push_back(hm.cs.size());
      hm.cs.push_back(co);
    }
    // strong harmonics wander on their own: tracked per kToneRefineS window (all samples)
    const size_t L = std::max<size_t>(static_cast<size_t>(kToneRefineS * ofs), 16);
    const size_t nw = n / L;
    if (!strong.empty() && nw >= 2) {
      dvec tc(nw);
      for (size_t i = 0; i < nw; ++i) tc[i] = (static_cast<double>(i) + 0.5) * static_cast<double>(L) / ofs;
      for (size_t k : strong) {
        const int h = static_cast<int>(k) + 2;
        cdv E(nw);
        parallel_for(nw, [&](size_t w) {
          double ar = 0, ai = 0;
          for (size_t i = w * L; i < (w + 1) * L; ++i) {
            const double zr = z[i].real(), zi = z[i].imag();
            double hr = zr, hi = zi;   // z^h
            for (int p = 1; p < h; ++p) {
              const double tr = hr * zr - hi * zi;
              hi = hr * zi + hi * zr;
              hr = tr;
            }
            ar += 2 * xs[i] * hr;
            ai -= 2 * xs[i] * hi;
          }
          E[w] = cd(ar / static_cast<double>(L), ai / static_cast<double>(L));
        });
        const cdv Eg = track_on_grid(n, ofs, tc, E);
        hm.cs[k].arr.resize(n);
        for (size_t i = 0; i < n; ++i) hm.cs[k].arr[i] = cf(Eg[i]);
      }
    }
    out.push_back(std::move(hm));
  }
  return out;
}

// python _tone_synth: per tone Re(sum_h g(h f) c_h z^h), c_1 = |A(t)|, g the response of a
// low-pass FIR (fir_taps, fir_cut; 1 without) applied to the signal the harmonics were fitted on;
// constant harmonics scale with |A(t)| / its mean. Horner: one product per harmonic.
fvec FieldDemodulator::tone_synth(double ofs, const std::vector<Harm>& harm, int fir_taps, double fir_cut) const {
  const size_t n = e1_[0].z.size();
  fvec model(n, 0.0f);
  for (size_t t = 0; t < harm.size(); ++t) {
    const Harm& hm = harm[t];
    const Phasor& ph = e1_[t];
    const size_t nh = hm.cs.size() + 1;
    dvec g(nh, 1.0);
    if (fir_taps > 0) {
      const dvec taps = sig::firwin(static_cast<size_t>(fir_taps), std::min(fir_cut / (ofs / 2), 0.99));
      for (size_t h = 1; h <= nh; ++h) {
        double s = 0;
        for (int q = 0; q < fir_taps; ++q)
          s += taps[q] * std::cos(2 * kPi * static_cast<double>(h) * hm.f * (q - fir_taps / 2) / ofs);
        g[h - 1] = s;
      }
    }
    const float amean = std::max(static_cast<float>(np::mean(ph.a)), 1e-9f);
    int top = 1;
    for (size_t k = 0; k < hm.cs.size(); ++k)
      if (hm.cs[k].nonzero()) top = static_cast<int>(k) + 2;
    const float g0 = static_cast<float>(g[0]);
    std::vector<float> gh(nh);
    for (size_t h = 0; h < nh; ++h) gh[h] = static_cast<float>(g[h]);
    parallel_for((n + 65535) / 65536, [&](size_t blk) {
      for (size_t i = blk * 65536; i < std::min(n, (blk + 1) * 65536); ++i) {
        // complex products written out (std::complex's operator* checks for inf / nan: slow)
        const float zr = ph.z[i].real(), zi = ph.z[i].imag();
        const float rel = ph.a[i] / amean;
        float qr = 0, qi = 0;
        for (int h = top; h >= 2; --h) {
          const Coef& co = hm.cs[h - 2];
          float cr, ci;
          if (co.arr.empty()) {
            cr = static_cast<float>(co.c.real()) * rel;
            ci = static_cast<float>(co.c.imag()) * rel;
          } else {
            cr = co.arr[i].real();
            ci = co.arr[i].imag();
          }
          const float ar = qr + gh[h - 1] * cr, ai = qi + gh[h - 1] * ci;
          qr = ar * zr - ai * zi;
          qi = ar * zi + ai * zr;
        }
        qr += g0 * ph.a[i];
        model[i] += qr * zr - qi * zi;
      }
    });
  }
  return model;
}

// ---- vertical sync, field parity, frame assembly ------------------------------------------------
// python _vbi_runs: field-sync runs in half-lines -> [(line of the first broad half-line, field)]
std::vector<std::pair<int64_t, int>> FieldDemodulator::vbi_runs(const fvec& d, double ofs, double t0, double T,
                                                                int64_t n_lines, double black, double sync) {
  const double depth = black - sync;
  const double mid = black - kVbiDepth * depth;
  const size_t nh = static_cast<size_t>(2 * n_lines);
  dvec frac(nh, 0.0), lv(nh, 0.0);
  std::vector<uint8_t> half(nh, 0);
  // kVbiGrid samples per line; the halves 6-32 and 33-62 (of 64) of it (python h1..h4)
  constexpr int G = kVbiGrid, h1 = (G * 6) / 64, h2 = G / 2, h3 = (G * 33) / 64, h4 = (G * 62) / 64;
  parallel_for(static_cast<size_t>(n_lines), [&](size_t l) {
    int c0 = 0, c1 = 0;
    double v0[h2 - h1], v1[h4 - h3];
    const double base = t0 + static_cast<double>(l) * T;
    for (int q = h1; q < h4; ++q) {
      if (q >= h2 && q < h3) continue;
      const double v = interp_index(d, (base + static_cast<double>(q) / G * T) * ofs);
      if (q < h2) {
        c0 += v < mid;
        v0[q - h1] = v;
      } else {
        c1 += v < mid;
        v1[q - h3] = v;
      }
    }
    frac[2 * l] = c0 / static_cast<double>(h2 - h1);
    frac[2 * l + 1] = c1 / static_cast<double>(h4 - h3);
    half[2 * l] = frac[2 * l] > 0.5;
    half[2 * l + 1] = frac[2 * l + 1] > 0.5;
    lv[2 * l] = np::median(v0, h2 - h1);
    lv[2 * l + 1] = np::median(v1, h4 - h3);
  });
  const int64_t Lh = p_.broad, nhi = static_cast<int64_t>(nh);
  std::vector<std::pair<int64_t, int>> runs;
  std::vector<uint8_t> drop(nh, 0);
  int64_t i = 0;
  while (i < nhi) {
    if (!half[i]) {
      ++i;
      continue;
    }
    int64_t j = i;
    while (j + 1 < nhi && half[j + 1]) ++j;
    const int64_t nr = j - i + 1;
    if (nr > Lh + 2)   // far longer than a field sync: the signal dropped out
      for (int64_t q = i; q <= j; ++q) drop[q] = 1;
    int64_t s = -1;
    bool found = true;
    if (i == 0 && j < nhi - 1 && nr <= Lh + 1) s = j - Lh + 1;        // cut by the block start
    else if (j == nhi - 1 && i > 0 && nr <= Lh + 1) s = i;            // cut by the block end
    else if (i > 0 && j < nhi - 1 && std::llabs(nr - Lh) <= 1) s = i;
    else found = false;
    if (found) {
      // python floor division / modulo on a possibly negative start
      const int64_t line = s >= 0 ? s / 2 : -((-s + 1) / 2);
      const int64_t par = ((s % 2) + 2) % 2;
      runs.emplace_back(line, par == 0 ? 1 : 2);
    }
    i = j + 1;
  }
  dropout_.assign(static_cast<size_t>(n_lines), 0);
  for (int64_t l = 0; l < n_lines; ++l) dropout_[l] = drop[2 * l] | drop[2 * l + 1];
  const bool have_lv = nhi > Lh + 4 && depth > 0;   // level per half-line: 0 black (blanking), 1 sync tip
  if (have_lv)
    for (auto& v : lv) v = (black - v) / depth;
  if (runs.empty() && have_lv && nhi >= Lh + 2 * kVbiLevelPre + 1) {
    // python _vbi_level: Lh half-lines all at kVbiLevelHi or more (0 black .. 1 sync tip), standing kVbiLevelGap above
    // the quieter side (kVbiLevelPre half-lines before or after); the best only
    const int64_t k = kVbiLevelPre;
    auto qmax = [&](int64_t a) {
      double m = lv[a];
      for (int64_t q = a + 1; q < a + k; ++q) m = std::max(m, lv[q]);
      return m;
    };
    double best = -std::numeric_limits<double>::infinity();
    int64_t bc = -1;
    for (int64_t s = k; s <= nhi - Lh - k; ++s) {
      double bmin = lv[s], sum = 0;
      for (int64_t q = s; q < s + Lh; ++q) {
        bmin = std::min(bmin, lv[q]);
        sum += lv[q];
      }
      const double quiet = std::min(qmax(s - k), qmax(s + Lh));
      if (!(bmin >= kVbiLevelHi && bmin - quiet >= kVbiLevelGap)) continue;
      const double sc = sum / static_cast<double>(Lh) - quiet;
      if (sc > best) {
        best = sc;
        bc = s;
      }
    }
    if (bc >= 0) runs.emplace_back(bc / 2, bc % 2 == 0 ? 1 : 2);
  }
  if (runs.empty() && nhi > Lh + 4) {
    // python _vbi_loose: noisy field syncs: Lh half-lines with mean >= kVbiLooseMean, none under
    // kVbiLooseMin, the 2 half-lines each side under kVbiLooseQuiet; best first, non-overlapping
    std::vector<std::pair<double, int64_t>> cand;
    for (int64_t s = 2; s < nhi - Lh - 2; ++s) {
      double sum = 0, mn = 1e9;
      for (int64_t q = s; q < s + Lh; ++q) {
        sum += frac[q];
        mn = std::min(mn, frac[q]);
      }
      const double m = sum / static_cast<double>(Lh);
      const double qb = std::max(frac[s - 2], frac[s - 1]), qa = std::max(frac[s + Lh], frac[s + Lh + 1]);
      if (m >= kVbiLooseMean && mn >= kVbiLooseMin && qb < kVbiLooseQuiet && qa < kVbiLooseQuiet) cand.emplace_back(m, s);
    }
    std::stable_sort(cand.begin(), cand.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    std::vector<int64_t> chosen;
    for (const auto& [m, c] : cand) {
      bool ok = true;
      for (int64_t o : chosen) ok &= std::llabs(c - o) >= Lh + 4;
      if (ok) chosen.push_back(c);
    }
    std::sort(chosen.begin(), chosen.end());
    for (int64_t c : chosen) runs.emplace_back(c / 2, c % 2 == 0 ? 1 : 2);
  }
  if (!runs.empty() && have_lv && kVbiRefine) runs = vbi_refine(lv, runs, Lh, drop);
  if (have_lv && kVbiMatch) {
    // python: the whole-pattern match; the threshold runs that agree with it (+-1 half-line, modulo a field), else it
    const bool prog = progressive_.has_value() && *progressive_;
    const int64_t P = prog ? 0 : p_.frame;   // half-lines per field (0: none)
    const int64_t m = vbi_match(lv, Lh, P);
    if (m >= 0) {
      const double Pm = static_cast<double>(P ? P : 2 * p_.frame);
      std::vector<std::pair<int64_t, int>> keep;
      for (const auto& [a, f] : runs) {
        const int64_t c = 2 * a + f - 1;
        const double k = std::nearbyint(static_cast<double>(c - m) / Pm);   // python round(): half to even
        if (std::fabs(static_cast<double>(c - m) - k * Pm) <= kVbiAgree) keep.emplace_back(a, f);
      }
      runs = keep.empty() ? std::vector<std::pair<int64_t, int>>{{m / 2, m % 2 == 0 ? 1 : 2}} : keep;
    }
  }
  return runs;
}

// python _vbi_refine: each field sync's first broad half-line moved to the best of +-1 by the whole pattern (Lh broad
// half-lines between Lh equalising ones each side: broad mean minus equalising means); runs at a dropout kept
std::vector<std::pair<int64_t, int>> FieldDemodulator::vbi_refine(const dvec& lv,
                                                                  const std::vector<std::pair<int64_t, int>>& runs,
                                                                  int64_t Lh, const std::vector<uint8_t>& drop) {
  const int64_t nh = static_cast<int64_t>(lv.size());
  auto mean = [&](int64_t a, int64_t b, double& out) {
    a = std::max<int64_t>(a, 0);
    b = std::min<int64_t>(b, nh);
    if (b <= a) return false;
    double s = 0;
    for (int64_t q = a; q < b; ++q) s += lv[q];
    out = s / static_cast<double>(b - a);
    return true;
  };
  auto score = [&](int64_t c) {
    double br, pre, post;
    const bool hb = mean(c, c + Lh, br), hp = mean(c - Lh, c, pre), ha = mean(c + Lh, c + 2 * Lh, post);
    if (!hb || (!hp && !ha)) return -std::numeric_limits<double>::infinity();
    const double eq = (hp && ha) ? (pre + post) / 2 : (hp ? pre : post);
    return br - eq;
  };
  std::vector<std::pair<int64_t, int>> out;
  for (const auto& [line, f] : runs) {
    const int64_t s = 2 * line + (f - 1);
    bool dropped = false;
    if (s >= 0 && s < nh)
      for (int64_t q = std::max<int64_t>(s - 1, 0); q < std::min<int64_t>(s + Lh + 1, nh); ++q) dropped |= drop[q] != 0;
    if (s < 0 || s >= nh || dropped) {
      out.emplace_back(line, f);
      continue;
    }
    // max of (score, c == s) over s - 1, s, s + 1 in that order (python max: the first of equals)
    int64_t best = -1;
    double bs = 0;
    bool bself = false;
    for (int64_t c = s - 1; c <= s + 1; ++c) {
      if (c < 0 || c >= nh) continue;
      const double sc = score(c);
      const bool self = c == s;
      if (best < 0 || sc > bs || (sc == bs && self && !bself)) {
        best = c;
        bs = sc;
        bself = self;
      }
    }
    out.emplace_back(best / 2, best % 2 == 0 ? 1 : 2);
  }
  return out;
}

// python _vbi_match: field sync by the whole pattern at every half-line: S(c) = mean of the Lh broad half-lines from c
// minus the mean of the Lh equalising ones each side (levels clipped at kVbiMatchClip; outside the block left out; a
// broad part of 3+ and an equalising side of 3+ needed), plus S(c +- P) inside the block. -> first broad half-line, or
// -1 when the peak is under kVbiMatchZ robust deviations over the median score or under kVbiMatchMin
int64_t FieldDemodulator::vbi_match(const dvec& lv, int64_t Lh, int64_t P) {
  const int64_t nh = static_cast<int64_t>(lv.size()), pad = 2 * Lh, nv = nh + 2 * pad + 1;
  dvec cs(static_cast<size_t>(nv) + 1, 0.0);
  std::vector<int64_t> cn(static_cast<size_t>(nv) + 1, 0);
  for (int64_t q = 0; q < nv; ++q) {
    const int64_t i = q - pad;
    const bool ok = i >= 0 && i < nh;
    cs[q + 1] = cs[q] + (ok ? std::max(lv[i], kVbiMatchClip) : 0.0);
    cn[q + 1] = cn[q] + (ok ? 1 : 0);
  }
  auto win = [&](int64_t a, int64_t b, int64_t& n) {
    n = cn[b] - cn[a];
    return (cs[b] - cs[a]) / static_cast<double>(std::max<int64_t>(n, 1));
  };
  const double nan = std::numeric_limits<double>::quiet_NaN();
  dvec S(static_cast<size_t>(nh), nan);
  for (int64_t c = 0; c < nh; ++c) {
    const int64_t i = c + pad;
    int64_t nb, npre, npost;
    const double br = win(i, i + Lh, nb), pre = win(i - Lh, i, npre), post = win(i + Lh, i + 2 * Lh, npost);
    const double wpre = npre >= 3 ? 1.0 : 0.0, wpost = npost >= 3 ? 1.0 : 0.0;
    const double eq = (pre * wpre + post * wpost) / std::max(wpre + wpost, 1.0);
    if (nb >= 3 && wpre + wpost > 0) S[c] = br - eq;
  }
  dvec J(static_cast<size_t>(nh));
  for (int64_t c = 0; c < nh; ++c) J[c] = std::isfinite(S[c]) ? S[c] : 0.0;
  if (P > 0 && P < nh) {
    const dvec J0 = J;   // Sz: S with the gaps 0
    for (int64_t c = 0; c + P < nh; ++c) J[c] += J0[c + P];
    for (int64_t c = P; c < nh; ++c) J[c] += J0[c - P];
  }
  int64_t m = -1;
  dvec Jf;
  for (int64_t c = 0; c < nh; ++c) {
    if (!std::isfinite(S[c])) continue;
    Jf.push_back(J[c]);
    if (m < 0 || J[c] > J[m]) m = c;
  }
  if (m < 0) return -1;
  const double med = np::median(Jf);
  dvec dev(Jf.size());
  for (size_t q = 0; q < Jf.size(); ++q) dev[q] = std::fabs(Jf[q] - med);
  const double mad = std::max(np::median(dev) * 1.4826, kVbiMatchMad);
  if ((J[m] - med) / mad < kVbiMatchZ || S[m] < kVbiMatchMin) return -1;
  return m;
}

// python _frame_map
FieldDemodulator::FrameMap FieldDemodulator::frame_map(const std::vector<std::pair<int64_t, int>>& runs,
                                                       int64_t n_lines, bool learn) {
  const int64_t NL = p_.lines, Lf = p_.frame, A = p_.first;
  const int64_t P12 = (Lf - 1) / 2, P21 = (Lf + 1) / 2;
  FrameMap fm;
  fm.pri.resize(NL);
  fm.sec.assign(NL, -1);
  fm.pri_rows.resize(NL);
  fm.sec_rows.resize(NL);
  if (runs.empty()) {   // no field sync: rolling picture, line doubled
    for (int64_t j = 0; j < NL; ++j) {
      fm.pri[j] = j + 1 < n_lines ? j + 1 : -1;   // from line 1, as below (colour needs the line before)
      fm.pri_rows[j] = 2 * j;
      fm.sec_rows[j] = 2 * j + 1;
    }
    return fm;
  }
  if (runs.size() >= 2 && learn) {   // interlaced / progressive: learnt on clean blocks only
    const auto [a, fa] = runs[0];
    const auto [b, fb] = runs[1];
    if (fa == fb && std::llabs(b - a - P12) <= 2) progressive_ = true;
    else if (fa != fb) progressive_ = false;
  }
  const bool prog = progressive_.value_or(false);
  const int64_t period = prog && runs.size() >= 2 ? runs[1].first - runs[0].first : P12;
  auto step = [&](int64_t nn, int f, int sgn) -> std::pair<int64_t, int> {
    if (prog) return {nn + sgn * period, f};
    if (sgn > 0) return {nn + (f == 1 ? P12 : P21), 3 - f};
    return {nn - (f == 1 ? P21 : P12), 3 - f};
  };
  std::vector<std::pair<int64_t, int>> inst{runs[0]};
  for (int guard = 0; guard < 100000; ++guard) {
    const auto [nn, f] = step(inst.front().first, inst.front().second, -1);
    if (nn + A + 1 + NL <= 1) break;
    inst.insert(inst.begin(), {nn, f});
  }
  for (int guard = 0; guard < 100000; ++guard) {
    const auto [nn, f] = step(inst.back().first, inst.back().second, +1);
    if (nn + A >= n_lines) break;
    inst.emplace_back(nn, f);
  }
  std::vector<std::vector<int64_t>> rows;
  std::vector<int64_t> cnt;
  for (const auto& [nn, f] : inst) {
    std::vector<int64_t> r(NL);
    int64_t c = 0;
    for (int64_t j = 0; j < NL; ++j) {
      const int64_t v = nn + A + ((f == 2 && !prog) ? 1 : 0) + j;
      r[j] = v >= 1 && v < n_lines ? v : -1;
      c += r[j] >= 0;
    }
    rows.push_back(std::move(r));
    cnt.push_back(c);
  }
  const size_t ip = static_cast<size_t>(std::max_element(cnt.begin(), cnt.end()) - cnt.begin());
  int64_t isec = -1;
  for (int64_t i : {static_cast<int64_t>(ip) - 1, static_cast<int64_t>(ip) + 1})
    if (i >= 0 && i < static_cast<int64_t>(rows.size()) && (isec < 0 || cnt[i] > cnt[isec])) isec = i;
  const int fp = prog ? 1 : inst[ip].second;
  fm.pri = rows[ip];
  if (isec >= 0) fm.sec = rows[isec];
  for (int64_t j = 0; j < NL; ++j) {
    if (prog) {
      fm.pri_rows[j] = fm.sec_rows[j] = 2 * j;
    } else {
      fm.pri_rows[j] = 2 * j + (fp - 1);
      fm.sec_rows[j] = 2 * j + (2 - fp);
    }
  }
  fm.field = fp;
  fm.prog = prog;
  fm.vsync = true;
  return fm;
}

// python _edge_fit: every line's sync leading edge (box-placed, step-timed) -> robust line fit
std::optional<FieldDemodulator::EdgeFit> FieldDemodulator::edge_fit(const fvec& d, double ofs, double t0,
                                                                    double T) const {
  const int64_t N = static_cast<int64_t>(d.size());
  dvec c(d.size() + 1, 0.0);
  for (size_t i = 0; i < d.size(); ++i) c[i + 1] = c[i] + static_cast<double>(d[i]);
  const int64_t sw = py_round_int(4.7e-6 * ofs), a = py_round_int(0.5e-6 * ofs), b = py_round_int(2.0e-6 * ofs);
  const int64_t w = py_round_int(3.0e-6 * ofs), r = py_round_int(0.6e-6 * ofs);
  const int64_t n_lines = static_cast<int64_t>((static_cast<double>(N) / ofs - t0) / T) - 1;
  dvec kv, te;
  for (int64_t k = 0; k < n_lines; ++k) {
    const int64_t cen = static_cast<int64_t>(np::round((t0 + static_cast<double>(k) * T) * ofs, 0));
    if (!(cen - w - r - a >= 0 && cen + w + r + sw < N)) continue;
    int64_t j1 = cen - w;
    double bmin = std::numeric_limits<double>::infinity();
    for (int64_t i = cen - w; i <= cen + w; ++i) {
      const double v = c[i + sw] - c[i];
      if (v < bmin) { bmin = v; j1 = i; }
    }
    const int64_t M = 2 * r + 1;
    dvec m(M);
    for (int64_t q = 0; q < M; ++q) {
      const int64_t i = j1 - r + q;
      m[q] = (c[i] - c[i - a]) / static_cast<double>(a) - (c[i + b] - c[i]) / static_cast<double>(b);
    }
    const int64_t j = std::min<int64_t>(std::max<int64_t>(static_cast<int64_t>(np::argmax(m)), 1), M - 2);
    const double y0 = m[j - 1], y1 = m[j], y2 = m[j + 1], den = y0 - 2 * y1 + y2;
    const double frac = den < 0 ? 0.5 * (y0 - y2) / den : 0.0;
    kv.push_back(static_cast<double>(k));
    te.push_back((static_cast<double>(j1 - r + j) + frac) / ofs);
  }
  if (kv.size() < 20) return std::nullopt;
  std::vector<uint8_t> keep(kv.size(), 1);
  dvec p, res(kv.size());
  double s = 0;
  for (int it = 0; it < 4; ++it) {   // VBI half-line pulses, click-hit lines: outliers
    dvec xk, yk;
    for (size_t i = 0; i < kv.size(); ++i)
      if (keep[i]) { xk.push_back(kv[i]); yk.push_back(te[i]); }
    p = np::polyfit(xk, yk, 1);
    dvec ar;
    for (size_t i = 0; i < kv.size(); ++i) {
      res[i] = te[i] - np::polyval(p, kv[i]);
      if (keep[i]) ar.push_back(std::fabs(res[i]));
    }
    s = 1.4826 * np::median(ar);
    size_t nk = 0;
    for (size_t i = 0; i < kv.size(); ++i) nk += keep[i] = std::fabs(res[i]) < std::max(3 * s, 0.05e-6);
    if (nk < 20) return std::nullopt;
  }
  double km = 0, rm = 0;
  size_t nk = 0;
  for (size_t i = 0; i < kv.size(); ++i)
    if (keep[i]) { km += kv[i]; rm += res[i]; ++nk; }
  km /= static_cast<double>(nk);
  rm /= static_cast<double>(nk);
  double sk = 0, sr = 0;
  for (size_t i = 0; i < kv.size(); ++i)
    if (keep[i]) { sk += (kv[i] - km) * (kv[i] - km); sr += (res[i] - rm) * (res[i] - rm); }
  const double se = std::sqrt(sr / static_cast<double>(nk)) / std::sqrt(std::max(sk, 1.0));
  return EdgeFit{p[1], p[0], se, s * 1e6};
}

// python _prior_blend: the block's line period weighed against the detector's (+-kPriorPpm); edges jittering
// kClockJitUs or more give no usable slope: the prior's period; a clean fit that disagrees by more than 4 combined
// sigmas is kept; sync phase held at mid-block
void FieldDemodulator::prior_blend(double& t0, double& T, double se, double dur, double jit_us) const {
  const double T0 = 1 / rate0_, sp = kPriorPpm * 1e-6 * T0;
  const double km = (dur / 2 - t0) / T;
  if (jit_us >= kClockJitUs) {
    t0 = t0 + km * (T - T0);
    T = T0;
    return;
  }
  if (std::fabs(T - T0) > 4 * std::hypot(se, sp)) return;
  const double Tn = se > 0 ? (T / (se * se) + T0 / (sp * sp)) / (1 / (se * se) + 1 / (sp * sp)) : T;
  t0 = t0 + km * (T - Tn);
  T = Tn;
}

// python _conceal: interference-burst samples refilled from CONCEAL_LINES lines earlier (later at the block start),
// in steps shorter than the shift; linear interpolation keeps the subcarrier phase
fvec FieldDemodulator::conceal(const fvec& x_in, double ofs) const {
  if (hit_.empty() || hit_.size() != x_in.size() || !clk_) return x_in;
  const double L = (std_ == "pal" ? 4.0 : 2.0) * clk_->second * ofs;
  const int64_t st = static_cast<int64_t>(L) - 1;
  if (st < 1) return x_in;
  fvec x(x_in);
  const int64_t n = static_cast<int64_t>(x.size());
  auto fill = [&](int64_t a, int64_t b, double sh) {
    for (int64_t q = a; q < b; ++q) {
      const double src = static_cast<double>(q) + sh;
      const auto i0 = static_cast<int64_t>(std::floor(src));
      const float f = static_cast<float>(src - static_cast<double>(i0));
      x[q] = x[i0] * (1.0f - f) + x[i0 + 1] * f;
    }
  };
  int64_t i = 0;
  while (i < n) {
    if (!hit_[i]) {
      ++i;
      continue;
    }
    int64_t t = i;
    while (t < n && hit_[t]) ++t;
    const int64_t s0 = i;
    if (static_cast<double>(s0) - L >= 0) {
      for (int64_t a = s0; a < t;) {
        const int64_t b = std::min(t, a + st);
        fill(a, b, -L);
        a = b;
      }
    } else if (static_cast<double>(t) + L + 1 < static_cast<double>(n)) {
      for (int64_t b = t; b > s0;) {
        const int64_t a = std::max(s0, b - st);
        fill(a, b, L);
        b = a;
      }
    }
    i = t;
  }
  return x;
}

// python _hit_lines: per line, an interference burst touches it (empty: no burst)
std::vector<uint8_t> FieldDemodulator::hit_lines(double ofs, double t0, double T, int64_t n_lines) const {
  if (hit_.empty()) return {};
  const int64_t N = static_cast<int64_t>(hit_.size());
  std::vector<int64_t> c(hit_.size() + 1, 0);
  for (size_t i = 0; i < hit_.size(); ++i) c[i + 1] = c[i] + hit_[i];
  std::vector<uint8_t> out(static_cast<size_t>(std::max<int64_t>(n_lines, 0)));
  auto at = [&](double v) {
    return std::min(std::max<int64_t>(static_cast<int64_t>(np::round(v * ofs, 0)), 0), N);
  };
  for (int64_t l = 0; l < n_lines; ++l)
    out[l] = c[at(t0 + static_cast<double>(l + 1) * T)] - c[at(t0 + static_cast<double>(l) * T)] > 0;
  return out;
}

// python _sync_noise: robust std (Hz) of the sync tip, each line's own level removed
double FieldDemodulator::sync_noise(const fvec& d, double ofs, double t0, double T, int64_t n_lines) const {
  constexpr int K = 24;
  dvec u = np::linspace(1.0e-6, 3.8e-6, K), dev;
  dev.reserve(static_cast<size_t>(n_lines) * K);
  dvec row(K);
  for (int64_t l = 0; l < n_lines; ++l) {
    for (int q = 0; q < K; ++q) row[q] = interp_index(d, (t0 + static_cast<double>(l) * T + u[q]) * ofs);
    const double med = np::median(row);
    for (int q = 0; q < K; ++q) dev.push_back(std::fabs(row[q] - med));
  }
  return 1.4826 * np::median(dev);
}

// ---- colour -----------------------------------------------------------------------------------
void FieldDemodulator::chroma(const fvec& d_in, double ofs, VideoFrame& fr, const fvec* dw_in, bool check_noise) const {
  if (!timing_) return;
  const Timing& tm = *timing_;
  const double cut = std::min(5.8e6, 0.45 * ofs);
  fvec dclean, dwclean;
  const fvec* dp = &d_in;
  const fvec* dwp = dw_in;
  if (!tracks_.empty() && have_harm_ && e1_[0].z.size() == d_in.size()) {
    // the plain discriminator's harmonics are its own; the weighted one's were fitted before its low-pass
    const fvec m0 = tone_synth(ofs, harmonics(d_in, ofs, cut));
    dclean.resize(d_in.size());
    for (size_t i = 0; i < d_in.size(); ++i) dclean[i] = d_in[i] - m0[i];
    dp = &dclean;
    if (dw_in) {
      const fvec m1 = tone_synth(ofs, harm_, 95, cut);
      dwclean.resize(dw_in->size());
      for (size_t i = 0; i < dw_in->size(); ++i) dwclean[i] = (*dw_in)[i] - m1[i];
      dwp = &dwclean;
    }
  }
  const fvec& d = *dp;
  const Chroma& C = chroma_standard(std_);
  const double T = tm.T;
  const FrameMap& fm = tm.fmap;
  int64_t n0 = std::numeric_limits<int64_t>::max(), n1 = -1;
  for (const auto* v : {&fm.pri, &fm.sec})
    for (int64_t x : *v)
      if (x >= 1) {
        n0 = std::min(n0, x);
        n1 = std::max(n1, x);
      }
  if (n1 < 0) {
    fr.meta["color"] = false;
    return;
  }
  double depth = tm.black - tm.sync;   // luma "black" = blanking (porch)
  const size_t L = static_cast<size_t>(n1 - n0 + 2), G = kLineGrid;   // lines n0-1 .. n1
  const int64_t first = n0 - 1;
  dvec tau(G);
  for (size_t j = 0; j < G; ++j) tau[j] = static_cast<double>(j) * (T / kLineGrid);
  auto tl = [&](size_t r, size_t j) { return (tm.t0 + static_cast<double>(first + static_cast<int64_t>(r)) * T) + tau[j]; };
  if (!(tl(L - 1, G - 1) * ofs < static_cast<double>(d.size()) - 1) || depth <= 0) {
    fr.meta["color"] = false;
    return;
  }
  if (tm.noise > kNoisyColor) {   // chroma is noise: grey beats colour
    fr.meta["color"] = false;
    fr.meta["color_killer"] = "noise";
    color_on_ = false;
    return;
  }
  if (check_noise) {   // chroma from another slice than the luma (NTSC, equalised): its own noise
    const auto n_l = static_cast<int64_t>((static_cast<double>(d.size()) / ofs - tm.t0) / T) - 1;
    if (sync_noise(d, ofs, tm.t0, T, n_l) / std::max(tm.white - tm.black, 1e-9) > kNoisyColor) {
      fr.meta["color"] = false;
      fr.meta["color_killer"] = "noise";
      color_on_ = false;
      return;
    }
  }
  const double w = (-2 * kPi) * (C.k / T), w_off = (-2 * kPi) * (C.k / T - 1.0e6);
  ChromaScratch& sc = chroma_scratch();
  dvec& R = sc.R;
  cdv& lo = sc.lo;
  cdv& Cx = sc.Cx;
  R.resize(L * G);
  lo.resize(L * G);
  Cx.resize(L * G);
  const dvec h = sig::firwin(95, 1.0e6, static_cast<double>(kLineGrid) / T);
  const int64_t H = static_cast<int64_t>(h.size()), hoff = (H - 1) / 2, Gi = static_cast<int64_t>(G);
  dvec tau_us(G);
  for (size_t j = 0; j < G; ++j) tau_us[j] = tau[j] * 1e6;
  constexpr size_t NS = sizeof(kBurstShiftUs) / sizeof(kBurstShiftUs[0]);
  std::vector<size_t> bgs[NS];
  for (size_t q = 0; q < NS; ++q)
    for (size_t j = 0; j < G; ++j)
      if (tau_us[j] >= C.burst_us0 + kBurstShiftUs[q] && tau_us[j] < C.burst_us1 + kBurstShiftUs[q]) bgs[q].push_back(j);
  cdv zbs[NS], zofs[NS];
  for (size_t q = 0; q < NS; ++q) {
    zbs[q].resize(L);
    zofs[q].resize(L);
  }
  // 'same' convolution along the line; firwin is symmetric (h[k] = h[H-1-k], H odd): the line
  // zero-padded by hoff on both sides, mirrored taps folded (half the products)
  // In float, real and imaginary parts apart, tap-major (the inner loop over the line vectorises).
  std::vector<float> hf(h.begin(), h.end());
  auto conv_row = [&](const cd* m, cd* out) {
    const size_t P = static_cast<size_t>(Gi + 2 * hoff), Gs = static_cast<size_t>(Gi);
    std::vector<float> re(P, 0.0f), im(P, 0.0f), ore(Gs, 0.0f), oim(Gs, 0.0f);
    for (size_t i = 0; i < Gs; ++i) {
      re[i + hoff] = static_cast<float>(m[i].real());
      im[i + hoff] = static_cast<float>(m[i].imag());
    }
    // out[i] = h[hoff] m[i] + sum_k h[k] (m[i + hoff - k] + m[i - hoff + k]); m[q] = pad[q + hoff]
    for (int64_t k = 0; k < hoff; ++k) {
      const float hk = hf[k];
      const float *ra = &re[2 * hoff - k], *rb = &re[k], *ia = &im[2 * hoff - k], *ib = &im[k];
      for (size_t i = 0; i < Gs; ++i) {
        ore[i] += hk * (ra[i] + rb[i]);
        oim[i] += hk * (ia[i] + ib[i]);
      }
    }
    const float hc = hf[hoff];
    for (size_t i = 0; i < Gs; ++i) out[i] = cd(ore[i] + hc * re[i + hoff], oim[i] + hc * im[i + hoff]);
  };
  parallel_for(L, [&](size_t r) {
    double* Rr = &R[r * G];
    cd* lr = &lo[r * G];
    cdv m(G);
    // the line-locked subcarrier by a phasor recurrence, re-anchored every 64 samples (cos / sin
    // per sample cost more than the rest of the line)
    const cd stp(std::cos(w * (T / kLineGrid)), std::sin(w * (T / kLineGrid)));
    cd p(1, 0);
    for (size_t j = 0; j < G; ++j) {
      const double t = tl(r, j);
      Rr[j] = interp_index(d, t * ofs);
      if (j % 64 == 0) p = cd(std::cos(w * t), std::sin(w * t));
      lr[j] = p;
      p = cd(p.real() * stp.real() - p.imag() * stp.imag(), p.real() * stp.imag() + p.imag() * stp.real());
      m[j] = 2 * Rr[j] * lr[j];
    }
    conv_row(m.data(), &Cx[r * G]);
    // burst phasor from the gate alone; reference: the same gate 1 MHz below the subcarrier
    for (size_t q = 0; q < NS; ++q) {
      const std::vector<size_t>& bg = bgs[q];
      double mean = 0;
      for (size_t j : bg) mean += Rr[j];
      mean /= static_cast<double>(bg.size());
      cd z = 0, zo = 0;
      for (size_t j : bg) {
        const double g = Rr[j] - mean;
        const double po = w_off * tl(r, j);
        z += 2 * g * lr[j];
        zo += 2 * g * cd(std::cos(po), std::sin(po));
      }
      zbs[q][r] = z / static_cast<double>(bg.size());
      zofs[q][r] = zo / static_cast<double>(bg.size());
    }
  });
  // comb Y/C separation: luma near the subcarrier flips sign every `step` lines in the demodulated
  // chroma, the colour does not (python COMB_STEP)
  const size_t step = std_ == "pal" ? 2 : 1;
  dvec& ca = sc.ca;
  dvec& cb = sc.cb;
  {
    dvec& Yr = sc.Yr;
    Yr.resize(L * G);
    parallel_for(L, [&](size_t r) {   // Re(Cx conj(lo)) = Re Cx Re lo + Im Cx Im lo
      for (size_t i = r * G; i < (r + 1) * G; ++i) Yr[i] = R[i] - (Cx[i].real() * lo[i].real() + Cx[i].imag() * lo[i].imag());
    });
    comb_weights(Yr, L, G, step, (C.white_per_sync - C.black_per_sync) * depth, ca, cb);
    comb(Cx, ca, cb, L, G, step, sc.tmp);
    Cx.swap(sc.tmp);
  }
  const size_t nr = L - 1;
  // field burst: |mean zb[l] conj zb[l-2]| is the burst power with the noise averaged out; the
  // reference floored at its noise expectation; the gate offset with the strongest burst kept
  const double nb = static_cast<double>(L >= 2 ? L - 2 : 0);
  double field = -1;
  size_t qb = 0;
  for (size_t q = 0; q < NS; ++q) {
    cd pb = 0, po = 0;
    double p2 = 0;
    for (size_t r = 2; r < L; ++r) {
      pb += zbs[q][r] * std::conj(zbs[q][r - 2]);
      po += zofs[q][r] * std::conj(zofs[q][r - 2]);
    }
    for (size_t r = 0; r < L; ++r) p2 += std::norm(zofs[q][r]);
    const double pof = std::max(std::abs(po) / nb, p2 / static_cast<double>(L) / std::sqrt(std::max(nb, 1.0)));
    const double f = std::sqrt((std::abs(pb) / nb) / std::max(pof, 1e-18));
    if (f > field) {
      field = f;
      qb = q;
    }
  }
  const cdv& zb = zbs[qb];
  dvec ratio(L);
  for (size_t r = 0; r < L; ++r) ratio[r] = std::abs(zb[r]) / std::max(std::abs(zofs[qb][r]), 1e-9);
  fr.meta["color"] = false;
  fr.meta["burst_ratio"] = py_round(np::median(dvec(ratio.begin() + 1, ratio.end())), 2);
  fr.meta["burst_field"] = py_round(field, 2);
  fr.meta["burst_gate_us"] = kBurstShiftUs[qb];
  double swing = 0;
  if (std_ == "pal" && L >= 2) {
    cd s = 0;
    for (size_t r = 1; r < L; ++r) {
      const cd q = zb[r] * std::conj(zb[r - 1]);
      const cd u = q / std::max(std::abs(q), 1e-30);
      s += ((r - 1) % 2 == 0) ? u : -u;
    }
    swing = std::abs(s) / static_cast<double>(L - 1);
    fr.meta["burst_swing"] = py_round(swing, 3);
  }
  // hysteresis: kept down to kBurstHold / kSwingHold once on
  if (!(field >= (color_on_ ? kBurstHold : kBurstMin)) && !(swing >= (color_on_ ? kSwingHold : kSwingMin))) {
    color_on_ = false;
    return;
  }
  // phase reference: the burst averaged over same-parity neighbours (+-kBurstSmooth)
  cdv zs(L);
  for (size_t par = 0; par < 2; ++par) {
    cdv c(1, 0);
    for (size_t r = par; r < L; r += 2) c.push_back(c.back() + zb[r]);
    const int64_t n = static_cast<int64_t>(c.size()) - 1;
    for (int64_t i = 0; i < n; ++i) {
      const int64_t a = std::max<int64_t>(i - kBurstSmooth, 0), b = std::min<int64_t>(i + kBurstSmooth + 1, n);
      zs[par + 2 * static_cast<size_t>(i)] = (c[b] - c[a]) / static_cast<double>(b - a);
    }
  }
  // burst sin(ph + theta) mixes to e^{j(theta - pi/2)}: NTSC theta = pi, PAL pi +- pi/4
  const bool pal = std_ == "pal";
  cdv zn(L);
  dvec zs_abs;
  for (size_t r = 0; r < L; ++r) {
    zn[r] = zs[r] / std::max(std::abs(zs[r]), 1e-9);
    if (r > 0) zs_abs.push_back(std::abs(zs[r]));
  }
  cdv rot(nr);
  dvec sw(nr, 1.0);
  for (size_t i = 0; i < nr; ++i) {
    const cd ref = pal ? zn[i + 1] + zn[i] : zn[i + 1];
    if (pal) sw[i] = std::arg(zn[i + 1] * std::conj(ref)) < 0 ? 1.0 : -1.0;   // +V: burst at +135 deg (BT.470)
    rot[i] = std::exp(cd(0, -1) * (std::arg(ref) - kPi / 2));
  }
  const double a_us = p_.active_us0, len_us = p_.active_len_us;
  dvec ju(kVideoWidth), jidx(G);
  for (size_t j = 0; j < G; ++j) jidx[j] = static_cast<double>(j);
  for (int c = 0; c < kVideoWidth; ++c) ju[c] = np::interp(a_us + c * (len_us / kVideoWidth), tau_us, jidx);
  auto grid_row = [&](const double* A, double* out) {
    for (int c = 0; c < kVideoWidth; ++c) {
      const size_t j0 = std::min<size_t>(static_cast<size_t>(ju[c]), G - 2);
      const double f = ju[c] - static_cast<double>(j0);
      out[c] = A[j0] * (1 - f) + A[j0 + 1] * f;
    }
  };
  // luma (chroma removed): from the weighted discriminator when given
  dmat Yhz(nr, kVideoWidth);
  if (dwp) {   // its chroma on every line, combed as Cx, then removed
    dvec& Rw = sc.Rw;
    cdv& Cw = sc.Cw;
    Rw.resize(L * G);
    Cw.resize(L * G);
    parallel_for(L, [&](size_t r) {
      cdv m(G);
      for (size_t j = 0; j < G; ++j) {
        Rw[r * G + j] = interp_index(*dwp, tl(r, j) * ofs);
        m[j] = 2 * Rw[r * G + j] * lo[r * G + j];
      }
      conv_row(m.data(), &Cw[r * G]);
    });
    comb(Cw, ca, cb, L, G, step, sc.tmp);
    Cw.swap(sc.tmp);
    parallel_for(nr, [&](size_t i) {
      const size_t r = i + 1;
      dvec y(G);
      for (size_t j = 0; j < G; ++j) y[j] = Rw[r * G + j] - (Cw[r * G + j] * std::conj(lo[r * G + j])).real();
      grid_row(y.data(), Yhz.row(i));
    });
  } else {
    parallel_for(nr, [&](size_t i) {
      const size_t r = i + 1;
      dvec y(G);
      for (size_t j = 0; j < G; ++j) y[j] = R[r * G + j] - (Cx[r * G + j] * std::conj(lo[r * G + j])).real();
      grid_row(y.data(), Yhz.row(i));
    });
  }
  // levels from the sync depth; a luma whiter than kSyncCompressed x that white: compressed sync
  auto levels = [&](double dp_, double& bl, double& sp) {
    bl = tm.black + C.black_per_sync * dp_;
    sp = (C.white_per_sync - C.black_per_sync) * dp_;
  };
  double black, span;
  levels(depth, black, span);
  dvec pool;
  {
    std::vector<uint8_t> need(nr, 0);
    for (const auto* v : {&fm.pri, &fm.sec})
      for (int64_t x : *v)
        if (x >= 1) need[static_cast<size_t>(x - n0)] = 1;
    for (size_t i = 0; i < nr; ++i)
      if (need[i]) pool.insert(pool.end(), Yhz.row(i), Yhz.row(i) + kVideoWidth);
  }
  const double wy = np::percentile(pool, 99.5);
  const bool compressed = wy - black > kSyncCompressed * span;
  if (compressed) {
    depth *= (wy - black) / span;
    levels(depth, black, span);
  }
  fr.meta["sync_compressed"] = compressed;
  // ACC: the burst is burst_per_sync x the sync depth; chroma to luma units (white - black = 1)
  const double acc = C.burst_per_sync * depth / np::median(zs_abs) / span;
  dmat Y(nr, kVideoWidth), U(nr, kVideoWidth), V(nr, kVideoWidth);
  parallel_for(nr, [&](size_t i) {
    const size_t r = i + 1;
    const cd s = rot[i] * acc;
    const cd sp = (i == 0 ? rot[0] : rot[i - 1]) * acc;
    const double swp = i == 0 ? -sw[0] : sw[i - 1];
    dvec Ul(G), Vl(G);
    for (size_t j = 0; j < G; ++j) {
      const cd cn = Cx[r * G + j] * s;
      double u = -cn.imag(), v = cn.real() * sw[i];
      if (pal) {   // delay line
        const cd cp = Cx[(r - 1) * G + j] * sp;
        u = 0.5 * (u - cp.imag());
        v = 0.5 * (v + cp.real() * swp);
      }
      Ul[j] = u;
      Vl[j] = v;
    }
    grid_row(Ul.data(), U.row(i));
    grid_row(Vl.data(), V.row(i));
    for (int c = 0; c < kVideoWidth; ++c) Y(i, c) = (Yhz(i, c) - black) / span;
  });
  // FM noise rises with frequency: chroma confetti; a 3x3 median at half the width on U, V
  U = chroma_median(U);
  V = chroma_median(V);
  if (tm.med) Y = noisy_luma(Y, tm.med);
  fmat st(nr, 3 * kVideoWidth);
  for (size_t i = 0; i < nr; ++i)
    for (int c = 0; c < kVideoWidth; ++c) {
      st(i, 3 * c) = static_cast<float>(Y(i, c));
      st(i, 3 * c + 1) = static_cast<float>(U(i, c));
      st(i, 3 * c + 2) = static_cast<float>(V(i, c));
    }
  const fmat F = weave(st, n0, fm, 3);
  // edge-preserving noise reduction: U, V guided by the luma, the luma by itself (python CHROMA_GF, LUMA_GF)
  fmat Y0(F.rows, kVideoWidth), Uf(F.rows, kVideoWidth), Vf(F.rows, kVideoWidth), Yf;
  each(F.rows * kVideoWidth, [&](size_t i) {
    Y0.data[i] = F.data[3 * i];
    Uf.data[i] = F.data[3 * i + 1];
    Vf.data[i] = F.data[3 * i + 2];
  });
  {
    const Guide gc = make_guide(Y0, kChromaGfRy, kChromaGfRx);
    guided(gc, &Uf, kChromaGfEps, Uf);
    guided(gc, &Vf, kChromaGfEps, Vf);
    guided(make_guide(Y0, kLumaGfRy, kLumaGfRx), nullptr, (kLumaGfK * tm.noise) * (kLumaGfK * tm.noise), Yf);
  }
  // soft colour killer (python COLOR_GAIN_K): saturation x (r^2 - 1) / (r^2 - 1 + K), r the per-line burst /
  // off-subcarrier ratio (noise alone ~1)
  const double r2 = std::max(std::pow(np::median(dvec(ratio.begin() + 1, ratio.end())), 2) - 1.0, 0.0);
  const double gain = kColorGainK > 0 ? r2 / (r2 + kColorGainK) : 1.0;
  const float gf = static_cast<float>(gain);
  fr.rgb.assign(F.rows * kVideoWidth * 3, 0);
  for (size_t i = 0; i < F.rows * kVideoWidth; ++i) {
    const float y = Yf.data[i], u = Uf.data[i] * gf, v = Vf.data[i] * gf;
    const float rgb[3] = {y + 1.140f * v, y - 0.395f * u - 0.581f * v, y + 2.032f * u};
    for (int q = 0; q < 3; ++q) fr.rgb[i * 3 + q] = static_cast<uint8_t>(std::min(std::max(rgb[q], 0.0f), 1.0f) * 255.0f);
  }
  fr.meta["color"] = true;
  fr.meta["color_gain"] = py_round(gain, 2);
  color_on_ = true;
}

}  // namespace si::rx::analog_vtx
