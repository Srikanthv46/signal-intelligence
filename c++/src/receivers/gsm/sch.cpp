#include "receivers/gsm/sch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "core/bands_india.hpp"
#include "core/fft.hpp"
#include "core/npcompat.hpp"
#include "core/parallel.hpp"
#include "core/spectrogram.hpp"

namespace si::rx::gsm {

namespace {

constexpr uint8_t kTsSch[64] = {1, 0, 1, 1, 1, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1,
                                0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0, 0,
                                0, 1, 0, 1, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 1, 1};

// convolutional encoder tables (python _conv_encode_tables)
struct Tables {
  int nxt[16][2];
  int out[16][2][2];
};
const Tables& tables() {
  static const Tables t = [] {
    Tables x{};
    for (int s = 0; s < 16; ++s)
      for (int b = 0; b < 2; ++b) {
        const int reg = (b << 4) | s;
        int d[5];
        for (int i = 0; i < 5; ++i) d[i] = (reg >> (4 - i)) & 1;
        x.out[s][b][0] = d[0] ^ d[3] ^ d[4];
        x.out[s][b][1] = d[0] ^ d[1] ^ d[3] ^ d[4];
        x.nxt[s][b] = reg >> 1;
      }
    return x;
  }();
  return t;
}

}  // namespace

const std::vector<std::string>& gsm_bands() {
  static const std::vector<std::string> b = {"b8_dl", "b3_dl"};
  return b;
}

std::optional<std::pair<int, double>> arfcn_freq(double f) {
  const auto a = bands::gsm_arfcn(f);
  if (!a) return std::nullopt;
  const double fr = *a < 512 ? 935e6 + 0.2e6 * *a : 1805.2e6 + 0.2e6 * (*a - 512);
  return std::make_pair(*a, fr);
}

namespace {

// python find_fcch on complex64 (slice output) or complex128 (CFO-corrected) input: |y|^2 in the input precision
template <class C>
std::optional<Fcch> find_fcch_impl(const std::vector<C>& y, int64_t win, double min_pur) {
  using R = typename C::value_type;
  const int64_t n = static_cast<int64_t>(y.size());
  if (n < win) return std::nullopt;
  // z = y * exp(-2j pi F n / OFS): phase ((-2 pi F) * n) * (1/OFS) (numpy complex / real)
  const double a = -(2.0 * kPi) * kFFcch, inv = 1.0 / kOfs;
  cdvec z(n);
  std::vector<R> p(n);
  for (int64_t i = 0; i < n; ++i) {
    const double ph = (a * static_cast<double>(i)) * inv;
    z[i] = np::cmul(cd(y[i].real(), y[i].imag()), cd(std::cos(ph), std::sin(ph)));
    const R m = np::cabs(y[i]);
    p[i] = m * m;
  }
  // valid convolutions with ones(win): running sums re-anchored every 64 outputs
  const int64_t nv = n - win + 1;
  dvec r(nv);
  cd cs(0, 0);
  double es = 0;
  for (int64_t i = 0; i < nv; ++i) {
    if (i % 64 == 0) {
      cs = cd(0, 0);
      es = 0;
      for (int64_t j = 0; j < win; ++j) {
        cs += z[i + j];
        es += static_cast<double>(p[i + j]);
      }
    } else {
      cs = cs + z[i + win - 1] - z[i - 1];
      es = es + static_cast<double>(p[i + win - 1]) - static_cast<double>(p[i - 1]);
    }
    const double e = es * static_cast<double>(win);
    const double c = np::cabs(cs);
    r[i] = c * c / (e + 1e-30);
  }
  const int64_t k = static_cast<int64_t>(np::argmax(r.data(), r.size()));
  if (r[k] < min_pur) return std::nullopt;
  // burst start: the tone summed over a whole burst (148 symbols) peaks when aligned with the burst
  const int64_t nb = 148 * kSps;
  const int64_t a0 = std::max<int64_t>(0, k - nb), b0 = std::min<int64_t>(n - nb, k + win);
  int64_t s0 = k;
  if (b0 >= a0) {
    cdvec cs(static_cast<size_t>(b0 + nb - a0 + 1));
    cs[0] = cd(0, 0);
    for (int64_t i = a0; i < b0 + nb; ++i) cs[i - a0 + 1] = cs[i - a0] + z[i];
    double bv = -1;
    for (int64_t j = 0; j <= b0 - a0; ++j) {
      const double v = np::cabs(cs[j + nb] - cs[j]);
      if (v > bv) {
        bv = v;
        s0 = a0 + j;
      }
    }
  }
  cdvec prod(win - 1);
  for (int64_t i = 0; i + 1 < win; ++i) prod[i] = np::cmul(z[k + i + 1], std::conj(z[k + i]));
  const cd sm = np::pairwise_sum(prod.data(), prod.size());
  const double cfo = std::atan2(sm.imag(), sm.real()) * kOfs / (2 * kPi);
  return Fcch{s0, cfo, r[k]};
}

}  // namespace

std::optional<Fcch> find_fcch(const cfvec& y, int64_t win, double min_pur) { return find_fcch_impl(y, win, min_pur); }
std::optional<Fcch> find_fcch(const cdvec& y, int64_t win, double min_pur) { return find_fcch_impl(y, win, min_pur); }

namespace {

// python _peak_hz: parabolic interpolation of the power-spectrum peak at bin j on log power (input precision)
template <class R>
double peak_hz(const std::vector<R>& p, int64_t j, int64_t nfft) {
  double l[3];
  for (int d = -1; d <= 1; ++d) {
    const R v = p[static_cast<size_t>((j + d + nfft) % nfft)] + static_cast<R>(1e-30);
    l[d + 1] = static_cast<double>(std::log(v));
  }
  const double den = l[0] - 2 * l[1] + l[2];
  const double d = den < 0 ? 0.5 * (l[0] - l[2]) / den : 0.0;
  const double f = j < nfft / 2 ? static_cast<double>(j) : static_cast<double>(j - nfft);
  return (f + d) * kOfs / static_cast<double>(nfft);
}

// y * exp(-2j pi cfo n / OFS) in complex128 (numpy complex / real: phase ((-2 pi cfo) * n) * (1/OFS))
cdvec rotate(const cfvec& y, double cfo) {
  const double a = -(2.0 * kPi) * cfo, inv = 1.0 / kOfs;
  cdvec out(y.size());
  for (size_t i = 0; i < y.size(); ++i) {
    const double ph = (a * static_cast<double>(i)) * inv;
    out[i] = np::cmul(cd(y[i].real(), y[i].imag()), cd(std::cos(ph), std::sin(ph)));
  }
  return out;
}

}  // namespace

double fcch_cfo_refine(const cfvec& y, int64_t s0, double cfo) {
  constexpr int64_t L = 560, nfft = 16384;
  const int64_t a = s0 + 8;
  if (a < 0 || a + L > static_cast<int64_t>(y.size())) return cfo;
  const double ar = -(2.0 * kPi) * (kFFcch + cfo), inv = 1.0 / kOfs;
  cdvec z(L);
  for (int64_t i = 0; i < L; ++i) {
    const double ph = (ar * static_cast<double>(i + a)) * inv;
    z[i] = np::cmul(cd(y[a + i].real(), y[a + i].imag()), cd(std::cos(ph), std::sin(ph)));
  }
  const cdvec X = fft::fft(z.data(), static_cast<size_t>(L), static_cast<size_t>(nfft));
  dvec P(nfft);
  for (int64_t k = 0; k < nfft; ++k) {
    const double v = np::cabs(X[k]);
    P[k] = v * v;
  }
  const int64_t m = static_cast<int64_t>(600.0 / kOfs * static_cast<double>(nfft));
  int64_t kb = -1;
  auto take = [&](int64_t k) {
    if (kb < 0 || P[k] > P[kb]) kb = k;
  };
  for (int64_t k = nfft - m; k < nfft; ++k) take(k);
  for (int64_t k = 0; k <= m; ++k) take(k);
  return cfo + peak_hz(P, kb, nfft);
}

std::optional<Fcch> find_fcch_cfo(const cfvec& y, double max_cfo, double min_pur) {
  const int64_t win = kFcchWin, hop = kFcchWin / 4, nfft = static_cast<int64_t>(kFcchNfft);
  const int64_t len = static_cast<int64_t>(y.size());
  const int64_t m = (len - win) / hop + 1;
  if (len < win || m < 1) return std::nullopt;
  const dvec f = fft::fftfreq(kFcchNfft, 1.0 / kOfs);
  std::vector<int64_t> sel;
  for (int64_t k = 0; k < nfft; ++k)
    if (std::fabs(f[k] - kFFcch) <= max_cfo) sel.push_back(k);
  if (sel.empty()) return std::nullopt;
  // per frame: |np.fft.fft(frame, 2048)|^2 (complex64 -> float32), frame energy sum(|frame|^2) * win + 1e-30 (float32)
  struct Best {
    float pur = -1;
    int64_t i = 0, j = 0;
  };
  std::vector<Best> best_of(static_cast<size_t>(m));
  parallel_for(static_cast<size_t>(m), [&](size_t i) {
    const cf* fr = y.data() + static_cast<int64_t>(i) * hop;
    fvec a2(static_cast<size_t>(win));
    for (int64_t t = 0; t < win; ++t) {
      const float v = np::cabs(fr[t]);
      a2[t] = v * v;
    }
    float e = np::pairwise_sum(a2.data(), a2.size()) * static_cast<float>(win);
    e = e + 1e-30f;
    const cfvec X = fft::np_fft(fr, static_cast<size_t>(win), kFcchNfft);
    Best b;
    for (size_t jj = 0; jj < sel.size(); ++jj) {
      const float v = np::cabs(X[sel[jj]]);
      const float pur = (v * v) / e;
      if (pur > b.pur) b = {pur, static_cast<int64_t>(i), static_cast<int64_t>(jj)};
    }
    best_of[i] = b;
  });
  Best b = best_of[0];
  for (const Best& x : best_of)
    if (x.pur > b.pur) b = x;  // first maximum in row-major order (np.argmax)
  if (b.pur < static_cast<float>(std::min(kFcchScreen, 0.9 * min_pur))) return std::nullopt;
  const cf* fr = y.data() + b.i * hop;
  const cfvec X = fft::np_fft(fr, static_cast<size_t>(win), kFcchNfft);
  fvec Xp(kFcchNfft);
  for (size_t k = 0; k < kFcchNfft; ++k) {
    const float v = np::cabs(X[k]);
    Xp[k] = v * v;
  }
  const double cfo0 = peak_hz(Xp, sel[b.j], nfft) - kFFcch;
  const cdvec y2 = rotate(y, cfo0);
  const int64_t a0 = std::max<int64_t>(0, b.i * hop - win);
  const int64_t a1 = std::min<int64_t>(len, b.i * hop + 2 * win + 148 * kSps);
  const auto fc = find_fcch(cdvec(y2.begin() + a0, y2.begin() + std::max(a0, a1)), win, min_pur);
  if (!fc) return std::nullopt;
  const int64_t s0 = fc->start + a0;
  const int64_t e1 = std::min<int64_t>(len, s0 + win);
  const cdvec P = fft::fft(y2.data() + s0, static_cast<size_t>(std::max<int64_t>(e1 - s0, 0)), kFcchNfft);
  dvec Pp(kFcchNfft);
  for (size_t k = 0; k < kFcchNfft; ++k) {
    const double v = np::cabs(P[k]);
    Pp[k] = v * v;
  }
  int64_t kbest = -1;
  for (int64_t k = 0; k < nfft; ++k)
    if (std::fabs(f[k] - kFFcch) <= 2 * kOfs / static_cast<double>(nfft) && (kbest < 0 || Pp[k] > Pp[kbest])) kbest = k;
  const double cfo1 = cfo0 + peak_hz(Pp, kbest, nfft) - kFFcch;
  return Fcch{s0, fcch_cfo_refine(y, s0, cfo1), fc->purity};
}

namespace {

constexpr int kSchTsAt = 42;
const cd kRot[4] = {cd(1, 0), cd(0, -1), cd(-1, 0), cd(0, 1)};  // j^-n
double a_ts(int i) { return 1.0 - 2.0 * kTsSch[i]; }
// python _A_KNOWN: tails (+1) and the training sequence; NaN = unknown
double a_known(int t) {
  if (t <= 2 || t >= 145) return 1.0;
  if (t >= kSchTsAt && t < kSchTsAt + 64) return a_ts(t - kSchTsAt);
  return std::nan("");
}

// python _sch_bcjr: max-log BCJR, observations o_t = v[t-2] = sum_m g[m] a_{t-m}, t = 4..147, 16 states
dvec sch_bcjr(const cdvec& v, const cdvec& g, double nv) {
  constexpr int S = 16;
  constexpr double NEG = -1e30;
  auto sg = [](int s, int j) { return 1.0 - 2.0 * ((s >> j) & 1); };
  cd e[S][2];
  for (int s = 0; s < S; ++s) {
    cd acc(0, 0);
    for (int j = 0; j < 4; ++j) acc += sg(s, j) * g[j];
    e[s][0] = acc + g[4];
    e[s][1] = acc - g[4];
  }
  std::vector<std::array<std::array<double, 2>, S>> gam(148);
  for (int t = 0; t < 148; ++t)
    for (int s = 0; s < S; ++s) gam[t][s] = {0.0, 0.0};
  for (int t = 4; t < 148; ++t)
    for (int s = 0; s < S; ++s)
      for (int b = 0; b < 2; ++b) {
        const double d = np::cabs(v[t - 2] - e[s][b]);
        gam[t][s][b] = -(d * d) / nv;
      }
  std::vector<std::array<double, S>> mask(148), alpha(148), beta(148);
  for (int t = 0; t < 148; ++t) {
    const double kn = a_known(t);
    for (int s = 0; s < S; ++s) {
      mask[t][s] = std::isnan(kn) || sg(s, 0) == kn ? 0.0 : NEG;
      alpha[t][s] = NEG;
      beta[t][s] = 0.0;
    }
  }
  for (int s = 0; s < S; ++s) alpha[3][s] = ((s & 14) == 0 ? 0.0 : NEG) + mask[3][s];
  for (int t = 4; t < 148; ++t) {
    double mx = -std::numeric_limits<double>::infinity();
    for (int s = 0; s < S; ++s) {
      const double x0 = alpha[t - 1][s >> 1] + gam[t][s][0], x1 = alpha[t - 1][(s >> 1) | 8] + gam[t][s][1];
      alpha[t][s] = std::max(x0, x1) + mask[t][s];
      mx = std::max(mx, alpha[t][s]);
    }
    for (int s = 0; s < S; ++s) alpha[t][s] -= mx;
  }
  for (int t = 147; t > 3; --t) {
    std::array<double, S> val, nb;
    for (int s = 0; s < S; ++s) val[s] = beta[t][s] + mask[t][s];
    double mx = -std::numeric_limits<double>::infinity();
    for (int p = 0; p < S; ++p) {
      const int s0 = (p << 1) & 15, bp = p >> 3;
      nb[p] = std::max(val[s0] + gam[t][s0][bp], val[s0 | 1] + gam[t][s0 | 1][bp]);
      mx = std::max(mx, nb[p]);
    }
    for (int p = 0; p < S; ++p) beta[t - 1][p] = nb[p] - mx;
  }
  dvec llr(148, 0.0);
  for (int t = 3; t < 148; ++t) {
    double mp = -std::numeric_limits<double>::infinity(), mn = mp;
    for (int s = 0; s < S; ++s) {
      const double m = alpha[t][s] + beta[t][s];
      if ((s & 1) == 0)
        mp = std::max(mp, m);
      else
        mn = std::max(mn, m);
    }
    llr[t] = mp - mn;
  }
  return llr;
}

}  // namespace

std::optional<SchSync> sch_sync(const cdvec& y, int64_t start, int search) {
  const int64_t n = static_cast<int64_t>(y.size());
  std::optional<SchSync> best;
  cdvec v(64);
  dvec a2(64);
  for (int64_t off = -search * kSps; off <= search * kSps; ++off) {
    const int64_t s = start + off;
    if (s < 0 || s + 148 * kSps > n) continue;
    for (int i = 0; i < 64; ++i) {
      v[i] = np::cmul(y[s + kSps * (kSchTsAt + i)], kRot[(kSchTsAt + i) % 4]) * a_ts(i);
      const double m = np::cabs(np::cmul(y[s + kSps * (kSchTsAt + i)], kRot[(kSchTsAt + i) % 4]));
      a2[i] = m * m;
    }
    const double c = np::cabs(np::pairwise_sum(v.data(), v.size())) /
                     (std::sqrt(64 * np::pairwise_sum(a2.data(), a2.size())) + 1e-30);
    if (!best || c > best->corr) best = SchSync{s, c};
  }
  return best;
}

std::optional<SchMlse> demod_sch_mlse(const cdvec& y, int64_t start, int search) {
  const auto sy = sch_sync(y, start, search);
  if (!sy || sy->corr < kSchCorrMin) return std::nullopt;
  const int64_t s = sy->sample;
  cdvec v(148);
  for (int i = 0; i < 148; ++i) v[i] = np::cmul(y[s + i * kSps], kRot[i % 4]);
  constexpr int R = 60, T = 5;
  dmat A(R, T, 0.0);
  cdvec rhs(R);
  for (int r = 0; r < R; ++r) {
    const int i = kSchTsAt + 2 + r;
    for (int m = 0; m < T; ++m) A(r, m) = a_known(i + 2 - m);
    rhs[r] = v[i];
  }
  const cdvec g = np::lstsq_x(A, rhs);
  dvec res(R);
  for (int r = 0; r < R; ++r) {
    cd p(0, 0);
    for (int m = 0; m < T; ++m) p += A(r, m) * g[m];
    const double d = np::cabs(rhs[r] - p);
    res[r] = d * d;
  }
  const double nv = np::pairwise_sum(res.data(), res.size()) / R * R / (R - T) + 1e-12;
  const dvec llr = sch_bcjr(v, g, nv);
  SchMlse out;
  for (int i = 3; i < 42; ++i) out.soft.push_back(llr[i]);
  for (int i = 106; i < 145; ++i) out.soft.push_back(llr[i]);
  out.ts_corr = sy->corr;
  out.sample = s;
  return out;
}

std::optional<Sch> demod_sch(const cdvec& y, int64_t start) {
  const int64_t n = static_cast<int64_t>(y.size());
  struct Best {
    int m;
    int64_t s;
    dvec dph;
    std::array<uint8_t, 149> b;
  };
  std::optional<Best> best;
  dvec dph(148);
  std::array<uint8_t, 149> b{};
  for (int64_t off = -20 * kSps; off <= 20 * kSps; ++off) {
    const int64_t s = start + off;
    if (s < 0 || s + 150 * kSps >= n) continue;
    for (int i = 0; i < 148; ++i) {
      const cd v = np::cmul(y[s + (i + 1) * kSps], std::conj(y[s + i * kSps]));
      dph[i] = std::atan2(v.imag(), v.real());
    }
    for (int pol : {1, -1}) {
      b[0] = 0;
      for (int i = 0; i < 148; ++i) {
        const int sg = dph[i] > 0 ? 1 : (dph[i] < 0 ? -1 : 0);
        const uint8_t d = pol * sg < 0;
        b[i + 1] = d ^ b[i];
      }
      int m = 0;
      for (int i = 0; i < 64; ++i) m += b[42 + i] == kTsSch[i];
      m = std::max(m, 64 - m);
      if (!best || m > best->m) best = Best{m, s, dph, b};
    }
  }
  if (!best || best->m < 56) return std::nullopt;
  auto bb = best->b;
  int same = 0;
  for (int i = 0; i < 64; ++i) same += bb[42 + i] == kTsSch[i];
  if (same < 32)
    for (auto& v : bb) v ^= 1;
  dvec rel(149);
  rel[0] = 1.0;
  for (int i = 0; i < 148; ++i) rel[i + 1] = std::clamp(std::fabs(best->dph[i]) / (kPi / 2), 0.05, 1.5);
  Sch out;
  for (int i = 3; i < 42; ++i) out.soft.push_back((1.0 - 2.0 * bb[i]) * rel[i]);
  for (int i = 106; i < 145; ++i) out.soft.push_back((1.0 - 2.0 * bb[i]) * rel[i]);
  out.ts_match = best->m;
  out.sample = best->s;
  return out;
}

std::vector<int> viterbi(const dvec& soft) {
  const Tables& T = tables();
  const size_t n = soft.size() / 2;
  constexpr double INF = 1e18;
  std::array<double, 16> pm;
  pm.fill(INF);
  pm[0] = 0;
  std::vector<std::array<int, 16>> hist(n), hbit(n);
  for (size_t i = 0; i < n; ++i) {
    hist[i].fill(0);
    hbit[i].fill(0);
    const double s0 = soft[2 * i], s1 = soft[2 * i + 1];
    std::array<double, 16> npm;
    npm.fill(INF);
    for (int s = 0; s < 16; ++s) {
      if (pm[s] >= INF) continue;
      for (int b = 0; b < 2; ++b) {
        const double cost = (T.out[s][b][0] ? s0 : -s0) + (T.out[s][b][1] ? s1 : -s1);
        const int t = T.nxt[s][b];
        if (pm[s] + cost < npm[t]) {
          npm[t] = pm[s] + cost;
          hist[i][t] = s;
          hbit[i][t] = b;
        }
      }
    }
    pm = npm;
  }
  std::vector<int> bits(n);
  int s = 0;  // 4 zero tail bits terminate in state 0
  for (size_t i = n; i-- > 0;) {
    bits[i] = hbit[i][s];
    s = hist[i][s];
  }
  return bits;
}

bool crc10_ok(const std::vector<int>& bits25, const std::vector<int>& par10) {
  const int poly = 0b10101110101;  // D10+D8+D6+D5+D4+D2+1
  std::vector<int> reg(bits25.begin(), bits25.end());
  reg.resize(35, 0);
  for (int i = 0; i < 25; ++i)
    if (reg[i])
      for (int j = 0; j < 11; ++j) reg[i + j] ^= (poly >> (10 - j)) & 1;
  for (int i = 0; i < 10; ++i)
    if ((reg[25 + i] ^ 1) != (par10[i] & 1)) return false;  // remainder is inverted
  return true;
}

Json sch_fields(const std::vector<int>& b) {
  int by[4];
  for (int k = 0; k < 4; ++k) {
    by[k] = 0;
    for (int j = 0; j < 8; ++j)
      if (8 * k + j < 25) by[k] += b[8 * k + j] << j;
  }
  const int bsic = (by[0] >> 2) & 0x3F;
  const int t1 = ((by[0] & 3) << 9) | (by[1] << 1) | (by[2] >> 7);
  const int t2 = (by[2] >> 2) & 0x1F;
  const int t3p = ((by[2] & 3) << 1) | (by[3] & 1);
  const int t3 = 10 * t3p + 1;
  const int d = ((t3 - t2) % 26 + 26) % 26;
  const int fn = 51 * d + t3 + 51 * 26 * t1;
  Json f = Json::object();
  f["bsic"] = bsic;
  f["ncc"] = bsic >> 3;
  f["bcc"] = bsic & 7;
  f["t1"] = t1;
  f["t2"] = t2;
  f["t3_prime"] = t3p;
  f["frame_number"] = fn;
  f["fields_plausible"] = t2 <= 25 && t3p <= 4;
  return f;
}

double carrier_snr_db(const DetectResult& det, double f, double half) {
  const Spectrogram& C = det.coarse;
  const size_t F = C.f.size(), T = C.P.rows;
  std::vector<size_t> k;
  for (size_t j = 0; j < F; ++j)
    if (C.f[j] >= f - half && C.f[j] <= f + half) k.push_back(j);
  if (k.empty() && F) {
    size_t b = 0;
    for (size_t j = 1; j < F; ++j)
      if (std::fabs(C.f[j] - f) < std::fabs(C.f[b] - f)) b = j;
    k.push_back(b);
  }
  if (k.empty() || T == 0) return 10 * std::log10(1e-3);
  double acc = 0;
  for (size_t j : k) {
    double s = 0;
    for (size_t t = 0; t < T; ++t) s += static_cast<double>(C.P(t, j));
    acc += s / static_cast<double>(T) / std::pow(10.0, det.floor_coarse_db[j] / 10);
  }
  return 10 * std::log10(std::max(acc / static_cast<double>(k.size()) - 1, 1e-3));
}

std::vector<WeakCarrier> weak_carriers(const DetectResult& det, double lo, double hi) {
  const Spectrogram& C = det.coarse;
  const size_t F = C.f.size(), T = C.P.rows;
  const int w = std::max(1, static_cast<int>(py_round_int(180e3 / C.df())));
  std::vector<WeakCarrier> out;
  if (F == 0 || T == 0) return out;
  dvec ex(F, 0.0);
  for (size_t t = 0; t < T; ++t)
    for (size_t j = 0; j < F; ++j) ex[j] += static_cast<double>(C.P(t, j));
  for (size_t j = 0; j < F; ++j) ex[j] = ex[j] / static_cast<double>(T) / std::pow(10.0, det.floor_coarse_db[j] / 10);
  const dvec sm = np::convolve(ex, dvec(static_cast<size_t>(w), 1.0 / w), np::ConvMode::Same);
  dvec edb(F);
  for (size_t j = 0; j < F; ++j) edb[j] = 10 * std::log10(std::max(sm[j], 1e-30));
  std::vector<uint8_t> ok(F);
  for (size_t j = 0; j < F; ++j) ok[j] = edb[j] >= kWeakExcessDb && C.f[j] >= lo && C.f[j] <= hi;
  for (size_t j = 0; j < static_cast<size_t>(w / 2) && j < F; ++j) {
    ok[j] = 0;
    ok[F - 1 - j] = 0;
  }
  for (size_t i = 0; i < F;) {
    if (!ok[i]) {
      ++i;
      continue;
    }
    size_t j = i;
    while (j < F && ok[j]) ++j;
    if (j - i >= static_cast<size_t>(w)) {
      double mx = -std::numeric_limits<double>::infinity();
      for (size_t k = i; k < j; ++k) mx = std::max(mx, edb[k]);
      out.push_back({C.f[i] - C.df() / 2, C.f[j - 1] + C.df() / 2, mx});
    }
    i = j;
  }
  std::stable_sort(out.begin(), out.end(),
                   [](const WeakCarrier& a, const WeakCarrier& b) { return -a.excess_db < -b.excess_db; });
  return out;
}

}  // namespace si::rx::gsm
