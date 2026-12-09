// Single-carrier PSK / DSSS data links (python receivers/dsss_link/detector.py; research, PLAN I1): envelope,
// delay-product chip-rate line, width / rate, one x^2 / x^4 carrier line. See the python module for the method.
#include "receivers/dsss_link/detector.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>
#include <string>

#include "core/fft.hpp"
#include "core/npcompat.hpp"
#include "core/pyfmt.hpp"

namespace si::rx::dsss_link {

namespace {

constexpr double kRateOverBw = 3.0;
constexpr size_t kMaxN = size_t(1) << 16;
constexpr size_t kMinN = 4096;
constexpr double kMaxEnvK = 1.9;
constexpr double kRcLo = 0.3, kRcHi = 1.3;
constexpr double kLineDb = 12.0, kAsymDb = 6.0, kLineWin = 0.05;
constexpr double kBwOverRateLo = 0.7, kBwOverRateHi = 2.4;
constexpr double kCarrierDb = 15.0, kDominanceDb = 6.0, kFskPairDb = 3.0, kLocalLineDb = 20.0;
constexpr double kFskOffsets[] = {0.5, 1.0, 1.5, 2.0};

double db(double x) { return 10 * std::log10(x + 1e-30); }

int64_t wrap(int64_t k, int64_t n) { return ((k % n) + n) % n; }

// python _masked: y restricted to the bursts, in time order, at most kMaxN samples (complex128)
cdvec masked(const cfvec& y, double fs, std::vector<std::pair<double, double>> bursts) {
  cdvec out;
  if (bursts.empty()) {
    const size_t n = std::min(y.size(), kMaxN);
    out.assign(y.begin(), y.begin() + static_cast<ptrdiff_t>(n));
    return out;
  }
  std::sort(bursts.begin(), bursts.end());
  for (const auto& [t0, t1] : bursts) {
    const int64_t a = std::max<int64_t>(0, static_cast<int64_t>(t0 * fs));
    const int64_t b = std::min<int64_t>(static_cast<int64_t>(y.size()), static_cast<int64_t>(t1 * fs));
    if (b - a < 16) continue;
    const size_t take = std::min<size_t>(static_cast<size_t>(b - a), kMaxN - out.size());
    out.insert(out.end(), y.begin() + a, y.begin() + a + static_cast<ptrdiff_t>(take));
    if (out.size() >= kMaxN) break;
  }
  return out;
}

dvec power(const cdvec& X) {
  dvec P(X.size());
  for (size_t i = 0; i < X.size(); ++i) {
    const double a = np::cabs(X[i]);
    P[i] = a * a;
  }
  return P;
}

// python _line_db(P, k, half) -> (z dB, the strongest of k-1..k+1)
std::pair<double, int64_t> line_db(const dvec& P, int64_t k, int64_t half) {
  const int64_t n = static_cast<int64_t>(P.size());
  double pk = -1;
  int64_t kb = 0;
  for (int64_t d : {-1, 0, 1}) {
    const int64_t i = wrap(k + d, n);
    if (P[i] > pk) pk = P[i], kb = i;   // python max(): first of equal maxima
  }
  dvec v;
  for (int64_t i = k - half; i < k - 3; ++i) v.push_back(P[wrap(i, n)]);
  for (int64_t i = k + 4; i <= k + half; ++i) v.push_back(P[wrap(i, n)]);
  return {db(pk / np::median(std::move(v))), kb};
}

double interp(const dvec& P, int64_t k) {
  const int64_t n = static_cast<int64_t>(P.size());
  const double a = P[wrap(k - 1, n)], b = P[k], c = P[wrap(k + 1, n)];
  const double den = a - 2 * b + c;
  return den != 0 ? 0.5 * (a - c) / den : 0.0;
}

struct Rate {
  std::optional<double> rc;
  double zp = 0, zm = 0;
};

// python chip_rate(x, fs, bw)
Rate chip_rate(const cdvec& x, double fs, double bw) {
  const size_t d = static_cast<size_t>(std::max<int64_t>(1, py_round_int(fs / (2 * bw))));
  cdvec y(x.size() - d);
  for (size_t i = 0; i < y.size(); ++i) y[i] = np::cmul(x[i + d], std::conj(x[i]));
  const cd m = np::mean(y);
  for (auto& v : y) v -= m;
  const dvec P = power(fft::fft(y));
  const int64_t n = static_cast<int64_t>(P.size());
  const double df = fs / static_cast<double>(n);
  const int64_t k0 = static_cast<int64_t>(kRcLo * bw / df);
  const int64_t k1 = std::min<int64_t>(static_cast<int64_t>(kRcHi * bw / df), n / 2 - 8);
  if (k1 <= k0 + 8) return {};
  std::vector<int64_t> order(static_cast<size_t>(k1 - k0));
  std::iota(order.begin(), order.end(), k0);
  std::stable_sort(order.begin(), order.end(), [&](int64_t a, int64_t b) { return P[a] > P[b]; });
  const int64_t w = std::max<int64_t>(std::max<int64_t>(8, static_cast<int64_t>(kLineWin * static_cast<double>(k0))), 16);
  struct C { int64_t kp, km; double zp, zm; };
  std::vector<C> cand;
  for (size_t i = 0; i < std::min<size_t>(64, order.size()); ++i) {
    const int64_t k = order[i];
    const auto [zp, kp] = line_db(P, k, w);
    if (zp < kLineDb) continue;
    const auto [zm, km] = line_db(P, n - k, w);
    if (zm < kLineDb || std::fabs(zp - zm) > kAsymDb) continue;
    cand.push_back({kp, km, zp, zm});
  }
  if (cand.empty()) {
    double best = 0.0;
    bool any = false;
    for (size_t i = 0; i < std::min<size_t>(8, order.size()); ++i) {
      const double z = line_db(P, order[i], w).first;
      best = any ? std::max(best, z) : z;
      any = true;
    }
    return {std::nullopt, py_round(best, 1), 0.0};
  }
  double zmax = -1e300;
  for (const auto& c : cand) zmax = std::max(zmax, std::min(c.zp, c.zm));
  const C* pick = nullptr;
  for (const auto& c : cand)
    if (std::min(c.zp, c.zm) >= zmax - 6.0 && (pick == nullptr || c.kp < pick->kp)) pick = &c;
  const double f = 0.5 * ((static_cast<double>(pick->kp) + interp(P, pick->kp)) +
                          (static_cast<double>(n - pick->km) - interp(P, pick->km))) * df;
  return {f, py_round(pick->zp, 1), py_round(pick->zm, 1)};
}

struct Line {
  bool dominant = false;
  double z = 0, dom = 0, cfo = 0;
  bool fsk = false;
};

// python carrier_line(x, fs, rc, power)
Line carrier_line(const cdvec& x, double fs, double rc, int pw) {
  cdvec z(x.size());
  for (size_t i = 0; i < x.size(); ++i) {
    const cd s = np::cmul(x[i], x[i]);
    z[i] = pw == 2 ? s : np::cmul(s, s);
  }
  const dvec P = power(fft::fft(z));
  const int64_t n = static_cast<int64_t>(P.size());
  const double df = fs / static_cast<double>(n);
  const int64_t k = static_cast<int64_t>(np::argmax(P));
  Line L;
  L.z = db(P[k] / np::median(P));
  const int64_t guard = std::max<int64_t>(4, static_cast<int64_t>(rc / 8 / df));
  auto near = [&](int64_t c) {
    double m = -1;
    for (int64_t i = c - guard; i <= c + guard; ++i) m = std::max(m, P[wrap(i, n)]);
    return m;
  };
  const double local = line_db(P, k, 4 * guard).first;
  if (local >= kLocalLineDb)
    for (double m : kFskOffsets) {
      const int64_t off = py_round_int(m * rc / df);
      const double sm = db(near(k - off) / P[k]), sp = db(near(k + off) / P[k]);
      L.fsk = L.fsk || (std::max(sm, sp) >= -kFskPairDb && std::min(sm, sp) < -kFskPairDb - kAsymDb);
    }
  if (L.fsk) {
    L.dom = 0.0;
  } else {
    dvec Q = P;
    const int64_t step = py_round_int(rc / df);
    for (int m = -2; m <= 2; ++m) {
      const int64_t c = k + m * step;
      for (int64_t i = c - guard; i <= c + guard; ++i) Q[wrap(i, n)] = 0;
    }
    L.dom = db(P[k] / std::max(*std::max_element(Q.begin(), Q.end()), 1e-30));
  }
  double f = (static_cast<double>(k) + interp(P, k)) * df;
  if (f > fs / 2) f -= fs;
  L.cfo = f / pw;
  L.dominant = L.z >= kCarrierDb && L.dom >= kDominanceDb;
  L.z = py_round(L.z, 1);
  L.dom = py_round(L.dom, 1);
  return L;
}

}  // namespace

Json analyse(const Channelizer& ch, double f0, double f1, const std::vector<std::pair<double, double>>& bursts) {
  const double bw = f1 - f0;
  const double fcen = 0.5 * (f0 + f1);
  const double out_fs = std::min(ch.fs(), kRateOverBw * bw);
  const Channelizer::Slice sl = ch.slice(fcen, 0.6 * bw, out_fs);
  const double fs = sl.fs;
  cdvec x = masked(sl.y, fs, bursts);
  Json r = Json::object();
  r["bw_mhz"] = py_round(bw / 1e6, 3);
  r["n_samples"] = static_cast<int64_t>(x.size());
  r["duration_ms"] = py_round(static_cast<double>(x.size()) / fs * 1e3, 2);
  auto fail = [&](const std::string& why) {
    r["class"] = nullptr;
    r["why"] = why;
    return r;
  };
  if (x.size() < kMinN) return fail("too few samples in the bursts");
  const cd mu = np::mean(x);
  for (auto& v : x) v -= mu;
  dvec a2(x.size()), a4(x.size());
  for (size_t i = 0; i < x.size(); ++i) {
    const double a = np::cabs(x[i]);
    a2[i] = a * a;
    a4[i] = std::pow(a, 4.0);
  }
  const double p2 = np::mean(a2);
  const double k = np::mean(a4) / (p2 * p2);
  r["envelope_k"] = py_round(k, 3);
  if (k > kMaxEnvK)
    return fail("envelope k " + fmt("%.2f", k) + " > 1.9 (pulsed / on-off keyed, or noise)");
  const Rate rt = chip_rate(x, fs, bw);
  r["rate_line_db"] = rt.zp;
  r["rate_line_neg_db"] = rt.zm;
  if (!rt.rc) return fail("no symmetric chip-rate line (best " + py_str(Json(rt.zp)) + " dB < 12.0 dB)");
  const double rc = *rt.rc;
  r["chip_rate_mcps"] = py_round(rc / 1e6, 4);
  const double ratio = bw / rc;
  r["bw_over_rate"] = py_round(ratio, 2);
  if (!(kBwOverRateLo <= ratio && ratio <= kBwOverRateHi))
    return fail("width / rate " + fmt("%.2f", ratio) + " outside (0.7, 2.4)");
  const double sp = std::sqrt(p2);
  for (auto& v : x) v /= sp;
  for (int pw : {2, 4}) {
    const Line L = carrier_line(x, fs, rc, pw);
    r["x" + std::to_string(pw) + "_line_db"] = L.z;
    r["x" + std::to_string(pw) + "_dominance_db"] = L.dom;
    if (L.fsk && pw == 2) return fail("two-tone x^2 spectrum (GFSK / MSK)");
    if (L.dominant) {
      r["modulation"] = pw == 2 ? "BPSK" : "QPSK / QAM";
      r["carrier_mhz"] = py_round((fcen + L.cfo) / 1e6, 4);
      r["class"] = "psk_dsss";
      return r;
    }
  }
  return fail("no single carrier line in x^2 / x^4 (FSK / MSK / OFDM / noise)");
}

}  // namespace si::rx::dsss_link
