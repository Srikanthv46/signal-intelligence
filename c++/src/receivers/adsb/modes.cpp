// python: receivers/adsb/modes.py (demod, _crc24, _residual).
#include "receivers/adsb/modes.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>

#include "core/npcompat.hpp"
#include "core/pyfmt.hpp"

namespace si::rx::adsb {

uint32_t crc24(const uint8_t* bits, size_t n) {
  constexpr uint32_t g = 0xFFF409;
  uint32_t reg = 0;
  for (size_t i = 0; i < n + 24; ++i) {   // the data, then 24 zero bits
    const uint32_t top = (reg >> 23) & 1;
    reg = ((reg << 1) & 0xFFFFFF) | (i < n ? bits[i] : 0);
    if (top) reg ^= g;
  }
  return reg;
}

uint32_t parity_residual(const uint8_t* bits, size_t n) {
  uint32_t p = 0;
  for (size_t i = n - 24; i < n; ++i) p = (p << 1) | bits[i];
  return crc24(bits, n - 24) ^ p;
}

namespace {

std::string hex_of(const uint8_t* bits, size_t n) {
  static const char* kHex = "0123456789ABCDEF";
  std::string s;
  for (size_t i = 0; i < n; i += 4) s += kHex[bits[i] << 3 | bits[i + 1] << 2 | bits[i + 2] << 1 | bits[i + 3]];
  return s;
}

}  // namespace

std::vector<Json> demod(const fvec& env, float thr) {
  constexpr int L = 8 * kSpu;
  double pre[L] = {};
  for (int t8 : {0, 8, 28, 36})   // pulses at 0, 1, 3.5, 4.5 us
    for (int k = 0; k < kSpu / 2; ++k) pre[t8 + k] = 1;
  const double mu = np::mean(pre, L);
  for (double& p : pre) p -= mu;
  // np.correlate(env, pre, "valid") in float64
  const size_t N = env.size() >= L ? env.size() - L + 1 : 0;
  dvec c(N);
  for (size_t s = 0; s < N; ++s) {
    double acc = 0;
    for (int k = 0; k < L; ++k) acc += static_cast<double>(env[s + k]) * pre[k];
    c[s] = acc;
  }
  double noise = static_cast<double>(np::median(env));
  if (noise == 0) noise = 1e-12;
  const float noise_f = static_cast<float>(noise);

  std::vector<Json> out;
  int64_t busy = -1;
  uint8_t bits[112];
  float a_on[112], b_on[112], mx[112];
  for (size_t s = 0; s < N; ++s) {
    if (!(c[s] > static_cast<double>(thr))) continue;
    double m = c[s];   // c == max(np.roll(c, k), k = -3..3): wraps around the ends
    for (int k = -3; k <= 3; ++k) m = std::max(m, c[(static_cast<int64_t>(s) - k + static_cast<int64_t>(N) * 4) % static_cast<int64_t>(N)]);
    if (c[s] != m) continue;
    if (static_cast<int64_t>(s) < busy) continue;
    const size_t d0 = s + 8 * kSpu;
    if (d0 + 112 * kSpu > env.size()) break;
    const float* a = env.data() + d0;
    for (int r = 0; r < 112; ++r) {
      a_on[r] = np::pairwise_sum(a + r * kSpu, kSpu / 2);
      b_on[r] = np::pairwise_sum(a + r * kSpu + kSpu / 2, kSpu / 2);
      bits[r] = a_on[r] > b_on[r];
    }
    const int df = bits[0] << 4 | bits[1] << 3 | bits[2] << 2 | bits[3] << 1 | bits[4];
    const int n = df >= 16 ? 112 : 56;
    const uint32_t res = parity_residual(bits, n);
    bool ok;
    if (df == 17 || df == 18) ok = res == 0;
    else if (df == 11) ok = res < 128;
    else ok = df == 0 || df == 4 || df == 5 || df == 16 || df == 20 || df == 21;
    if (!ok) continue;
    for (int r = 0; r < n; ++r) mx[r] = std::max(a_on[r] / 4.0f, b_on[r] / 4.0f);   // np.maximum of the means
    const float on = np::mean(mx, static_cast<size_t>(n));
    const float snr = 20.0f * std::log10(on / noise_f);
    Json f = Json::object();
    f["t_s"] = static_cast<double>(s) / kFs;
    f["df"] = df;
    f["bits"] = n;
    f["hex"] = hex_of(bits, n);
    f["parity_residual"] = fmt("%06X", res);
    f["snr_db"] = py_round(static_cast<double>(snr), 1);
    if (df == 11 || df == 17 || df == 18) f["aa"] = hex_of(bits + 8, 24);
    else f["aa"] = nullptr;
    out.push_back(std::move(f));
    busy = static_cast<int64_t>(d0) + n * kSpu;
  }
  // address/parity frames are kept only for addresses confirmed by DF11/17/18 (dump1090 rule)
  std::set<std::string> known;
  for (const Json& m : out)
    if (m["aa"].is_string()) known.insert(m["aa"].get<std::string>());
  std::vector<Json> kept;
  for (Json& m : out) {
    const int df = m["df"].get<int>();
    if (df != 11 && df != 17 && df != 18) {
      m["confirmed"] = known.count(m["parity_residual"].get<std::string>()) > 0;
      m["aa"] = m["parity_residual"];
    } else {
      m["confirmed"] = true;
    }
    if (m["confirmed"].get<bool>()) kept.push_back(std::move(m));
  }
  return kept;
}

// ------------------------------------------------------------------------------------------- low-SNR demodulator
namespace {

constexpr int kH = kSpu / 2;
constexpr int kPreOn[4] = {0, 8, 28, 36};
constexpr int kPreOff[6] = {12, 16, 20, 44, 48, 52};
constexpr double kPreZ = 3.0;
constexpr double kFrameStrong = 8.0;
constexpr int kWeakBits = 12;
constexpr int kWeakFlips = 4;

struct Tables {
  uint32_t s112[112], s56[56];
  std::map<uint32_t, int> fix1;              // DF17/18: one bit outside the DF field
  std::vector<std::vector<int>> weak;        // itertools.combinations(range(12), k), k = 2..4, in order
  Tables() {
    for (int n : {112, 56}) {
      std::vector<uint8_t> b(n, 0);
      for (int i = 0; i < n; ++i) {
        b[i] = 1;
        (n == 112 ? s112 : s56)[i] = parity_residual(b.data(), n);
        b[i] = 0;
      }
    }
    for (int i = 5; i < 112; ++i) fix1.insert_or_assign(s112[i], i);
    for (int k = 2; k <= kWeakFlips; ++k) {
      std::vector<int> c(k);
      for (int i = 0; i < k; ++i) c[i] = i;
      while (true) {
        weak.push_back(c);
        int i = k - 1;
        while (i >= 0 && c[i] == kWeakBits - k + i) --i;
        if (i < 0) break;
        ++c[i];
        for (int j = i + 1; j < k; ++j) c[j] = c[j - 1] + 1;
      }
    }
  }
};

const Tables& tables() {
  static const Tables t;
  return t;
}

}  // namespace

fvec matched_envelope(const cfvec& y) {
  const size_t n = y.size() >= static_cast<size_t>(kH) ? y.size() - kH + 1 : 0;
  std::vector<std::complex<double>> c(y.size() + 1);
  c[0] = 0;
  for (size_t i = 0; i < y.size(); ++i) c[i + 1] = c[i] + std::complex<double>(y[i]);
  fvec e(n);
  for (size_t i = 0; i < n; ++i) e[i] = static_cast<float>(std::abs(c[i + kH] - c[i]) / kH);
  return e;
}

std::vector<Json> demod_lowsnr(const cfvec& y) {
  const Tables& T = tables();
  const fvec e = matched_envelope(y);
  if (e.size() <= static_cast<size_t>((8 + 112) * kSpu)) return {};
  const size_t n = e.size() - (8 + 112) * kSpu;
  fvec c(n);
  for (size_t s = 0; s < n; ++s) {
    float on = 0, off = 0;
    for (int k : kPreOn) on += e[s + k];
    for (int k : kPreOff) off += e[s + k];
    c[s] = on / 4.0f - off / 6.0f;
  }
  dvec sub;
  for (size_t s = 0; s < n; s += 7) sub.push_back(static_cast<double>(c[s]));
  const double med = np::median(sub);
  dvec dev(sub.size());
  for (size_t i = 0; i < sub.size(); ++i) dev[i] = std::abs(sub[i] - med);
  const double sd = 1.4826 * np::median(dev) + 1e-12;
  dvec z(n);
  for (size_t s = 0; s < n; ++s) z[s] = (static_cast<double>(c[s]) - med) / sd;
  dvec q;
  for (size_t s = 0; s < n; s += 13) q.push_back(static_cast<double>(std::abs(e[s] - e[s + kH])));
  const double p99 = np::percentile(q, 99.0);
  dvec qk;
  for (double v : q)
    if (v <= p99) qk.push_back(v);
  double mu = 0, var = 0;
  for (double v : qk) mu += v;
  mu /= static_cast<double>(qk.size());
  for (double v : qk) var += (v - mu) * (v - mu);
  const double sq = std::sqrt(var / static_cast<double>(qk.size())) / std::sqrt(112.0) + 1e-12;

  struct Rec {
    size_t s;
    int df, fix;
    uint32_t res;
    double fz;
    uint8_t bits[112];
    float a[112], b[112];
    std::string aa;
  };
  std::vector<Rec> rec;
  for (size_t s = 0; s < n; ++s) {
    if (!(z[s] > kPreZ)) continue;
    bool mx = true;   // local maximum: z[s] >= z[s-k], z[s] > z[s+k], k = 1..3
    for (int k = 1; k <= 3 && mx; ++k) {
      if (s >= static_cast<size_t>(k) && !(z[s] >= z[s - k])) mx = false;
      if (s + k < n && !(z[s] > z[s + k])) mx = false;
    }
    if (!mx) continue;
    Rec r;
    r.s = s;
    float soft[112];
    for (int i = 0; i < 112; ++i) {
      const size_t o = s + 8 * kSpu + kSpu * i;
      r.a[i] = e[o];
      r.b[i] = e[o + kH];
      soft[i] = r.a[i] - r.b[i];
      r.bits[i] = soft[i] > 0;
    }
    const int df = r.bits[0] << 4 | r.bits[1] << 3 | r.bits[2] << 2 | r.bits[3] << 1 | r.bits[4];
    uint32_t res = 0;
    const int nb = df >= 16 ? 112 : 56;
    for (int i = 0; i < nb; ++i)
      if (r.bits[i]) res ^= (nb == 112 ? T.s112 : T.s56)[i];
    const bool es = df == 17 || df == 18;
    bool ok = (es && res == 0) || (df == 11 && res < 128) || df == 0 || df == 4 || df == 5 || df == 16 ||
              df == 20 || df == 21;
    int fix = 0;
    if (es && res != 0) {
      auto it = T.fix1.find(res);
      if (it != T.fix1.end()) {
        r.bits[it->second] ^= 1;
        ok = true;
        fix = 1;
      } else {
        std::vector<int> idx(107);
        std::iota(idx.begin(), idx.end(), 5);
        std::stable_sort(idx.begin(), idx.end(),
                         [&](int u, int v) { return std::abs(soft[u]) < std::abs(soft[v]); });
        for (const auto& cmb : T.weak) {
          uint32_t sy = 0;
          for (int u : cmb) sy ^= T.s112[idx[u]];
          if (sy == res) {
            for (int u : cmb) r.bits[idx[u]] ^= 1;
            ok = true;
            fix = static_cast<int>(cmb.size());
            break;
          }
        }
      }
    }
    if (!ok) continue;
    double asum = 0;   // np.abs(soft).astype(float64).mean() (pairwise in numpy; agrees to rounding)
    for (int i = 0; i < 112; ++i) asum += static_cast<double>(std::abs(soft[i]));
    r.fz = (asum / 112.0 - mu) / sq;
    r.df = df;
    r.fix = fix;
    r.res = fix ? 0 : res;
    r.aa = hex_of(r.bits + 8, 24);
    rec.push_back(std::move(r));
  }
  auto own = [](int df) { return df == 11 || df == 17 || df == 18; };
  std::set<std::string> known;
  for (const Rec& r : rec)
    if (own(r.df) && (r.fix < 2 || r.fz >= kFrameStrong)) known.insert(r.aa);
  double noise = 1.0;   // only for snr_db: median |y| when a frame is kept
  bool any = false;
  for (const Rec& r : rec)
    any |= own(r.df) ? (r.fix < 2 || r.fz >= kFrameStrong || known.count(r.aa) > 0) : known.count(fmt("%06X", r.res)) > 0;
  if (any) {
    fvec ay(y.size());
    for (size_t i = 0; i < y.size(); ++i) ay[i] = np::cabs(y[i]);
    noise = static_cast<double>(np::median(ay));
    if (noise == 0) noise = 1e-12;
  }
  std::vector<Json> out;
  int64_t busy = -1;
  for (const Rec& r : rec) {
    const std::string resx = fmt("%06X", r.res);
    const bool keep = own(r.df) ? (r.fix < 2 || r.fz >= kFrameStrong || known.count(r.aa) > 0) : known.count(resx) > 0;
    if (!keep || static_cast<int64_t>(r.s) < busy) continue;
    const int nb = r.df >= 16 ? 112 : 56;
    float mx[112];
    for (int i = 0; i < nb; ++i) mx[i] = std::max(r.a[i], r.b[i]);
    const double amp = static_cast<double>(np::mean(mx, static_cast<size_t>(nb)));
    Json f = Json::object();
    f["t_s"] = static_cast<double>(r.s) / kFs;
    f["df"] = r.df;
    f["bits"] = nb;
    f["hex"] = hex_of(r.bits, nb);
    f["parity_residual"] = resx;
    f["snr_db"] = py_round(20.0 * std::log10(amp / noise), 1);
    f["aa"] = own(r.df) ? r.aa : resx;
    f["corrected_bits"] = r.fix;
    f["frame_z"] = py_round(r.fz, 1);
    f["confirmed"] = true;
    out.push_back(std::move(f));
    busy = static_cast<int64_t>(r.s) + (8 + nb) * kSpu;
  }
  return out;
}

}  // namespace si::rx::adsb
