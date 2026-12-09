#include "receivers/lte/pbch.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>

#include "core/fft.hpp"
#include "core/pyfmt.hpp"
#include "core/seq3gpp.hpp"

namespace si::rx::lte::pbch {

cd expj(double im) {
#ifdef __APPLE__
  double s, c;
  __sincos(im, &s, &c);
  return {c, s};
#else
  return {std::cos(im), std::sin(im)};
#endif
}

namespace {

inline cd conjd(cd z) { return {z.real(), -z.imag()}; }
inline double angle(cd z) { return std::atan2(z.imag(), z.real()); }
inline int64_t pymod(int64_t a, int64_t b) {
  int64_t r = a % b;
  return r < 0 ? r + b : r;
}
inline cf to_cf(cd z) { return cf(static_cast<float>(z.real()), static_cast<float>(z.imag())); }
inline cd to_cd(cf z) { return cd(z.real(), z.imag()); }

}  // namespace

int symbols_per_slot(const std::string& cp) { return cp == "normal" ? 7 : 6; }

dvec symbol_useful_offsets_ref(const std::string& cp) {
  std::vector<int> cps;
  if (cp == "normal") {
    cps = {160, 144, 144, 144, 144, 144, 144};
  } else {
    cps = {512, 512, 512, 512, 512, 512};
  }
  dvec out;
  int64_t t = 0;
  for (int slot = 0; slot < 2; ++slot)
    for (int c : cps) {
      out.push_back(static_cast<double>(t + c));
      t += c + kNRef;
    }
  return out;
}

double pss_offset_ref(const std::string& duplex, const std::string& cp) {
  const dvec so = symbol_useful_offsets_ref(cp);
  const int ns = symbols_per_slot(cp);
  if (duplex == "FDD") return so[ns - 1];
  return static_cast<double>(kSubframeRef) + so[2];
}

std::vector<int64_t> k_to_bin(int n_sc, int nfft) {
  std::vector<int64_t> b(n_sc);
  const int half = n_sc / 2;
  for (int k = 0; k < n_sc; ++k) b[k] = pymod(k < half ? k - half : k - half + 1, nfft);
  return b;
}

// ============================================================== CRC
Bits crc_bits(const int8_t* bits, size_t n, const std::string& name) {
  uint32_t poly;
  int L;
  if (name == "24A") {
    poly = 0x864CFB, L = 24;
  } else if (name == "24B") {
    poly = 0x800063, L = 24;
  } else if (name == "16") {
    poly = 0x1021, L = 16;
  } else if (name == "8") {
    poly = 0x9B, L = 8;
  } else {
    throw std::invalid_argument("unknown CRC " + name);
  }
  uint32_t reg = 0;
  const uint32_t top = 1u << (L - 1), mask = (L == 32) ? 0xFFFFFFFFu : ((1u << L) - 1);
  for (size_t i = 0; i < n; ++i) {
    const bool fb = ((reg & top) != 0) ^ ((bits[i] & 1) != 0);
    reg = (reg << 1) & mask;
    if (fb) reg ^= poly;
  }
  Bits out(L);
  for (int i = 0; i < L; ++i) out[i] = static_cast<int8_t>((reg >> (L - 1 - i)) & 1);
  return out;
}

uint64_t bits_to_int(const int8_t* b, size_t n) {
  uint64_t v = 0;
  for (size_t i = 0; i < n; ++i) v = (v << 1) | static_cast<uint64_t>(b[i]);
  return v;
}

Bits int_to_bits(uint64_t v, int n) {
  Bits out(n);
  for (int i = 0; i < n; ++i) out[i] = static_cast<int8_t>((v >> (n - 1 - i)) & 1);
  return out;
}

// ============================================================== tail-biting convolutional code
namespace {

constexpr int kCcPolys[3] = {0133, 0171, 0165};  // MSB = tap on the current input bit

inline int parity7(int v) {
  v ^= v >> 4;
  v ^= v >> 2;
  v ^= v >> 1;
  return v & 1;
}

struct CcTables {
  int pred[2][64];
  double sgn[2][3][64];
  CcTables() {
    for (int s = 0; s < 64; ++s)
      for (int b = 0; b < 2; ++b) pred[b][s] = ((s << 1) & 63) | b;
    for (int b = 0; b < 2; ++b)
      for (int i = 0; i < 3; ++i)
        for (int sp = 0; sp < 64; ++sp) {
          const int u = sp >> 5;
          sgn[b][i][sp] = 1.0 - 2.0 * parity7(((u << 6) | pred[b][sp]) & kCcPolys[i]);
        }
  }
};
const CcTables& cc_tables() {
  static const CcTables t;
  return t;
}

}  // namespace

Mat<int8_t> cc_encode(const Bits& c) {
  const size_t K = c.size();
  int s = 0;
  for (int i = 0; i < 6; ++i) s |= static_cast<int>(c[K - 1 - i]) << (5 - i);
  Mat<int8_t> out(3, K, 0);
  for (size_t k = 0; k < K; ++k) {
    const int r = (static_cast<int>(c[k]) << 6) | s;
    for (int i = 0; i < 3; ++i) out(i, k) = static_cast<int8_t>(parity7(r & kCcPolys[i]));
    s = (static_cast<int>(c[k]) << 5) | (s >> 1);
  }
  return out;
}

Bits viterbi_tb(const dmat& llr3, int n_wrap) {
  const auto& tb = cc_tables();
  const size_t K = llr3.cols;
  const size_t reps = static_cast<size_t>(2 * n_wrap + 1);
  const size_t T = K * reps;
  double pm[64] = {0}, np_[64];
  std::vector<uint8_t> surv(T * 64);
  double bm0[64], bm1[64];
  for (size_t t = 0; t < T; ++t) {
    const size_t kk = t % K;
    const double l0 = llr3(0, kk), l1 = llr3(1, kk), l2 = llr3(2, kk);
    for (int s = 0; s < 64; ++s) {
      bm0[s] = tb.sgn[0][0][s] * l0 + tb.sgn[0][1][s] * l1 + tb.sgn[0][2][s] * l2;
      bm1[s] = tb.sgn[1][0][s] * l0 + tb.sgn[1][1][s] * l1 + tb.sgn[1][2][s] * l2;
    }
    uint8_t* sv = surv.data() + t * 64;
    for (int s = 0; s < 64; ++s) {
      const double c0 = pm[tb.pred[0][s]] + bm0[s];
      const double c1 = pm[tb.pred[1][s]] + bm1[s];
      const bool b = c1 > c0;
      np_[s] = b ? c1 : c0;
      sv[s] = b;
    }
    const double p0 = np_[0];
    for (int s = 0; s < 64; ++s) pm[s] = np_[s] - p0;
  }
  int s = 0;
  for (int i = 1; i < 64; ++i)
    if (pm[i] > pm[s]) s = i;
  Bits dec(T);
  for (size_t t = T; t-- > 0;) {
    dec[t] = static_cast<int8_t>(s >> 5);
    s = tb.pred[surv[t * 64 + s]][s];
  }
  return Bits(dec.begin() + n_wrap * K, dec.begin() + (n_wrap + 1) * K);
}

namespace {
constexpr int kPCol[32] = {1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31,
                           0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30};
}

std::vector<int64_t> subblock_perm(int64_t D) {
  const int64_t C = 32, R = (D + C - 1) / C, ND = R * C - D;
  std::vector<int64_t> out(R * C);
  for (int64_t c = 0; c < C; ++c)
    for (int64_t r = 0; r < R; ++r) {
      const int64_t j = r * C + kPCol[c];
      out[c * R + r] = j < ND ? -1 : j - ND;
    }
  return out;
}

std::vector<int64_t> cc_rate_match_index(int64_t D, int64_t E) {
  const auto p = subblock_perm(D);
  std::vector<int64_t> w;
  for (int64_t i = 0; i < 3; ++i)
    for (int64_t v : p)
      if (v >= 0) w.push_back(i * D + v);
  std::vector<int64_t> out(E);
  for (int64_t i = 0; i < E; ++i) out[i] = w[i % static_cast<int64_t>(w.size())];
  return out;
}

dmat cc_rate_recover(const double* llr, size_t E, int64_t D) {
  const auto idx = cc_rate_match_index(D, static_cast<int64_t>(E));
  dmat acc(3, D, 0.0);
  for (size_t i = 0; i < E; ++i) acc.data[idx[i]] += llr[i];
  return acc;
}

Bits cc_rate_match(const Mat<int8_t>& d3, int64_t E) {
  const auto idx = cc_rate_match_index(static_cast<int64_t>(d3.cols), E);
  Bits out(E);
  for (int64_t i = 0; i < E; ++i) out[i] = d3.data[idx[i]];
  return out;
}

// ============================================================== reference signals
cdvec crs_seq(int ns, int l, int pci, const std::string& cp) {
  const int ncp = cp == "normal" ? 1 : 0;
  const uint32_t cinit = static_cast<uint32_t>((1 << 10) * (7 * (ns + 1) + l + 1) * (2 * pci + 1) + 2 * pci + ncp);
  const auto c = seq3gpp::gold(cinit, 4 * kNRbMax);
  cdvec r(2 * kNRbMax);
  const cd s2(std::sqrt(2.0), 0.0);
  for (int m = 0; m < 2 * kNRbMax; ++m)
    r[m] = np::cdiv(cd(1.0 - 2.0 * c[2 * m], 1.0 - 2.0 * c[2 * m + 1]), s2);
  return r;
}

std::vector<int> crs_symbols(int port, const std::string& cp) {
  const int ns = symbols_per_slot(cp);
  if (port == 0 || port == 1) return {0, ns - 3, ns, 2 * ns - 3};
  return {1, ns + 1};
}

// ============================================================== slice and timing
CarrierSlice slice_carrier(const Channelizer& ch, double carrier_hz, int n_rb) {
  int nfft;
  switch (n_rb) {
    case 6: nfft = 128; break;
    case 15: nfft = 256; break;
    case 25: nfft = 512; break;
    case 50: nfft = 1024; break;
    case 75: nfft = 1536; break;
    case 100: nfft = 2048; break;
    default: throw std::out_of_range("n_rb");
  }
  const double out_fs = 15e3 * nfft;
  auto sl = ch.slice(carrier_hz, std::min(out_fs, 15e3 * (12 * n_rb + 24)) / 2, out_fs);
  const double f_off = carrier_hz - ch.fc();
  const int64_t k0 = py_round_int(f_off / ch.fs() * static_cast<double>(ch.L()));
  const double resid = f_off - static_cast<double>(k0) * ch.fs() / static_cast<double>(ch.L());
  if (std::fabs(resid) > 0.1) {
    const double a = -2.0 * kPi * resid, inv = 1.0 / sl.fs;
    for (size_t n = 0; n < sl.y.size(); ++n) {
      const cf e = to_cf(expj((a * static_cast<double>(n)) * inv));
      sl.y[n] = np::cmul(sl.y[n], e);
    }
  }
  CarrierSlice out;
  out.fs = sl.fs;
  out.nfft = nfft;
  out.y = std::make_shared<const cfvec>(std::move(sl.y));
  return out;
}

std::optional<std::pair<double, double>> pss_fine(const cfvec& y, double fs_s, int nfft, int nid2, double p,
                                                  int span) {
  (void)fs_s;
  const cdvec d = seq3gpp::lte_pss_freq(kPssRoots[nid2]);
  const auto& sc = seq3gpp::sc62();
  cdvec X(nfft, cd(0, 0));
  for (size_t i = 0; i < 62; ++i) X[pymod(sc[i], nfft)] = d[i];
  cdvec tpl = fft::ifft(X);
  const double nrm = np::norm(tpl);
  for (auto& v : tpl) v = np::cdiv(v, cd(nrm, 0.0));
  const int64_t i0 = py_round_int(p) - span;
  if (i0 < 0 || i0 + 2 * span + nfft > static_cast<int64_t>(y.size())) return std::nullopt;
  const size_t n = static_cast<size_t>(2 * span + nfft);
  cdvec seg(n);
  dvec pw(n);
  for (size_t i = 0; i < n; ++i) {
    seg[i] = to_cd(y[i0 + i]);
    const double a = np::cabs(seg[i]);
    pw[i] = a * a;
  }
  const cdvec cr = np::correlate(seg, tpl, np::ConvMode::Valid);
  const dvec e = np::convolve(pw, dvec(nfft, 1.0), np::ConvMode::Valid);
  dvec v(cr.size());
  for (size_t i = 0; i < v.size(); ++i) v[i] = np::cabs(cr[i]) / (std::sqrt(e[i]) + 1e-30);
  const size_t j = np::argmax(v);
  double frac = 0.0;
  if (j > 0 && j + 1 < v.size()) {
    const double den = v[j - 1] - 2 * v[j] + v[j + 1];
    frac = den < 0 ? 0.5 * (v[j - 1] - v[j + 1]) / den : 0.0;
  }
  return std::make_pair(static_cast<double>(i0 + static_cast<int64_t>(j)) + frac, v[j]);
}

CellTiming acquire(const cfvec& y, double fs_s, int nfft, const Cell& cell, std::optional<double> clock_prior) {
  if (!cell.sss) throw std::invalid_argument("acquire: cell without SSS");
  const auto& s = *cell.sss;
  const std::string duplex = s.duplex, cp = s.cp;
  const int pci = 3 * s.nid1 + cell.nid2;
  const double half_s = 5e-3 * fs_s;
  if (!clock_prior) {
    const double r = static_cast<double>(py_round_int(cell.carrier_hz / 100e3)) * 100e3;
    clock_prior = 1 - (cell.carrier_hz - r) / r;
  }
  dvec ks, ps, qs;
  for (const auto& [k, p] : cell.inst) {
    const auto f = pss_fine(y, fs_s, nfft, cell.nid2, static_cast<double>(p) * fs_s / 3.84e6);
    if (f) {
      ks.push_back(static_cast<double>(k));
      ps.push_back(f->first);
      qs.push_back(f->second);
    }
  }
  std::vector<int> par(ks.size());
  bool has[2] = {false, false};
  for (size_t i = 0; i < ks.size(); ++i) {
    par[i] = static_cast<int>(np::mod(ks[i], 2.0));
    has[par[i]] = true;
  }
  const bool both = has[0] && has[1];
  double b = *clock_prior;
  std::string how = "clock from carrier ppm";
  if (ks.size() >= 5) {
    const size_t nc = both ? 3 : 2;
    dmat A(ks.size(), nc);
    for (size_t i = 0; i < ks.size(); ++i) {
      if (both) {
        A(i, 0) = 1.0 - par[i];
        A(i, 1) = par[i];
      } else {
        A(i, 0) = 1.0;
      }
      A(i, nc - 1) = ks[i] * half_s;
    }
    const auto sol = np::lstsq(A, ps);
    if (std::fabs(sol.x.back() - *clock_prior) < 2e-6) {
      b = sol.x.back();
      how = "clock fitted on PSS";
    }
  }
  // icpt per parity present, in set order (0 then 1); mean of the values
  double icpt[2] = {0, 0};
  dvec vals;
  for (int q = 0; q < 2; ++q) {
    if (!has[q]) continue;
    dvec r;
    for (size_t i = 0; i < ks.size(); ++i)
      if (par[i] == q) r.push_back(ps[i] - b * ks[i] * half_s);
    icpt[q] = np::median(r);
    vals.push_back(icpt[q]);
  }
  const double a = vals.empty() ? std::numeric_limits<double>::quiet_NaN() : np::mean(vals);
  const std::string timing_note = both ? fmt("SF0/SF5 PSS delay differ by %+.0f ns", (icpt[1] - icpt[0]) / fs_s * 1e9)
                                       : std::string();
  int64_t k0 = cell.inst.empty() ? 0 : cell.inst[0].first + 1;
  for (const auto& [k, p] : cell.inst)
    if ((k + s.parity) % 2 == 0) {
      k0 = k;
      break;
    }
  const double p0 = a + b * static_cast<double>(k0) * half_s;
  CellTiming tim;
  tim.t_frame0 = (p0 - b * pss_offset_ref(duplex, cp) * fs_s / kFRef) / fs_s;
  tim.clock = b;
  tim.duplex = duplex;
  tim.cp = cp;
  tim.pci = pci;
  tim.carrier_hz = cell.carrier_hz;
  const double qmed = qs.empty() ? std::numeric_limits<double>::quiet_NaN() : np::median(qs);
  tim.notes.push_back(fmt("PSS fine timing over %zu half-frames, clock %+.2f ppm, PSS quality %.2f", ks.size(),
                          (b - 1) * 1e6, qmed));
  tim.notes.push_back(how);
  if (!timing_note.empty()) tim.notes.push_back(timing_note);
  return tim;
}

// ============================================================== Grid
Grid::Grid(std::shared_ptr<const cfvec> y_in, double fs_s, int nfft_in, int n_rb_in, CellTiming tim_in,
           const std::vector<int>& sfs, double backoff_frac, double f_shift_in)
    : y(std::move(y_in)), fs(fs_s), f_shift(f_shift_in), nfft(nfft_in), n_rb(n_rb_in), tim(std::move(tim_in)) {
  const cfvec& Y0 = *y;
  const int64_t ny = static_cast<int64_t>(Y0.size());
  n_sc = 12 * n_rb;
  cp = tim.cp;
  nsym = 2 * symbols_per_slot(cp);
  const double scale = fs_s / kFRef;
  frame_len = static_cast<double>(kFrameRef) * scale * tim.clock;
  const double T0 = tim.t_frame0 * fs_s;
  if (!std::isfinite(T0) || !std::isfinite(frame_len))
    throw std::invalid_argument("cannot convert float NaN to integer");  // python int(np.ceil(nan))
  const int64_t f_first = static_cast<int64_t>(std::ceil((0 - T0) / frame_len - 1e-9)) - 1;
  const int64_t n_fr = static_cast<int64_t>((static_cast<double>(ny) - T0) / frame_len) + 2;
  dvec offs = symbol_useful_offsets_ref(cp);
  for (auto& o : offs) o *= scale;
  const double cp_len = (cp == "normal" ? 144 : 512) * scale;
  const double back = backoff_frac * cp_len;
  const auto bins = k_to_bin(n_sc, nfft);
  std::vector<int64_t> kk(n_sc);
  for (int k = 0; k < n_sc; ++k) kk[k] = k < n_sc / 2 ? k - n_sc / 2 : k - n_sc / 2 + 1;
  struct Meta {
    int64_t f;
    int sf;
    size_t row;  // first row in starts
  };
  std::vector<Meta> meta;
  std::vector<int64_t> I;
  dvec U;
  for (int64_t f = f_first; f < f_first + n_fr + 1; ++f)
    for (int sf : sfs) {
      dvec u(nsym);
      std::vector<int64_t> ii(nsym);
      const double base = T0 + tim.clock * static_cast<double>(f * kFrameRef + sf * kSubframeRef) * scale;
      for (int l = 0; l < nsym; ++l) {
        u[l] = base + tim.clock * offs[l];
        ii[l] = static_cast<int64_t>(std::floor(u[l] - back));
      }
      if (ii[0] < 0 || ii[nsym - 1] + nfft > ny) continue;
      meta.push_back({f, sf, I.size()});
      I.insert(I.end(), ii.begin(), ii.end());
      U.insert(U.end(), u.begin(), u.end());
    }
  if (meta.empty()) throw std::runtime_error("no complete subframe in the block");
  int64_t fmin = meta.front().f, fmax = meta.front().f;
  for (const auto& m : meta) {
    fmin = std::min(fmin, m.f);
    fmax = std::max(fmax, m.f);
  }
  f0 = static_cast<int>(fmin);
  nF = static_cast<int>(fmax - fmin + 1);
  Y_.assign(static_cast<size_t>(nF) * 10 * nsym * n_sc, cf(0, 0));
  t_.assign(static_cast<size_t>(nF) * 10 * nsym, 0.0);
  valid_.assign(static_cast<size_t>(nF) * 10, 0);
  const size_t R = I.size();
  const double w = 2 * kPi * f_shift / fs_s;
  // mixing factor exp(-1j w n) per in-symbol sample (python: second factor of the outer product)
  cdvec mix_n;
  if (f_shift != 0.0) {
    mix_n.resize(nfft);
    for (int n = 0; n < nfft; ++n) mix_n[n] = expj((-w) * static_cast<double>(n));
  }
  cfvec seg(nfft);
  const double inv_n = 1.0 / static_cast<double>(nfft);
  const double inv_sq = 1.0 / std::sqrt(static_cast<double>(nfft));
  for (size_t r = 0; r < R; ++r) {
    const cf* src = Y0.data() + I[r];
    if (f_shift != 0.0) {
      const cd e1 = expj((-w) * static_cast<double>(I[r]));
      for (int n = 0; n < nfft; ++n) seg[n] = np::cmul(src[n], to_cf(np::cmul(e1, mix_n[n])));
    } else {
      std::copy(src, src + nfft, seg.begin());
    }
    fft::c2c(seg.data(), seg.data(), nfft, true);
    const double frac = U[r] - static_cast<double>(I[r]);
    const size_t m = r / nsym;
    const int l = static_cast<int>(r % nsym);
    const auto& mt = meta[m];
    cf* dst = Yp(static_cast<int>(mt.f - f0), mt.sf, l);
    for (int k = 0; k < n_sc; ++k) {
      const double th = (2 * kPi * (frac * static_cast<double>(kk[k]))) * inv_n;
      const cf x = np::cmul(seg[bins[k]], to_cf(expj(th)));
      dst[k] = cf(static_cast<float>(static_cast<double>(x.real()) * inv_sq),
                  static_cast<float>(static_cast<double>(x.imag()) * inv_sq));
    }
    t_[(static_cast<size_t>(mt.f - f0) * 10 + mt.sf) * nsym + l] = U[r] / fs_s;
    valid_[static_cast<size_t>(mt.f - f0) * 10 + mt.sf] = 1;
  }
  U_ = std::move(U);
}

double Grid::cp_cfo() const {
  const cfvec& Y0 = *y;
  const int cpn = static_cast<int>((cp == "normal" ? 144 : 512) * fs / kFRef);
  const int lo = static_cast<int>(py_round_int(cpn * 0.25));
  const int m = cpn - lo;
  cfvec prod;
  for (double u : U_) {
    const int64_t st = static_cast<int64_t>(std::nearbyint(u)) - cpn + lo;
    if (!(st >= 0 && st + nfft + cpn < static_cast<int64_t>(Y0.size()))) continue;
    for (int j = 0; j < m; ++j) prod.push_back(np::cmul(std::conj(Y0[st + j]), Y0[st + j + nfft]));
  }
  const cf c = prod.empty() ? cf(0, 0) : np::pairwise_sum(prod.data(), prod.size());
  // python: float32 angle * fs / (2 pi nfft), all in float32 (numpy scalars with weak Python floats)
  const float a = std::atan2(c.imag(), c.real());
  const float af = a * static_cast<float>(fs);
  return static_cast<double>(af / static_cast<float>(2 * kPi * nfft));
}

void Grid::apply_cfo(double cfo_hz) {
  const double a = -2.0 * kPi * cfo_hz;
  for (size_t i = 0; i < t_.size(); ++i) {
    const cf e = to_cf(expj(a * t_[i]));
    cf* row = Y_.data() + i * n_sc;
    for (int k = 0; k < n_sc; ++k) row[k] = np::cmul(row[k], e);
  }
  tim.cfo_hz += cfo_hz;
}

std::vector<std::pair<int, int>> Grid::subframes(const std::vector<int>& sf_list) const {
  std::vector<std::pair<int, int>> out;
  for (int fi = 0; fi < nF; ++fi)
    for (int sf : sf_list)
      if (valid(fi, sf)) out.emplace_back(fi, sf);
  return out;
}

const cdvec& Grid::crs_cached(int slot, int l) {
  auto key = std::make_pair(slot, l);
  auto it = crs_cache_.find(key);
  if (it == crs_cache_.end()) it = crs_cache_.emplace(key, crs_seq(slot, l, tim.pci, cp)).first;
  return it->second;
}

void Grid::crs_ls(int fi, int sf, int port, int l_sf, std::vector<int64_t>& k, cdvec& h) {
  const int ns = symbols_per_slot(cp);
  const int slot = 2 * sf + l_sf / ns;
  const int l = l_sf % ns;
  int v;
  if (port == 0) {
    v = l == 0 ? 0 : 3;
  } else if (port == 1) {
    v = l == 0 ? 3 : 0;
  } else if (port == 2) {
    v = 3 * (slot % 2);
  } else {
    v = 3 + 3 * (slot % 2);
  }
  const cdvec& r = crs_cached(slot, l);
  const cf* row = Yp(fi, sf, l_sf);
  k.resize(2 * n_rb);
  h.resize(2 * n_rb);
  for (int m = 0; m < 2 * n_rb; ++m) {
    k[m] = 6 * m + (v + tim.pci % 6) % 6;
    h[m] = np::cmul(to_cd(row[k[m]]), conjd(r[m + kNRbMax - n_rb]));
  }
}

std::pair<double, double> Grid::estimate_cfo(const std::vector<int>& sfs, const std::vector<int>& ports) {
  const int ns = nsym / 2;
  cd acc(0, 0);
  double den = 0.0;
  std::vector<int64_t> k;
  cdvec h0, h1, pr;
  dvec ab;
  for (const auto& [fi, sf] : subframes(sfs))
    for (int p : ports)
      for (int l : {0, ns - 3}) {
        crs_ls(fi, sf, p, l, k, h0);
        crs_ls(fi, sf, p, l + ns, k, h1);
        pr.resize(h0.size());
        ab.resize(h0.size());
        for (size_t i = 0; i < h0.size(); ++i) {
          pr[i] = np::cmul(conjd(h0[i]), h1[i]);
          ab[i] = np::cabs(h0[i]) * np::cabs(h1[i]);
        }
        acc += np::pairwise_sum(pr.data(), pr.size());
        den += np::pairwise_sum(ab.data(), ab.size());
      }
  return {angle(acc) / (2 * kPi * 0.5e-3 * tim.clock), np::cabs(acc) / (den + 1e-30)};
}

std::pair<double, double> Grid::cfo_alias(const std::vector<int>& sfs, const std::vector<int>& ports) {
  const int ns = nsym / 2;
  cd acc(0, 0);
  std::vector<int64_t> ka, kb;
  cdvec ha, hb, pr;
  for (const auto& [fi, sf] : subframes(sfs))
    for (int p : ports)
      for (int slot : {0, ns}) {
        crs_ls(fi, sf, p, slot, ka, ha);
        crs_ls(fi, sf, p, slot + ns - 3, kb, hb);
        dvec xa(ka.begin(), ka.end()), xb(kb.begin(), kb.end()), re(ha.size()), im(ha.size());
        for (size_t i = 0; i < ha.size(); ++i) {
          re[i] = ha[i].real();
          im[i] = ha[i].imag();
        }
        const dvec ir = np::interp(xb, xa, re), ii = np::interp(xb, xa, im);
        pr.resize(hb.size());
        for (size_t i = 0; i < hb.size(); ++i) pr[i] = np::cmul(cd(ir[i], -ii[i]), hb[i]);
        acc += np::pairwise_sum(pr.data(), pr.size());
      }
  const double dt = cp == "normal" ? (ns - 3) * (kNRef + 144) / kFRef : (ns - 3) * (kNRef + 512) / kFRef;
  const double fr = angle(acc) / (2 * kPi * dt);
  return {2000.0 * std::nearbyint(fr / 2000.0), fr};
}

double Grid::crs_snr_db(int fi, int sf, const std::vector<int>& ports) {
  const int ns = nsym / 2;
  double sig = 0.0, noi = 0.0;
  std::vector<int64_t> k;
  cdvec h0, h1;
  dvec a, b;
  for (int p : ports) {
    const auto ls = crs_symbols(p, cp);
    for (size_t li = 0; li < 2 && li < ls.size(); ++li) {
      const int l = ls[li];
      crs_ls(fi, sf, p, l, k, h0);
      crs_ls(fi, sf, p, l + ns, k, h1);
      a.resize(h0.size());
      b.resize(h0.size());
      for (size_t i = 0; i < h0.size(); ++i) {
        const double d = np::cabs(h1[i] - h0[i]);
        a[i] = d * d;
        const double x0 = np::cabs(h0[i]), x1 = np::cabs(h1[i]);
        b[i] = x0 * x0 + x1 * x1;
      }
      noi += np::mean(a) / 2;
      sig += np::mean(b) / 2;
    }
  }
  return 10 * std::log10(std::max(sig - noi, 1e-12) / (noi + 1e-30));
}

cfmat Grid::channel(int fi, int sf, int port, int smooth, bool time_avg) {
  const auto ls = crs_symbols(port, cp);
  std::vector<cdvec> H_l;
  std::vector<int64_t> k;
  cdvec h;
  dvec kk(n_sc);
  for (int i = 0; i < n_sc; ++i) kk[i] = i;
  for (int l : ls) {
    crs_ls(fi, sf, port, l, k, h);
    const size_t n = h.size();
    cdvec pr(n - 1);
    for (size_t i = 0; i + 1 < n; ++i) pr[i] = np::cmul(conjd(h[i]), h[i + 1]);
    const double ph = angle(np::pairwise_sum(pr.data(), pr.size()));
    cdvec hs(n);
    for (size_t i = 0; i < n; ++i) hs[i] = np::cmul(h[i], expj((-ph) * static_cast<double>(i)));
    if (smooth) {
      const cdvec wc(2 * smooth + 1, cd(1.0, 0.0));
      const dvec wr(2 * smooth + 1, 1.0);
      const cdvec num = np::convolve(hs, wc, np::ConvMode::Same);
      const dvec cnt = np::convolve(dvec(n, 1.0), wr, np::ConvMode::Same);
      for (size_t i = 0; i < n; ++i) hs[i] = np::cdiv(num[i], cd(cnt[i], 0.0));
    }
    dvec xp(k.begin(), k.end()), re(n), im(n);
    for (size_t i = 0; i < n; ++i) {
      re[i] = hs[i].real();
      im[i] = hs[i].imag();
    }
    const dvec ir = np::interp(kk, xp, re), ii = np::interp(kk, xp, im);
    cdvec hi(n_sc);
    const double sixth = 1.0 / 6.0;
    for (int i = 0; i < n_sc; ++i)
      hi[i] = np::cmul(cd(ir[i], ii[i]), expj((ph * static_cast<double>(i - k[0])) * sixth));
    H_l.push_back(std::move(hi));
  }
  cfmat H(nsym, n_sc);
  if (time_avg) {
    const double inv = 1.0 / static_cast<double>(H_l.size());
    for (int i = 0; i < n_sc; ++i) {
      cd s = H_l[0][i];
      for (size_t j = 1; j < H_l.size(); ++j) s += H_l[j][i];
      const cf v = to_cf(cd(s.real() * inv, s.imag() * inv));
      for (int l = 0; l < nsym; ++l) H(l, i) = v;
    }
    return H;
  }
  for (int l = 0; l < nsym; ++l) {
    size_t j = 0;
    while (j < ls.size() && ls[j] < l) ++j;  // searchsorted (left)
    for (int i = 0; i < n_sc; ++i) {
      if (j == 0) {
        H(l, i) = to_cf(H_l[0][i]);
      } else if (j >= ls.size()) {
        H(l, i) = to_cf(H_l.back()[i]);
      } else {
        const double a = static_cast<double>(l - ls[j - 1]) / static_cast<double>(ls[j] - ls[j - 1]);
        const cd x = H_l[j - 1][i], z = H_l[j][i];
        H(l, i) = to_cf(cd((1 - a) * x.real() + a * z.real(), (1 - a) * x.imag() + a * z.imag()));
      }
    }
  }
  return H;
}

// ============================================================== transmit diversity
template <class R>
cdvec td_combine(const std::vector<std::complex<R>>& r, const std::vector<std::vector<std::complex<R>>>& H) {
  using C = std::complex<R>;
  const size_t P = H.size(), M = r.size();
  cdvec z(M, cd(0, 0));
  auto cv = [](C x) { return cd(x.real(), x.imag()); };
  auto half = [](C a, C b) {
    const C s = a + b;
    return C(R(0.5) * s.real(), R(0.5) * s.imag());
  };
  if (P == 1) {
    for (size_t i = 0; i < M; ++i) z[i] = cv(np::cmul(std::conj(H[0][i]), r[i]));
    return z;
  }
  if (P == 2) {
    for (size_t i = 0; i + 1 < M; i += 2) {
      const C h0 = half(H[0][i], H[0][i + 1]), h1 = half(H[1][i], H[1][i + 1]);
      const C r0 = r[i], r1 = r[i + 1];
      z[i] = cv(np::cmul(std::conj(h0), r0) + np::cmul(h1, std::conj(r1)));
      z[i + 1] = cv(np::cmul(std::conj(h0), r1) - np::cmul(h1, std::conj(r0)));
    }
    return z;
  }
  const size_t pairs[2][3] = {{0, 0, 2}, {2, 1, 3}};
  for (const auto& pp : pairs) {
    const size_t off = pp[0], pa = pp[1], pb = pp[2];
    for (size_t i0 = off; i0 < M; i0 += 4) {
      const size_t i1 = i0 + 1;
      if (i1 >= M) throw std::out_of_range("index out of bounds");  // numpy would raise too
      const C ha = half(H[pa][i0], H[pa][i1]), hb = half(H[pb][i0], H[pb][i1]);
      z[i0] = cv(np::cmul(std::conj(ha), r[i0]) + np::cmul(hb, std::conj(r[i1])));
      z[i1] = cv(np::cmul(std::conj(ha), r[i1]) - np::cmul(hb, std::conj(r[i0])));
    }
  }
  return z;
}
template cdvec td_combine<float>(const cfvec&, const std::vector<cfvec>&);
template cdvec td_combine<double>(const cdvec&, const std::vector<cdvec>&);

dvec qpsk_llr(const cdvec& z) {
  dvec out(2 * z.size());
  for (size_t i = 0; i < z.size(); ++i) {
    out[2 * i] = z[i].real();
    out[2 * i + 1] = z[i].imag();
  }
  return out;
}

// ============================================================== PBCH
std::vector<std::pair<int, int>> pbch_re(const std::string& cp, int pci) {
  const int ns = symbols_per_slot(cp);
  std::vector<std::pair<int, int>> out;
  for (int l = 0; l < 4; ++l)
    for (int k = 0; k < 72; ++k) {
      const bool reserved = (l == 0 || l == 1 || (cp == "extended" && l == 3)) && pymod(k - pci, 3) == 0;
      if (!reserved) out.emplace_back(ns + l, k);
    }
  return out;
}

namespace {

Bits ant_mask(int P) {
  Bits m(16, 0);
  if (P == 2) std::fill(m.begin(), m.end(), 1);
  if (P == 4)
    for (int i = 0; i < 16; ++i) m[i] = static_cast<int8_t>(i % 2);
  return m;
}

const char* kPhichNg[4] = {"1/6", "1/2", "1", "2"};

std::optional<Mib> try_bch(const dvec& llr, int P) { return try_bch_soft(cc_rate_recover(llr.data(), llr.size(), 40), P); }

}  // namespace

std::optional<Mib> try_bch_soft(const dmat& d3, int P) {
  const Bits a = viterbi_tb(d3);
  Bits crc = crc_bits(a.data(), 24, "16");
  const Bits m = ant_mask(P);
  for (int i = 0; i < 16; ++i)
    if ((crc[i] ^ m[i]) != a[24 + i]) return std::nullopt;
  const auto enc = cc_encode(a);
  size_t agree = 0;
  for (size_t i = 0; i < d3.data.size(); ++i) {
    const double v = d3.data[i];
    const double sg = v > 0 ? 1.0 : v < 0 ? -1.0 : 0.0;  // np.sign (nan never occurs)
    if (sg == 1.0 - 2.0 * enc.data[i]) ++agree;
  }
  Mib out;
  const int bw = static_cast<int>(bits_to_int(a.data(), 3));
  out.dl_bandwidth_n_rb = bw < 6 ? kBwNRb[bw] : 0;
  out.phich_duration = a[3] ? "extended" : "normal";
  out.phich_resource = kPhichNg[bits_to_int(a.data() + 4, 2)];
  out.sfn_msb8 = static_cast<int>(bits_to_int(a.data() + 6, 8));
  for (int i = 14; i < 24; ++i) out.spare_bits += static_cast<char>('0' + a[i]);
  for (int i = 0; i < 24; ++i) out.mib_bits += static_cast<char>('0' + a[i]);
  out.coded_bit_agreement = py_round(static_cast<double>(agree) / static_cast<double>(d3.data.size()), 3);
  return out;
}

std::optional<Mib> decode_mib(Grid& grid, const std::vector<int>& port_hyp) {
  const auto& tim = grid.tim;
  const int pci = tim.pci;
  const std::string cp = tim.cp;
  const auto re = pbch_re(cp, pci);
  const int off = grid.n_sc / 2 - 36;
  const int m_bit = cp == "normal" ? 1920 : 1728;
  const auto cg = seq3gpp::gold(static_cast<uint32_t>(pci), m_bit);
  dvec c(m_bit);
  for (int i = 0; i < m_bit; ++i) c[i] = 1.0 - 2.0 * cg[i];
  const int nper = m_bit / 4;
  std::vector<int> frames;
  for (const auto& [fi, sf] : grid.subframes({0})) frames.push_back(fi);
  std::map<std::pair<int, int>, cfmat> H_cache;
  std::optional<Mib> best;
  auto seg_llr = [&](const dvec& l, int j) {
    dvec o(nper);
    for (int i = 0; i < nper; ++i) o[i] = l[i] * c[j * nper + i];
    return o;
  };
  for (int P : port_hyp) {
    std::map<int, dvec> llrs;
    for (int fi : frames) {
      std::vector<cfvec> H(P);
      for (int p = 0; p < P; ++p) {
        auto key = std::make_pair(fi, p);
        if (!H_cache.count(key)) H_cache.emplace(key, grid.channel(fi, 0, p));
        const cfmat& Hm = H_cache.at(key);
        H[p].resize(re.size());
        for (size_t i = 0; i < re.size(); ++i) H[p][i] = Hm(re[i].first, re[i].second + off);
      }
      cfvec r(re.size());
      for (size_t i = 0; i < re.size(); ++i) r[i] = grid.Yp(fi, 0, re[i].first)[re[i].second + off];
      dvec llr = qpsk_llr(td_combine(r, H));
      dvec ab(llr.size());
      for (size_t i = 0; i < llr.size(); ++i) ab[i] = std::fabs(llr[i]);
      const double sc = np::mean(ab) + 1e-30;
      for (auto& v : llr) v /= sc;
      llrs[fi] = std::move(llr);
    }
    // single frames, each with its 4 possible positions in the 40 ms scrambling period
    for (int fi : frames) {
      if (nper < 480) throw std::invalid_argument("cannot reshape array of size 432 into shape (4,120)");
      dvec cons(4);
      for (int j = 0; j < 4; ++j) {
        const dvec d = seg_llr(llrs[fi], j);
        dvec col2(120), sq(480);
        for (int i = 0; i < 120; ++i) {
          const double s = ((d[i] + d[120 + i]) + d[240 + i]) + d[360 + i];
          col2[i] = s * s;
        }
        for (int i = 0; i < 480; ++i) sq[i] = d[i] * d[i];
        cons[j] = np::pairwise_sum(col2.data(), col2.size()) - np::pairwise_sum(sq.data(), sq.size());
      }
      std::vector<int> order = {0, 1, 2, 3};
      std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return cons[a] < cons[b]; });
      std::reverse(order.begin(), order.end());
      std::vector<int> tries = {order[0]};
      if (!(cons[order[0]] > 2 * std::max(cons[order[1]], 1e-9))) tries.push_back(order[1]);
      for (int j : tries) {
        auto res = try_bch(seg_llr(llrs[fi], j), P);
        if (res) {
          const int sfn = (res->sfn_msb8 << 2) | j;
          Mib out = *res;
          out.n_ports = P;
          out.sfn = sfn;
          out.frame_index = fi;
          out.frames_combined = 1;
          out.sfn_frame0 = static_cast<int>(pymod(sfn - fi, 1024));
          if (!best) {
            best = out;
            best->frames_ok.clear();
          }
          if (best->n_ports == P) best->frames_ok.emplace_back(fi, sfn);
        }
      }
    }
    if (best) break;
    // soft combination over frames of the same BCH period
    for (int j0 = 0; j0 < 4 && !best; ++j0) {
      std::vector<std::pair<int, std::vector<std::pair<int, int>>>> groups;
      for (int fi : frames) {
        const int g = (fi + j0) / 4, j = (fi + j0) % 4;
        auto it = std::find_if(groups.begin(), groups.end(), [&](const auto& x) { return x.first == g; });
        if (it == groups.end()) {
          groups.push_back({g, {}});
          it = groups.end() - 1;
        }
        it->second.emplace_back(fi, j);
      }
      for (const auto& [g, mem] : groups) {
        if (mem.size() < 2) continue;
        dmat acc;
        for (size_t q = 0; q < mem.size(); ++q) {
          const dvec l = seg_llr(llrs[mem[q].first], mem[q].second);
          dmat d = cc_rate_recover(l.data(), l.size(), 40);
          if (q == 0) {
            acc = std::move(d);
          } else {
            for (size_t i = 0; i < acc.data.size(); ++i) acc.data[i] += d.data[i];
          }
        }
        auto res = try_bch_soft(acc, P);
        if (res) {
          const int fi = mem[0].first, j = mem[0].second;
          const int sfn = (res->sfn_msb8 << 2) | j;
          Mib out = *res;
          out.n_ports = P;
          out.sfn = sfn;
          out.frame_index = fi;
          out.frames_combined = static_cast<int>(mem.size());
          out.sfn_frame0 = static_cast<int>(pymod(sfn - fi, 1024));
          for (const auto& m : mem) out.frames_ok.emplace_back(m.first, -1);
          best = out;
          break;
        }
      }
    }
    if (best) break;
  }
  return best;
}

// ============================================================== front ends
Grid front_end(const Channelizer& ch, const Cell& cell, int n_rb, const CellTiming* timing,
               const std::vector<int>& sfs) {
  const CarrierSlice s = slice_carrier(ch, cell.carrier_hz, n_rb);
  CellTiming tm;
  if (timing == nullptr) {
    tm = acquire(*s.y, s.fs, s.nfft, cell);
  } else {
    tm = *timing;
    tm.cfo_hz = 0.0;
  }
  Grid g(s.y, s.fs, s.nfft, n_rb, tm, sfs);
  g.apply_cfo(g.cp_cfo());
  double q = 0;
  for (int i = 0; i < 2; ++i) {
    const auto [cfo, qq] = g.estimate_cfo();
    q = qq;
    g.apply_cfo(cfo);
  }
  const auto [alias, fr] = g.cfo_alias();
  if (alias != 0.0) {
    g.apply_cfo(alias);
    g.tim.notes.push_back(fmt("CFO alias resolved: %+.0f Hz (within-slot CRS residual %+.0f Hz)", alias, fr));
  }
  g.tim.notes.push_back(fmt("residual CFO %+.0f Hz (CP then CRS), CRS slot coherence %.2f", g.tim.cfo_hz, q));
  return g;
}

Grid front_end_raw(std::shared_ptr<const cfvec> x, double fs, double fc, const Cell& cell, int n_rb,
                   const CellTiming& timing, const std::vector<int>& sfs) {
  const int nfft = static_cast<int>(py_round_int(fs / 15e3));
  if (std::fabs(nfft * 15e3 - fs) > 1e-3) throw std::invalid_argument("fs is not a multiple of 15 kHz");
  Grid g(std::move(x), fs, nfft, n_rb, timing, sfs, 0.25, cell.carrier_hz + timing.cfo_hz - fc);
  double q = 0;
  for (int i = 0; i < 2; ++i) {
    const auto [cfo, qq] = g.estimate_cfo();
    q = qq;
    g.apply_cfo(cfo);
  }
  const auto [alias, fr] = g.cfo_alias();
  (void)fr;
  if (alias != 0.0) g.apply_cfo(alias);
  g.tim.notes.push_back(fmt("full-band grid from raw IQ (%d-point FFT per symbol), CRS slot coherence %.2f", nfft, q));
  return g;
}

}  // namespace si::rx::lte::pbch
