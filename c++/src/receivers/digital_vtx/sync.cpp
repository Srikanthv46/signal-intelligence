// python: receivers/digital_vtx/sync.py (same steps, same order; numpy rounding = half to even, numpy complex
// division by a real = Smith's algorithm, np.exp(1j*x) = libm cexp).
#include "receivers/digital_vtx/sync.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <string>

#include "core/fft.hpp"
#include "core/npcompat.hpp"
#include "core/pyfmt.hpp"
#include "receivers/digital_vtx/common.hpp"

namespace si::rx::digital_vtx::sync {

namespace {

constexpr double ZC_COH = 0.35, ZC_K = 6.0, POW_MIN = 0.05, CLUSTER_RAD = 0.04, ROOT_MIN = 0.45;
constexpr double OCC_REL = 0.25, FLAT_UL = 0.02, D1_K = 5.0;
constexpr double FRAME_REFINE_STEP = 5e-4, FRAME_TOL_S = 50e-6;
constexpr int64_t MIN_TONES = 48, OCC_RUN = 9, SCAN_SYMS = 4;
constexpr int64_t MIN_UNRESOLVED = 3, FRAME_REFINE_MIN = 4, FRAME_REFINE_N = 100, FRAME_ANCHORS = 64;
constexpr size_t MAX_SYMBOLS = 1200, MAX_SEQ = 4;
constexpr int64_t STD_LENGTHS[] = {601, 1201};

using detail::expj;
using detail::kPi;
using detail::trunc_i;

int64_t np_round(double v) { return static_cast<int64_t>(std::nearbyint(v)); }  // half to even

double py_fmod(double a, double b) {  // python float % (and numpy remainder) for b > 0
  double r = std::fmod(a, b);
  if (r != 0.0 && ((b < 0) != (r < 0))) r += b;
  return r;
}

bool isprime(int64_t n) {
  if (n <= 2 || n % 2 == 0) return false;
  const int64_t lim = static_cast<int64_t>(std::pow(static_cast<double>(n), 0.5));
  for (int64_t d = 3; d <= lim; d += 2)
    if (n % d == 0) return false;
  return true;
}

cd angle_exp(double x) { return expj(x); }                  // np.exp(1j * x)
double wrap(double x) { return std::arg(angle_exp(x)); }     // np.angle(np.exp(1j * x))

struct Sym {
  int64_t s, ri, k;
  bool operator<(const Sym& o) const { return s != o.s ? s < o.s : ri != o.ri ? ri < o.ri : k < o.k; }
};

cdvec movsum_c(const cdvec& v, size_t k) {
  cdvec c(v.size() + 1, cd(0, 0));
  for (size_t i = 0; i < v.size(); ++i) c[i + 1] = c[i] + v[i];
  cdvec o(c.size() - k);
  for (size_t i = 0; i < o.size(); ++i) o[i] = c[i + k] - c[i];
  return o;
}

dvec movsum_r(const dvec& v, size_t k) {
  dvec c(v.size() + 1, 0.0);
  for (size_t i = 0; i < v.size(); ++i) c[i + 1] = c[i] + v[i];
  dvec o(c.size() - k);
  for (size_t i = 0; i < o.size(); ++i) o[i] = c[i + k] - c[i];
  return o;
}

// python _symbols: symbols on each run's folded grid, plus an off-grid burst-start symbol (k = -1)
std::vector<Sym> symbols(const cdvec& y, int64_t N, int64_t ncp, double Lf, const std::vector<blind::Run>& runs,
                         double ofs, cdvec& cs) {
  const int64_t ny = static_cast<int64_t>(y.size());
  cdvec c(static_cast<size_t>(ny - N));
  dvec e(static_cast<size_t>(ny - N));
  for (int64_t i = 0; i < ny - N; ++i) {
    c[i] = np::cmul(y[i], std::conj(y[i + N]));
    e[i] = (np::cabs2(y[i]) + np::cabs2(y[i + N])) / 2;
  }
  cs = movsum_c(c, static_cast<size_t>(ncp));
  const dvec es = movsum_r(e, static_cast<size_t>(ncp));
  const int64_t lm = static_cast<int64_t>(cs.size());
  dvec m(cs.size());
  for (size_t i = 0; i < m.size(); ++i) m[i] = np::cabs(cs[i]) / (es[i] + 1e-30);
  std::vector<Sym> out;
  for (size_t ri = 0; ri < runs.size(); ++ri) {
    const int64_t a = std::max<int64_t>(0, trunc_i(runs[ri].t0 * ofs));
    const int64_t b = std::min<int64_t>(lm - 1, trunc_i(runs[ri].t1 * ofs));
    const int64_t n_sym = trunc_i(detail::py_floordiv(static_cast<double>(b - a), Lf));
    if (n_sym < 3) continue;
    const int64_t nph = static_cast<int64_t>(std::ceil(Lf));
    auto grid = [&](int64_t ph, int64_t i) {
      return std::min(np_round(static_cast<double>(a + ph) + static_cast<double>(i) * Lf), lm - 1);
    };
    double best = -1.0;
    int64_t phase = 0;
    dvec row(static_cast<size_t>(n_sym));
    for (int64_t ph = 0; ph < nph; ++ph) {
      for (int64_t i = 0; i < n_sym; ++i) row[i] = m[grid(ph, i)];
      const double v = np::sum(row);
      if (v > best) best = v, phase = ph;
    }
    std::vector<int64_t> st;
    for (int64_t i = 0; i < n_sym; ++i) {
      const int64_t s = grid(phase, i);
      if (s + ncp + N <= ny) st.push_back(s);
    }
    for (size_t k = 0; k < st.size(); ++k) out.push_back({st[k], static_cast<int64_t>(ri), static_cast<int64_t>(k)});
    if (!st.empty()) {  // off-grid lead: best CP peak in the two periods before
      const int64_t lo = std::max<int64_t>(0, trunc_i(static_cast<double>(st[0]) - 2 * Lf));
      const int64_t hi = std::min<int64_t>(lm, trunc_i(static_cast<double>(st[0]) - 0.5 * Lf));
      if (hi > lo) {
        const int64_t j = lo + static_cast<int64_t>(np::argmax(m.data() + lo, static_cast<size_t>(hi - lo)));
        if (m[j] > 0.5 && std::fabs(static_cast<double>(j) - (static_cast<double>(st[0]) - Lf)) > ncp / 4)
          out.push_back({j, static_cast<int64_t>(ri), -1});
      }
    }
  }
  std::sort(out.begin(), out.end());
  if (out.size() > MAX_SYMBOLS) out.resize(MAX_SYMBOLS);
  return out;
}

struct Branch {
  std::vector<uint8_t> msk;
  std::vector<int64_t> idx;
};

// python _branches(k): contiguous (DC a gap in the index), comb2_even, comb2_odd
std::vector<std::pair<std::string, Branch>> branches(const std::vector<int64_t>& k) {
  std::vector<std::pair<std::string, Branch>> out;
  const int64_t kmin = *std::min_element(k.begin(), k.end());
  Branch c;
  for (int64_t v : k) c.msk.push_back(v != 0), c.idx.push_back(v - kmin);
  out.emplace_back("contiguous", c);
  for (int par : {0, 1}) {
    Branch b;
    int64_t mn = INT64_MAX;
    for (int64_t v : k)
      if (v != 0 && detail::pymod(v, 2) == par) mn = std::min(mn, v);
    for (int64_t v : k) {
      b.msk.push_back(v != 0 && detail::pymod(v, 2) == par);
      b.idx.push_back(mn == INT64_MAX ? 0 : static_cast<int64_t>(std::floor(static_cast<double>(v - mn) / 2.0)));
    }
    out.emplace_back(par == 0 ? "comb2_even" : "comb2_odd", b);
  }
  return out;
}

// python _branch_dd: mean second difference over consecutive indices -> (mean, pairs)
std::pair<cd, int64_t> branch_dd(const std::vector<int64_t>& n, const cdvec& A) {
  const size_t L = A.size();
  if (L < 3) return {cd(0, 0), 0};
  cdvec D(L - 1), DD;
  std::vector<uint8_t> ok1(L - 1);
  for (size_t i = 0; i + 1 < L; ++i) ok1[i] = n[i + 1] - n[i] == 1, D[i] = np::cmul(A[i + 1], std::conj(A[i]));
  for (size_t i = 0; i + 1 < D.size(); ++i)
    if (ok1[i + 1] && ok1[i]) DD.push_back(np::cmul(D[i + 1], std::conj(D[i])));
  if (DD.empty()) return {cd(0, 0), 0};
  return {np::mean(DD), static_cast<int64_t>(DD.size())};
}

// python _exact: mean over symbols of max |FFT(A * zc*)| / tones
double exact(const std::vector<cdvec>& Vs, size_t nv, const std::vector<int64_t>& n, int64_t L, int64_t u) {
  const int64_t nmax = *std::max_element(n.begin(), n.end());
  const size_t nf = size_t(1) << static_cast<int>(std::ceil(std::log2(static_cast<double>(2 * (nmax + 1)))));
  cdvec z(n.size());
  const double pu = kPi * static_cast<double>(u), inv = 1.0 / static_cast<double>(L);
  for (size_t i = 0; i < n.size(); ++i)
    z[i] = expj(pu * static_cast<double>(n[i]) * (static_cast<double>(n[i]) + 1.0) * inv);
  double acc = 0.0;
  const size_t cnt = std::min(nv, Vs.size());
  cdvec g(nf);
  for (size_t s = 0; s < cnt; ++s) {
    std::fill(g.begin(), g.end(), cd(0, 0));
    for (size_t i = 0; i < n.size(); ++i) g[static_cast<size_t>(n[i])] = np::cmul(Vs[s][i], z[i]);
    const cdvec F = fft::fft(g);
    double mx = 0.0;
    for (const cd& v : F) mx = std::max(mx, np::cabs(v));
    acc += mx / static_cast<double>(Vs[s].size());
  }
  return acc / static_cast<double>(cnt);
}

struct Rec {
  int64_t i;
  std::string branch;
  double coh, ang;
};

struct Cluster {
  std::string branch, bname;
  double angle;
  std::vector<Rec> members;
  std::optional<int64_t> L, root;
  double corr = 0.0, ratio = 0.0;
  std::optional<std::string> basis;
  std::vector<uint8_t> occ;
};

}  // namespace

Json fingerprint(const cdvec& y, double ofs, double tu, double ts, double bw, const std::vector<blind::Run>& runs,
                 std::optional<double> frame_s) {
  Json out = Json::object();
  out["sequences"] = Json::array();
  out["n_symbols"] = 0;
  if (y.empty() || runs.empty()) return out;
  const int64_t N = np_round(tu * ofs);
  const int64_t ncp = np_round((ts - tu) * ofs);
  const double Lf = ts * ofs;
  if (ncp < 2 || static_cast<int64_t>(y.size()) < 4 * N) return out;
  cdvec cs;
  const std::vector<Sym> syms = symbols(y, N, ncp, Lf, runs, ofs, cs);
  if (syms.empty()) return out;
  const size_t ns = syms.size();
  cdvec good;
  for (const Sym& s : syms)
    if (s.s + ncp <= static_cast<int64_t>(cs.size())) good.push_back(cs[s.s]);
  const double eps = good.empty() ? 0.0 : std::arg(np::sum(good)) / (2 * kPi * static_cast<double>(N));
  const int64_t off = ncp / 2;
  const int64_t K = trunc_i(std::floor(bw / 2 * tu)) + 2;
  std::vector<int64_t> k;
  for (int64_t v = -K; v <= K; ++v) k.push_back(v);
  const size_t nk = k.size();
  std::vector<cdvec> Xb(ns, cdvec(nk));
  std::vector<dvec> P(ns, dvec(nk));
  {
    cdvec w(static_cast<size_t>(N));
    const double tp = 2 * kPi * eps;
    for (size_t r = 0; r < ns; ++r) {
      for (int64_t n = 0; n < N; ++n) {
        const int64_t W = syms[r].s + off + n;
        w[n] = np::cmul(y[W], expj(tp * static_cast<double>(W)));
      }
      const cdvec X = fft::fft(w);
      for (size_t j = 0; j < nk; ++j) {
        Xb[r][j] = X[static_cast<size_t>(detail::pymod(k[j], N))];
        P[r][j] = np::cabs2(Xb[r][j]);
      }
    }
  }
  const auto br = branches(k);
  out["n_symbols"] = static_cast<int64_t>(ns);
  auto unit = [](const cd& v) { return np::cdiv(v, cd(np::cabs(v) + 1e-30, 0.0)); };
  // 2. per-symbol branch coherence
  std::vector<Rec> rec;
  for (size_t i = 0; i < ns; ++i) {
    const double med = np::median(P[i]);
    std::map<std::string, std::pair<double, double>> res;
    for (const auto& [name, b] : br) {
      std::vector<int64_t> nidx;
      cdvec A;
      for (size_t j = 0; j < nk; ++j)
        if (b.msk[j] && P[i][j] > POW_MIN * med) nidx.push_back(b.idx[j]), A.push_back(unit(Xb[i][j]));
      if (static_cast<int64_t>(A.size()) < MIN_TONES) continue;
      const auto [d, npair] = branch_dd(nidx, A);
      if (npair < MIN_TONES) continue;
      const double coh = np::cabs(d);
      if (coh > std::max(ZC_COH, ZC_K / std::sqrt(static_cast<double>(npair)))) res[name] = {coh, std::arg(d)};
    }
    const int64_t ii = static_cast<int64_t>(i);
    if (res.count("contiguous")) {
      rec.push_back({ii, "contiguous", res["contiguous"].first, res["contiguous"].second});
    } else if (res.count("comb2_even") && res.count("comb2_odd") &&
               std::fabs(wrap(res["comb2_even"].second - res["comb2_odd"].second)) > CLUSTER_RAD) {
      rec.push_back({ii, "comb2_dual_even", res["comb2_even"].first, res["comb2_even"].second});
      rec.push_back({ii, "comb2_dual_odd", res["comb2_odd"].first, res["comb2_odd"].second});
    } else {
      for (const char* n_ : {"comb2_even", "comb2_odd"})
        if (res.count(n_)) rec.push_back({ii, n_, res[n_].first, res[n_].second});
    }
  }
  // 2b. burst-start symbols the coherence test missed (low SNR): the first difference of a ZC is a tone at -u / L
  {
    std::vector<uint8_t> have(ns, 0);
    for (const Rec& r : rec)
      if (r.branch == "contiguous") have[static_cast<size_t>(r.i)] = 1;
    const Branch& b = br[0].second;
    for (size_t i = 0; i < ns; ++i) {
      if (syms[i].k > 0 || have[i]) continue;
      const double med = np::median(P[i]);
      std::vector<int64_t> n;
      cdvec A;
      for (size_t j = 0; j < nk; ++j)
        if (b.msk[j] && P[i][j] > POW_MIN * med) n.push_back(b.idx[j]), A.push_back(unit(Xb[i][j]));
      int64_t npair = 0;
      for (size_t q = 0; q + 1 < n.size(); ++q) npair += n[q + 1] - n[q] == 1;
      if (npair < MIN_TONES) continue;
      const int64_t nmax = *std::max_element(n.begin(), n.end());
      const size_t nf = size_t(1) << static_cast<int>(std::ceil(std::log2(static_cast<double>(4 * (nmax + 1)))));
      cdvec g(nf, cd(0, 0));
      for (size_t q = 0; q + 1 < n.size(); ++q)
        if (n[q + 1] - n[q] == 1) g[static_cast<size_t>(n[q])] = np::cmul(A[q + 1], std::conj(A[q]));
      const cdvec F = fft::fft(g);
      size_t jm = 0;
      double fm = -1.0;
      for (size_t q = 0; q < nf; ++q) {
        const double v = np::cabs(F[q]);
        if (v > fm) fm = v, jm = q;
      }
      const double coh = fm / static_cast<double>(npair);
      if (coh > D1_K / std::sqrt(static_cast<double>(npair)))
        rec.push_back({static_cast<int64_t>(i), "contiguous", coh,
                       wrap(2 * kPi * static_cast<double>(jm) / static_cast<double>(nf))});
    }
  }
  // 3. clusters by (branch, angle)
  std::vector<Rec> srt = rec;
  std::stable_sort(srt.begin(), srt.end(), [](const Rec& a, const Rec& b) { return -a.coh < -b.coh; });
  std::vector<Cluster> cl;
  for (const Rec& r : srt) {
    bool put = false;
    for (Cluster& c : cl)
      if (c.branch == r.branch && std::fabs(wrap(r.ang - c.angle)) < CLUSTER_RAD) {
        c.members.push_back(r), put = true;
        break;
      }
    if (!put) {
      Cluster c;
      c.branch = r.branch, c.angle = r.ang, c.members = {r};
      cl.push_back(c);
    }
  }
  dvec t(ns);
  for (size_t i = 0; i < ns; ++i) t[i] = static_cast<double>(syms[i].s) / ofs;
  auto branch_of = [&](const std::string& name) -> const Branch& {
    for (const auto& [n_, b] : br)
      if (n_ == name) return b;
    return br[0].second;
  };
  for (Cluster& c : cl) {
    c.bname = c.branch.size() >= 4 && c.branch.compare(c.branch.size() - 4, 4, "even") == 0 ? "comb2_even"
              : c.branch.size() >= 3 && c.branch.compare(c.branch.size() - 3, 3, "odd") == 0 ? "comb2_odd"
                                                                                               : "contiguous";
    std::vector<int64_t> idx;
    cdvec ph;
    for (const Rec& m : c.members) idx.push_back(m.i), ph.push_back(angle_exp(m.ang));
    std::sort(idx.begin(), idx.end());
    const double ang = std::arg(np::mean(ph));
    c.ratio = py_fmod(-ang / (2 * kPi), 1.0);
    const Branch& b = branch_of(c.bname);
    dvec pm(nk, 0.0);
    for (int64_t i : idx)
      for (size_t j = 0; j < nk; ++j) pm[j] += P[i][j];
    for (double& v : pm) v = v / static_cast<double>(idx.size());
    std::vector<size_t> bi;
    for (size_t j = 0; j < nk; ++j)
      if (b.msk[j]) bi.push_back(j);
    dvec pmb;
    for (size_t j : bi) pmb.push_back(pm[j]);
    const double med1 = np::median(pmb);
    dvec sel;
    for (double v : pmb)
      if (v > POW_MIN * med1) sel.push_back(v);
    const double med2 = np::median(sel);
    std::vector<int> on(pmb.size());
    for (size_t j = 0; j < pmb.size(); ++j) on[j] = pmb[j] > OCC_REL * med2;
    std::vector<uint8_t> core(pmb.size(), 0);
    const int64_t h = OCC_RUN / 2;
    for (int64_t j = 0; j < static_cast<int64_t>(pmb.size()); ++j) {
      int cnt = 0;
      for (int64_t q = j - h; q <= j + h; ++q)
        if (q >= 0 && q < static_cast<int64_t>(pmb.size())) cnt += on[q];
      core[j] = 2 * cnt > OCC_RUN;  // convolve(on, ones/OCC_RUN, 'same') > 0.5
    }
    c.occ.assign(nk, 0);
    int64_t j0 = -1, j1 = -1;
    for (size_t j = 0; j < core.size(); ++j)
      if (core[j]) j1 = static_cast<int64_t>(j), j0 = j0 < 0 ? static_cast<int64_t>(j) : j0;
    if (j0 >= 0)
      for (int64_t j = j0; j <= j1; ++j) c.occ[bi[j]] = 1;
    std::vector<int64_t> n_occ;
    std::vector<size_t> occ_j;
    for (size_t j = 0; j < nk; ++j)
      if (c.occ[j]) n_occ.push_back(b.idx[j]), occ_j.push_back(j);
    const int64_t span = n_occ.empty() ? 0
                                       : *std::max_element(n_occ.begin(), n_occ.end()) -
                                             *std::min_element(n_occ.begin(), n_occ.end()) + 1;
    if (span < MIN_TONES) continue;
    const int64_t n0 = *std::min_element(n_occ.begin(), n_occ.end());
    std::vector<int64_t> nn;
    for (int64_t v : n_occ) nn.push_back(v - n0);
    std::vector<cdvec> Vs;
    for (size_t q = 0; q < idx.size() && q < 16; ++q) {
      cdvec A;
      for (size_t j : occ_j) A.push_back(unit(Xb[idx[q]][j]));
      Vs.push_back(A);
    }
    std::vector<std::pair<int64_t, std::string>> Ls;
    for (int64_t p = trunc_i(0.98 * static_cast<double>(span)); p < span + 3; ++p)
      if (isprime(p)) Ls.push_back({p, "span"});
    for (int64_t s : STD_LENGTHS) {
      const bool in_ls = std::any_of(Ls.begin(), Ls.end(), [&](const auto& q) { return q.first == s; });
      if (0.75 * static_cast<double>(s) <= static_cast<double>(span) &&
          static_cast<double>(span) <= 1.05 * static_cast<double>(s) && !in_ls)
        Ls.push_back({s, std::llabs(s - span) <= 2 ? "span" : "standard length (band cut)"});
    }
    double bq = 0.0;
    std::optional<int64_t> bL, bu;
    std::string bbasis;
    for (const auto& [L, basis] : Ls) {
      const int64_t u0 = np_round(static_cast<double>(L) * c.ratio);
      const int64_t w = std::max<int64_t>(1, static_cast<int64_t>(std::ceil(0.012 * static_cast<double>(L))));
      for (int64_t u = u0 - w; u <= u0 + w; ++u)
        if (u > 0 && u < L) {
          const double q = exact(Vs, SCAN_SYMS, nn, L, u);
          if (q > bq) bq = q, bL = L, bu = u, bbasis = basis;
        }
    }
    c.corr = bu ? exact(Vs, Vs.size(), nn, *bL, *bu) : 0.0;
    if (c.corr >= ROOT_MIN) c.L = bL, c.root = bu, c.basis = bbasis;
  }
  // clusters that resolve to the same sequence are one; unresolved near-flat phase is not a ZC
  std::vector<size_t> order(cl.size());
  for (size_t i = 0; i < cl.size(); ++i) order[i] = i;
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return cl[a].members.size() > cl[b].members.size(); });
  std::vector<Cluster> merged;
  for (size_t oi : order) {
    Cluster& c = cl[oi];
    if (!c.root && (std::min(c.ratio, 1 - c.ratio) < FLAT_UL ||
                    static_cast<int64_t>(c.members.size()) < MIN_UNRESOLVED))
      continue;
    Cluster* hst = nullptr;
    if (c.root)
      for (Cluster& m : merged)
        if (m.branch == c.branch && m.L == c.L && m.root == c.root) {
          hst = &m;
          break;
        }
    if (hst) {
      hst->members.insert(hst->members.end(), c.members.begin(), c.members.end());
      hst->corr = std::max(hst->corr, c.corr);
    } else {
      merged.push_back(c);
    }
  }
  std::vector<Json> seqs;
  for (Cluster& c : merged) {
    std::vector<Rec> mem = c.members;
    std::sort(mem.begin(), mem.end(), [](const Rec& a, const Rec& b) {
      return a.i != b.i ? a.i < b.i : a.branch != b.branch ? a.branch < b.branch : a.coh != b.coh ? a.coh < b.coh : a.ang < b.ang;
    });
    std::vector<int64_t> idx;
    dvec cohs;
    for (const Rec& m : mem) idx.push_back(m.i), cohs.push_back(m.coh);
    dvec tt, sp;
    std::vector<int64_t> pos;
    for (int64_t i : idx) tt.push_back(t[i]), pos.push_back(syms[i].k);
    for (size_t i = 1; i < tt.size(); ++i) {
      const double v = (tt[i] - tt[i - 1]) / ts;
      if (v > 0.5 && v < 60) sp.push_back(v);
    }
    std::map<int64_t, int64_t> cnt;
    for (double v : sp) cnt[np_round(v)]++;
    std::vector<int64_t> spv, spn;
    for (const auto& [v, n] : cnt) spv.push_back(v), spn.push_back(-n);
    const auto ord = np::argsort_stable(spn);
    Json spacing = Json::array();
    for (size_t q = 0; q < ord.size() && q < 3; ++q) spacing.push_back(spv[static_cast<size_t>(ord[q])]);
    std::vector<int64_t> pp;
    for (int64_t p : pos) pp.push_back(p + 1);
    const auto bc = np::bincount(pp);
    const int64_t bpos = static_cast<int64_t>(np::argmax(bc)) - 1;
    int64_t tones = 0;
    for (uint8_t v : c.occ) tones += v;
    const bool dual = c.branch.rfind("comb2_dual", 0) == 0;
    Json q = Json::object();
    q["kind"] = "zadoff_chu";
    q["mapping"] = dual ? std::string("comb2_dual") : c.branch;
    q["branch"] = c.bname;
    q["length"] = c.L ? Json(*c.L) : Json(nullptr);
    q["root"] = c.root ? Json(*c.root) : Json(nullptr);
    q["length_basis"] = c.basis ? Json(*c.basis) : Json(nullptr);
    q["u_over_l"] = c.root ? py_round(static_cast<double>(*c.root) / static_cast<double>(*c.L), 4) : py_round(c.ratio, 4);
    q["root_corr"] = py_round(c.corr, 2);
    q["coherence"] = py_round(np::median(cohs), 2);
    q["n_symbols"] = static_cast<int64_t>(idx.size());
    q["tones"] = tones;
    q["spacing_symbols"] = spacing;
    q["burst_position"] = bpos;
    if (frame_s && *frame_s != 0.0) {
      double F = *frame_s;
      std::vector<uint8_t> inl(tt.size(), 1);
      if (static_cast<int64_t>(idx.size()) >= FRAME_REFINE_MIN) {
        // the sequence times give the frame better than jittery low-SNR bursts: most symbols within FRAME_TOL_S
        // of the grid, then the least deviation (python: same order of periods and anchors)
        const size_t na = std::min<size_t>(tt.size(), FRAME_ANCHORS);
        int64_t bc_ = -1;
        double bd = 0.0;
        dvec row(tt.size());
        std::vector<uint8_t> okr(tt.size());
        for (int64_t kq = -FRAME_REFINE_N; kq <= FRAME_REFINE_N; ++kq) {
          const double Pq = *frame_s * (1 + FRAME_REFINE_STEP * static_cast<double>(kq));
          int64_t cmax = -1;
          std::vector<int64_t> cnt(na);
          dvec dev(na);
          std::vector<std::vector<uint8_t>> oks(na);
          for (size_t a = 0; a < na; ++a) {
            int64_t c_ = 0;
            for (size_t s = 0; s < tt.size(); ++s) {
              const double d = std::fabs(py_fmod(tt[s] - tt[a] + Pq / 2, Pq) - Pq / 2);
              okr[s] = d < FRAME_TOL_S;
              row[s] = okr[s] ? d : 0.0;
              c_ += okr[s];
            }
            cnt[a] = c_, dev[a] = np::sum(row), oks[a] = okr;
            cmax = std::max(cmax, c_);
          }
          size_t a = 0;
          double dmin = INFINITY;
          for (size_t q = 0; q < na; ++q) {
            const double v = cnt[q] == cmax ? dev[q] : INFINITY;
            if (v < dmin) dmin = v, a = q;
          }
          if (cnt[a] > bc_ || (cnt[a] == bc_ && dev[a] < bd)) bc_ = cnt[a], bd = dev[a], F = Pq, inl = oks[a];
        }
      }
      dvec ph(tt.size());
      cdvec ex;
      for (size_t i = 0; i < tt.size(); ++i) {
        ph[i] = py_fmod(tt[i], F) / F * 2 * kPi;
        if (inl[i]) ex.push_back(angle_exp(ph[i]));
      }
      const double mph = py_fmod(std::arg(np::mean(ex)), 2 * kPi);
      dvec dev(ph.size());
      for (size_t i = 0; i < ph.size(); ++i) dev[i] = std::fabs(wrap(ph[i] - mph));
      const double spread = np::median(dev) / (2 * kPi) * F;
      double n_fr = 0.0;
      for (const auto& r : runs) n_fr += std::max(1.0, (r.t1 - r.t0) / F);
      q["frame_us"] = py_round(F * 1e6, 1);
      q["frame_phase_us"] = py_round(mph / (2 * kPi) * F * 1e6, 1);
      q["frame_phase_spread_us"] = py_round(spread * 1e6, 1);
      q["per_frame"] = py_round(static_cast<double>(idx.size()) / std::max(1.0, n_fr), 2);
    }
    seqs.push_back(q);
  }
  std::stable_sort(seqs.begin(), seqs.end(), [](const Json& a, const Json& b) {
    const int ra = a["root"].is_null() ? 0 : 1, rb = b["root"].is_null() ? 0 : 1;
    if (ra != rb) return ra > rb;
    return a["n_symbols"].get<int64_t>() > b["n_symbols"].get<int64_t>();
  });
  if (seqs.size() > MAX_SEQ) seqs.resize(MAX_SEQ);
  out["sequences"] = seqs;
  return out;
}

}  // namespace si::rx::digital_vtx::sync
