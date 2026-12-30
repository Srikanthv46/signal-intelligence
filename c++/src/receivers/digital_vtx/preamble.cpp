// Matched preamble search engine (python receivers/digital_vtx/preamble.py).
#include "receivers/digital_vtx/preamble.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <mutex>
#include <string>

#include "core/fft.hpp"
#include "core/npcompat.hpp"
#include "core/parallel.hpp"
#include "receivers/digital_vtx/common.hpp"

namespace si::rx::digital_vtx::preamble {
namespace {

using detail::expj;
using detail::kPi;
using detail::py_floordiv;
using detail::trunc_i;

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr int64_t DT_FFT = 16;           // coherent(): wider position spans correlate by FFT

struct Rate {   // python _Rate: the template and its tables at one slice rate
  std::string name;
  double ofs = 0;
  size_t L = 0, n_fft = 0, d = 0;
  cfvec tpl, ctpl, p, fine, track;
  dvec fb, fq, f_fine, f_track;
  std::vector<size_t> occ;   // occupied template bins, by frequency
  cdvec tocc;                // conj(fft(tpl))[occ]
  double pnorm = 0;
  std::mutex mu;
  std::vector<std::pair<size_t, cfvec>> pf_cache;
};

// python template(S): the int8 template at S.rate, unit norm (float32 norm)
cfvec stored_of(const Spec& S) {
  cfvec v(S.length);
  double ss = 0;
  for (size_t k = 0; k < S.length; ++k) {
    v[k] = cf(static_cast<float>(S.iq[2 * k]), static_cast<float>(S.iq[2 * k + 1]));
    ss += static_cast<double>(v[k].real()) * v[k].real() + static_cast<double>(v[k].imag()) * v[k].imag();
  }
  const float nrm = static_cast<float>(std::sqrt(ss));
  for (auto& x : v) x = cf(x.real() / nrm, x.imag() / nrm);
  return v;
}

const cfvec& stored(const Spec& S) {
  static std::mutex mu;
  static std::vector<std::pair<std::string, std::unique_ptr<cfvec>>> cache;
  std::lock_guard<std::mutex> lk(mu);
  for (const auto& c : cache)
    if (c.first == S.name) return *c.second;
  cache.emplace_back(S.name, std::make_unique<cfvec>(stored_of(S)));
  return *cache.back().second;
}

// conj(tpl * exp(2j pi g / ofs k)) rows
cfvec grid_rows(const cfvec& t, const dvec& g, double ofs) {
  const size_t L = t.size();
  cfvec out(g.size() * L);
  for (size_t a = 0; a < g.size(); ++a) {
    const double w = (2 * kPi * g[a]) / ofs;
    for (size_t k = 0; k < L; ++k) {
      const cd v = cd(t[k].real(), t[k].imag()) * expj(w * static_cast<double>(k));
      out[a * L + k] = cf(static_cast<float>(v.real()), static_cast<float>(-v.imag()));
    }
  }
  return out;
}

const Rate& tables(const Spec& S, double ofs) {
  static std::mutex mu;
  static std::vector<std::unique_ptr<Rate>> cache;
  const cfvec& t0 = stored(S);
  std::lock_guard<std::mutex> lk(mu);
  for (const auto& r : cache)
    if (r->ofs == ofs && r->name == S.name) return *r;
  auto R = std::make_unique<Rate>();
  R->name = S.name;
  R->ofs = ofs;
  const size_t LENGTH = S.length, D = S.d;
  R->d = D;
  const size_t L = static_cast<size_t>(py_round_int(static_cast<double>(LENGTH) * ofs / S.rate));
  R->L = L;
  cdvec td(LENGTH);
  for (size_t k = 0; k < LENGTH; ++k) td[k] = cd(t0[k].real(), t0[k].imag());
  const cdvec F = fft::fft(td);
  cdvec G(L, cd(0, 0));
  const size_t h = std::min(LENGTH, L) / 2;
  for (size_t k = 0; k < h; ++k) {
    G[k] = F[k];
    G[L - h + k] = F[LENGTH - h + k];
  }
  const cdvec t = fft::ifft(G);
  double ss = 0;
  for (const auto& v : t) ss += v.real() * v.real() + v.imag() * v.imag();
  const double nrm = std::sqrt(ss);
  R->tpl.resize(L);
  R->ctpl.resize(L);
  for (size_t k = 0; k < L; ++k) {
    R->tpl[k] = cf(static_cast<float>(t[k].real() / nrm), static_cast<float>(t[k].imag() / nrm));
    R->ctpl[k] = std::conj(R->tpl[k]);
  }
  R->p.resize(L - D);
  double pp = 0;
  for (size_t k = 0; k + D < L; ++k) {
    R->p[k] = np::cmul(R->tpl[k], std::conj(R->tpl[k + D]));
    pp += std::norm(cd(R->p[k].real(), R->p[k].imag()));
  }
  R->pnorm = std::sqrt(pp);
  R->n_fft = 2 * L;
  R->fb = fft::fftfreq(R->n_fft, 1 / ofs);
  R->fq = fft::fftfreq(L, 1 / ofs);
  {   // python: occupied template bins (>= 0.1 x the mean of the top decile of |fft(tpl)|^2), sorted by frequency
    cdvec tt(L);
    for (size_t k = 0; k < L; ++k) tt[k] = cd(R->tpl[k].real(), R->tpl[k].imag());
    const cdvec Tt = fft::fft(tt);
    dvec pw(L);
    for (size_t k = 0; k < L; ++k) pw[k] = std::norm(Tt[k]);
    const double p90 = np::percentile(pw, 90.0);
    dvec top;
    for (double v : pw)
      if (v >= p90) top.push_back(v);
    const double thr = 0.1 * np::mean(top);
    for (size_t k = 0; k < L; ++k)
      if (pw[k] >= thr) R->occ.push_back(k);
    std::stable_sort(R->occ.begin(), R->occ.end(), [&](size_t a, size_t b) { return R->fq[a] < R->fq[b]; });
    for (size_t k : R->occ) R->tocc.push_back(std::conj(Tt[k]));
  }
  for (double v = -1e3; v <= 1000.5; v += 250.0) R->f_fine.push_back(v);
  for (double v = -1e3; v <= 1000.5; v += 500.0) R->f_track.push_back(v);
  R->fine = grid_rows(R->tpl, R->f_fine, ofs);
  R->track = grid_rows(R->tpl, R->f_track, ofs);
  cache.push_back(std::move(R));
  return *cache.back();
}

// conj(fft(template product, n)) (python _Rate.pf)
const cfvec& pf(const Rate& T, size_t n) {
  Rate& R = const_cast<Rate&>(T);
  std::lock_guard<std::mutex> lk(R.mu);
  for (const auto& c : R.pf_cache)
    if (c.first == n) return c.second;
  cfvec F = fft::fft(R.p.data(), R.p.size(), n);
  for (auto& v : F) v = std::conj(v);
  R.pf_cache.emplace_back(n, std::move(F));
  return R.pf_cache.back().second;
}

// python dm_score(y, T): robust z per start sample
dvec dm_score(const cfvec& y, const Rate& T) {
  const size_t D = T.d;
  const size_t nP = y.size() - D, Lp = T.p.size();
  cfvec P(nP);
  for (size_t i = 0; i < nP; ++i) P[i] = np::cmul(y[i], std::conj(y[i + D]));
  const size_t n = fft::next_fast_len(nP + Lp);
  cfvec F = fft::fft(P.data(), nP, n);
  const cfvec& Q = pf(T, n);
  for (size_t i = 0; i < n; ++i) F[i] = np::cmul(F[i], Q[i]);
  F = fft::ifft(F);
  const size_t nr = nP - Lp + 1;
  dvec cs(nP + 1, 0.0);
  for (size_t i = 0; i < nP; ++i) {
    const float a = std::abs(P[i]);
    cs[i + 1] = cs[i] + static_cast<double>(a * a);
  }
  dvec r(nr);
  for (size_t i = 0; i < nr; ++i)
    r[i] = static_cast<double>(std::abs(F[i])) / (std::sqrt(cs[i + Lp] - cs[i]) * T.pnorm + 1e-30);
  dvec rs;
  rs.reserve(nr / 8 + 1);
  for (size_t i = 0; i < nr; i += 8) rs.push_back(r[i]);
  const double med = np::median(rs);
  for (auto& v : rs) v = std::fabs(v - med);
  const double sig = 1.4826 * np::median(rs) + 1e-12;
  for (auto& v : r) v = (v - med) / sig;
  return r;
}

struct Coh {
  double v = 0;
  int64_t j = 0;
  double f = 0;
};

// python coherent(y, T, i, f, dt, grid): best |ncc| sqrt(L) at start i +- dt, carrier f + grid
Coh coherent(const cfvec& y, const Rate& T, int64_t i, double f, int64_t dt, bool fine) {
  const size_t L = T.L;
  const dvec& g = fine ? T.f_fine : T.f_track;
  const cfvec& rows = fine ? T.fine : T.track;
  const int64_t j0 = std::max<int64_t>(0, i - dt);
  const int64_t j1 = std::min<int64_t>(static_cast<int64_t>(y.size()) - static_cast<int64_t>(L), i + dt);
  if (j1 < j0) return {0.0, i, f};
  const size_t nj = static_cast<size_t>(j1 - j0 + 1), nf = g.size();
  const double sL = std::sqrt(static_cast<double>(L));
  std::vector<double> v(nf * nj);
  if (dt <= DT_FFT) {
    const double w = ((-2 * kPi) * f) / T.ofs;
    cfvec rot(L), S(L);
    for (size_t k = 0; k < L; ++k) {
      const cd e = expj(w * static_cast<double>(k));
      rot[k] = cf(static_cast<float>(e.real()), static_cast<float>(e.imag()));
    }
    for (size_t b = 0; b < nj; ++b) {
      const cf* src = y.data() + j0 + static_cast<int64_t>(b);
      double ss = 0;
      for (size_t k = 0; k < L; ++k) {
        S[k] = np::cmul(src[k], rot[k]);
        ss += std::norm(cd(S[k].real(), S[k].imag()));
      }
      const double nrm = std::sqrt(ss);
      for (size_t a = 0; a < nf; ++a) {
        const cf* t = rows.data() + a * L;
        double re = 0, im = 0;
        for (size_t k = 0; k < L; ++k) {
          const cf m = t[k] * S[k];
          re += m.real();
          im += m.imag();
        }
        v[a * nj + b] = static_cast<double>(static_cast<float>(std::hypot(re, im))) / (nrm + 1e-30) * sL;
      }
    }
  } else {   // FFT correlation of the window, per carrier offset
    const size_t nw = nj + L - 1;
    const cf* w = y.data() + j0;
    dvec e(nw + 1, 0.0);
    for (size_t q = 0; q < nw; ++q) e[q + 1] = e[q] + std::norm(cd(w[q].real(), w[q].imag()));
    const size_t n = fft::next_fast_len(nw + L);
    cfvec Ft = fft::fft(T.tpl.data(), L, n);
    for (auto& x : Ft) x = std::conj(x);
    cfvec wr(nw);
    for (size_t a = 0; a < nf; ++a) {
      const double ww = ((-2 * kPi) * (f + g[a])) / T.ofs;
      for (size_t q = 0; q < nw; ++q) {
        const cd r = expj(ww * static_cast<double>(q));
        wr[q] = np::cmul(w[q], cf(static_cast<float>(r.real()), static_cast<float>(r.imag())));
      }
      cfvec C = fft::fft(wr.data(), nw, n);
      for (size_t q = 0; q < n; ++q) C[q] = np::cmul(C[q], Ft[q]);
      C = fft::ifft(C);
      for (size_t b = 0; b < nj; ++b)
        v[a * nj + b] = static_cast<double>(std::abs(C[b])) / (std::sqrt(e[L + b] - e[b]) + 1e-30) * sL;
    }
  }
  double best = -1;
  size_t ba = 0, bb = 0;
  for (size_t a = 0; a < nf; ++a)
    for (size_t b = 0; b < nj; ++b)
      if (v[a * nj + b] > best) {
        best = v[a * nj + b];
        ba = a;
        bb = b;
      }
  return {best, j0 + static_cast<int64_t>(bb), f + g[ba]};
}

// python coherent_any(y, T, i, dt, f_max): every carrier |f| <= f_max (FFT of the matched product), then +-1 kHz
Coh coherent_any(const cfvec& y, const Rate& T, int64_t i, int64_t dt, double f_max) {
  const size_t L = T.L, N = T.n_fft;
  const int64_t j0 = std::max<int64_t>(0, i - dt);
  const int64_t j1 = std::min<int64_t>(static_cast<int64_t>(y.size()) - static_cast<int64_t>(L), i + dt);
  if (j1 < j0) return {0.0, i, 0.0};
  const size_t nj = static_cast<size_t>(j1 - j0 + 1);
  cfvec buf(nj * N, cf(0, 0));
  std::vector<double> nrm(nj);
  for (size_t b = 0; b < nj; ++b) {
    const cf* src = y.data() + j0 + static_cast<int64_t>(b);
    double ss = 0;
    for (size_t k = 0; k < L; ++k) {
      ss += std::norm(cd(src[k].real(), src[k].imag()));
      buf[b * N + k] = np::cmul(src[k], T.ctpl[k]);
    }
    nrm[b] = std::sqrt(ss) + 1e-30;
  }
  fft::c2c_rows(buf.data(), nj, N, true);
  double best = -1;
  size_t ba = 0, bb = 0;
  for (size_t b = 0; b < nj; ++b)
    for (size_t k = 0; k < N; ++k) {
      const double v = std::fabs(T.fb[k]) > f_max ? 0.0 : static_cast<double>(std::abs(buf[b * N + k])) / nrm[b];
      if (v > best) {
        best = v;
        ba = b;
        bb = k;
      }
    }
  return coherent(y, T, j0 + static_cast<int64_t>(ba), T.fb[bb], 1, true);
}

// python purity(S, y, T, j, f, v, nb)
double purity(const Spec& S, const cfvec& y, const Rate& T, int64_t j, double f, double v, double nb) {
  const size_t L = T.L;
  if (j < 0 || static_cast<size_t>(j) + L > y.size()) return 1.0;
  cdvec seg(L);
  double ss = 0;
  for (size_t k = 0; k < L; ++k) {
    seg[k] = cd(y[static_cast<size_t>(j) + k].real(), y[static_cast<size_t>(j) + k].imag());
    ss += std::norm(seg[k]);
  }
  const cdvec F = fft::fft(seg);
  double e = 0;
  for (size_t k = 0; k < L; ++k)
    if (std::fabs(T.fq[k] - f) <= S.bw_hz / 2) e += std::norm(F[k]);
  const double e_band = e / static_cast<double>(L), n_band = nb * static_cast<double>(L);
  if (e_band < S.purity_gate * n_band) return 1.0;
  return v * v * ss / static_cast<double>(L) / (e_band - n_band);
}

// python seq_coherence(y, T, j, f): |sum q_{k+1} q_k*| / sum |q_{k+1} q_k|, q_k = X_k T_k* on the occupied bins
double seq_coherence(const cfvec& y, const Rate& T, int64_t j, double f) {
  const size_t L = T.L;
  if (j < 0 || static_cast<size_t>(j) + L > y.size()) return 0.0;
  const double w = ((-2 * kPi) * f) / T.ofs;
  cdvec seg(L);
  for (size_t k = 0; k < L; ++k)
    seg[k] = cd(y[static_cast<size_t>(j) + k].real(), y[static_cast<size_t>(j) + k].imag()) * expj(w * static_cast<double>(k));
  const cdvec X = fft::fft(seg);
  cd sum(0, 0);
  double asum = 0;
  for (size_t i = 1; i < T.occ.size(); ++i) {
    const cd q1 = X[T.occ[i]] * T.tocc[i], q0 = X[T.occ[i - 1]] * T.tocc[i - 1];
    const cd d = q1 * std::conj(q0);
    sum += d;
    asum += std::abs(d);
  }
  return std::abs(sum) / (asum + 1e-30);
}

// python accepted(S, y, T, j, f, v, nb): purity >= purity_min, or (coh_min > 0) sequence coherence >= coh_min
bool accepted(const Spec& S, const cfvec& y, const Rate& T, int64_t j, double f, double v, double nb) {
  const double pu = purity(S, y, T, j, f, v, nb);
  if (pu >= S.purity_min || S.coh_min <= 0) return pu >= S.purity_min;
  return seq_coherence(y, T, j, f) >= S.coh_min;
}

// python _candidates(S, z, ofs): per frame-folded peak its frames' local dm peaks; per raw peak itself
std::vector<std::vector<int64_t>> candidates(const Spec& S, const dvec& z, double ofs) {
  const size_t n = z.size();
  dvec zm(n);
  for (size_t i = 0; i < n; ++i) {
    const size_t a = i >= 2 ? i - 2 : 0, b = std::min(n - 1, i + 2);
    double m = z[a];
    for (size_t k = a + 1; k <= b; ++k) m = std::max(m, z[k]);
    zm[i] = m;
  }
  const double tn = S.frame_s * ofs;
  const size_t m = static_cast<size_t>(std::ceil(tn));
  const int64_t K = trunc_i(py_floordiv(static_cast<double>(n), tn)) + 1;
  dvec acc(m, 0.0), cnt(m, 0.0);
  for (int64_t k = 0; k < K; ++k) {
    const int64_t a = py_round_int(static_cast<double>(k) * tn);
    for (size_t q = 0; q < m && static_cast<size_t>(a) + q < n; ++q) {
      acc[q] += zm[static_cast<size_t>(a) + q];
      cnt[q] += 1;
    }
  }
  dvec zf(m);
  for (size_t q = 0; q < m; ++q) zf[q] = acc[q] / std::sqrt(std::max(cnt[q], 1.0));
  std::vector<std::vector<int64_t>> out;
  for (int pass = 0; pass < 2; ++pass) {
    const bool fold = pass == 0;
    dvec zz = fold ? zf : z;
    const double thr = fold ? S.z_fold : S.z_raw;
    const int nmax = fold ? S.n_fold : S.n_raw;
    for (int it = 0; it < nmax; ++it) {
      const size_t i = static_cast<size_t>(std::max_element(zz.begin(), zz.end()) - zz.begin());
      if (zz[i] < thr) break;
      for (size_t q = i >= 200 ? i - 200 : 0; q < std::min(zz.size(), i + 200); ++q) zz[q] = -kInf;
      if (!fold) {
        out.push_back({static_cast<int64_t>(i)});
        continue;
      }
      std::vector<int64_t> ks;
      for (int64_t k = 0; k < K; ++k) {
        const int64_t q = py_round_int(static_cast<double>(i) + static_cast<double>(k) * tn);
        if (q < static_cast<int64_t>(n) - 2) {
          const int64_t a0 = std::max<int64_t>(0, q - 2);
          const int64_t e = std::min<int64_t>(static_cast<int64_t>(n), q + 3);
          ks.push_back(a0 + (std::max_element(z.begin() + a0, z.begin() + e) - (z.begin() + a0)));
        }
      }
      out.push_back(std::move(ks));
    }
  }
  return out;
}

// python burst_snr(S, y, ofs, f, starts, nb): band energy of each burst window (Parseval) over the band noise
double burst_snr(const Spec& S, const cfvec& y, double ofs, double f, const std::vector<int64_t>& starts, double nb) {
  const int64_t nbur = trunc_i(S.burst_s * ofs);
  const double w = ((-2 * kPi) * f) / ofs;
  double e = 0, cnt = 0;
  for (int64_t j : starts) {
    const int64_t a = std::max<int64_t>(0, j), b = std::min<int64_t>(static_cast<int64_t>(y.size()), j + nbur);
    if (b <= a) continue;
    const size_t m = static_cast<size_t>(b - a);
    cdvec seg(m);
    for (size_t q = 0; q < m; ++q)
      seg[q] = cd(y[static_cast<size_t>(a) + q].real(), y[static_cast<size_t>(a) + q].imag()) * expj(w * static_cast<double>(q));
    const cdvec F = fft::fft(seg);
    const dvec fq = fft::fftfreq(m, 1 / ofs);
    double s = 0;
    for (size_t q = 0; q < m; ++q)
      if (std::fabs(fq[q]) <= S.bw_hz / 2) s += std::norm(F[q]);
    e += s / static_cast<double>(m);
    cnt += static_cast<double>(m);
  }
  const double pb = e / std::max(cnt, 1.0);
  return 10 * std::log10(std::max(pb / std::max(nb, 1e-30) - 1, 1e-3));
}

struct Found {
  double c;
  int64_t j;
  double f, v;
  bool ok;
};

}  // namespace

const cfvec& tpl(const Spec& S) { return stored(S); }

double slice_rate(const Spec& S, size_t n, double fs) {
  const size_t M = fft::next_fast_len(static_cast<size_t>(py_round_int(static_cast<double>(n) * S.slice_rate / fs)));
  return static_cast<double>(M) * fs / static_cast<double>(n);
}

std::vector<double> centres(const Spec& S, double fs, double fc) {
  std::vector<double> out;
  if (fs < S.min_fs) return out;
  for (const auto& [b_lo, b_hi] : S.bands) {
    const double lo = std::max(fc - 0.45 * fs, b_lo), hi = std::min(fc + 0.45 * fs, b_hi);
    if (hi - lo < 2 * S.slice_edge + 0.2e6) continue;
    // np.arange(start, stop, step)
    const double start = lo - fc + S.slice_edge, stop = hi - fc - S.slice_edge + 1;
    const int64_t nc = static_cast<int64_t>(std::ceil((stop - start) / S.slice_step));
    const double delta = (start + S.slice_step) - start;
    for (int64_t i = 0; i < nc; ++i) out.push_back(start + static_cast<double>(i) * delta);
  }
  return out;
}

std::vector<Link> search(const Spec& S, const Slicer& sl, double fs, double fc, size_t n, double noise) {
  const std::vector<double> cs = centres(S, fs, fc);
  if (cs.empty()) return {};
  const double nb = noise * S.bw_hz / fs;
  const double rate = slice_rate(S, n, fs);
  // per slice (in parallel): the slice and its checked candidates, in python's order
  struct Slice {
    cfvec y;
    double ofs = 0;
    const Rate* T = nullptr;
    std::vector<Found> cands;
  };
  std::vector<Slice> SL(cs.size());
  parallel_for(cs.size(), [&](size_t s) {
    Slice& o = SL[s];
    o.y = sl(cs[s], S.slice_half, rate, &o.ofs);
    const Rate& T = tables(S, o.ofs);
    o.T = &T;
    if (o.y.size() < T.L + S.d + 8) return;
    const dvec z = dm_score(o.y, T);
    for (const auto& ks : candidates(S, z, o.ofs)) {
      std::vector<int64_t> ord = ks;   // sorted(ks, key=-z[q]) (stable), first 3
      std::stable_sort(ord.begin(), ord.end(), [&](int64_t a, int64_t b) { return z[static_cast<size_t>(a)] > z[static_cast<size_t>(b)]; });
      if (ord.size() > 3) ord.resize(3);
      Coh best;
      bool first = true;
      for (int64_t q : ord) {
        const Coh c = coherent_any(o.y, T, q, 4, S.slice_step / 2 + 0.5e6);
        if (first || c.v > best.v) best = c;
        first = false;
      }
      if (first) continue;
      const bool ok = best.v >= S.z_coh && accepted(S, o.y, T, best.j, best.f, best.v, nb);
      o.cands.push_back({cs[s], best.j, best.f, best.v, ok});
    }
  });
  std::vector<Found> found;
  for (const auto& o : SL)
    for (const auto& g : o.cands) {
      if (g.v < S.z_coh) continue;
      bool dup = false;
      for (const auto& h : found)
        if (std::llabs(g.j - h.j) < 200 && std::fabs((g.c + g.f) - (h.c + h.f)) < 1e6) dup = true;
      if (dup || !g.ok) continue;
      found.push_back(g);
    }
  std::stable_sort(found.begin(), found.end(), [](const Found& a, const Found& b) { return a.v > b.v; });
  std::vector<Link> links;
  for (const auto& g : found) {
    size_t si = 0;
    while (cs[si] != g.c) ++si;
    const cfvec& y = SL[si].y;
    const double ofs = SL[si].ofs;
    const Rate& T = *SL[si].T;
    const double tn = S.frame_s * ofs;
    bool same = false;
    for (const auto& lk : links) {
      const double ph = (static_cast<double>(g.j) / ofs - lk.bursts[0].t_s) / S.frame_s + 0.5;
      const double fr = ph - std::floor(ph) - 0.5;
      if (std::fabs((g.c + g.f) - lk.center_off) < 1e6 && std::fabs(fr) * S.frame_s < 0.5e-3) same = true;
    }
    if (same) continue;
    std::vector<std::pair<int64_t, double>> bursts{{g.j, g.v}};
    const int64_t k0 = -trunc_i(py_floordiv(static_cast<double>(g.j), tn)) - 1;
    const int64_t k1 = trunc_i(py_floordiv(static_cast<double>(static_cast<int64_t>(y.size()) - g.j), tn)) + 2;
    std::vector<int64_t> ks;
    for (int64_t k = k0; k < k1; ++k) {
      const int64_t jj = py_round_int(static_cast<double>(g.j) + static_cast<double>(k) * tn);
      if (k == 0 || jj < 0 || static_cast<size_t>(jj) + T.L > y.size()) continue;
      ks.push_back(jj);
    }
    std::vector<std::pair<int64_t, double>> tr(ks.size(), {0, -1.0});
    parallel_for(ks.size(), [&](size_t q) {
      const Coh c = coherent(y, T, ks[q], g.f, trunc_i(40e-6 * ofs), false);
      if (c.v >= S.z_track && accepted(S, y, T, c.j, g.f, c.v, nb)) tr[q] = {c.j, c.v};
    });
    for (const auto& t : tr)
      if (t.second >= 0) bursts.push_back(t);
    std::sort(bursts.begin(), bursts.end());
    Link lk;
    lk.center_off = g.c + g.f;
    lk.ofs = ofs;
    std::vector<int64_t> st;
    for (const auto& b : bursts) {
      lk.bursts.push_back({static_cast<double>(b.first) / ofs, b.second});
      st.push_back(b.first);
    }
    lk.z = g.v;
    lk.snr_db = burst_snr(S, y, ofs, g.f, st, nb);
    links.push_back(std::move(lk));
  }
  return links;
}

std::optional<double> frame_period(const Spec& S, const std::vector<double>& times) {
  if (times.size() < 2) return std::nullopt;
  dvec k(times.size());
  for (size_t i = 0; i < times.size(); ++i) k[i] = np::round((times[i] - times[0]) / S.frame_s, 0);
  dvec u = k;
  std::sort(u.begin(), u.end());
  if (std::unique(u.begin(), u.end()) - u.begin() < 2) return std::nullopt;
  double km = 0, tm = 0;
  for (size_t i = 0; i < k.size(); ++i) {
    km += k[i];
    tm += times[i];
  }
  km /= static_cast<double>(k.size());
  tm /= static_cast<double>(k.size());
  double sxy = 0, sxx = 0;
  for (size_t i = 0; i < k.size(); ++i) {
    sxy += (k[i] - km) * (times[i] - tm);
    sxx += (k[i] - km) * (k[i] - km);
  }
  return sxy / sxx;
}

}  // namespace si::rx::digital_vtx::preamble
