// tracking.demod_iq in C++ (defaults W=4, L=24, iters=2, guard_deg=45, image=True).
// Step by step as tracking._front_y / _track and the frontend.py functions they call; every array has the dtype
// numpy gives it (float32 for the CP metric's products and cumulative sum and for the FFT input; double/complex128
// from the per-symbol phase ramp on). Comments name the Python expression each block reproduces.
//
// Bit-exact with numpy except where numpy calls LAPACK/BLAS (lstsq in timing / tilt / image fit, the polyfit,
// the preamble correlation matmul and the pilot-grid weighted sum), whose summation order is not reproducible:
// those differ by ~1e-13 relative and only move Z by <= ~1e-10 (no decision changed on the 69 captures of
// 2026-12-09). Thresholded quantities (decisions, |angle| > 45 deg, |Z| < 2) use cheap compares away from the
// boundary and the exact numpy expression near it. HDZ_PROF=1 prints per-stage times to stderr.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <thread>
#include <vector>

#include "front.hpp"
#include "front_np.hpp"
#include "front_pilot_signs.hpp"
#include "pocketfft_hdronly.h"

namespace hdz {
using namespace detail;

struct FrontWorkspace::Impl {
  std::vector<cf> cs;                 // timing: float32 cumulative CP products
  std::vector<cd> X;                  // symbols (nsym x XW), compacted in place to U (nsym x NK), then V
  std::vector<cd> VT;                 // V carrier-major; reused as num in the tracking loop
  std::vector<char> pm, pmT, pil, wt, fit;
  std::vector<cd> Hp, Z, H, cN, cN2;
  std::vector<double> den, cD, cD2;
};
FrontWorkspace::FrontWorkspace() : impl(new Impl) {}
FrontWorkspace::~FrontWorkspace() = default;

namespace {

// rows / symbols / columns in parallel: every element is computed by the same expression whatever the split (no
// reduction crosses a split), so the result is bit-identical to the serial loop
void par_rows(long n, const std::function<void(long, long)>& f, long min_chunk = 16) {
  const long nt = std::min<long>(4, std::max<long>(1, n / min_chunk));
  if (nt <= 1) { f(0, n); return; }
  std::vector<std::thread> th;
  for (long t = 1; t < nt; t++) th.emplace_back([&, t] { f(n * t / nt, n * (t + 1) / nt); });
  f(0, n / nt);
  for (auto& x : th) x.join();
}

constexpr int N = 1024, CP = 32, T = N + CP, HALF = 444, NK = 889, WIN_BACK = 8;
constexpr double FS = 27e6;
constexpr int XC0 = N / 2 - HALF - 12;     // first FFT bin kept (integer offsets up to +-12)
constexpr int XW = 2 * (HALF + 12) + 1;    // bins kept
const int CONTINUAL[26] = {-444, -400, -360, -312, -280, -240, -224, -211, -200, -168, -136, -96, -56,
                           0,    56,   104,  128,  160,  184,  216,  264,  280,  312,  364,  404, 444};
const int CONT[25] = {-444, -400, -360, -312, -280, -240, -224, -200, -168, -136, -96, -56, 0,
                      56,   104,  128,  160,  184,  216,  264,  280,  312,  364,  404,  444};
const int SCAT_MOD[4] = {4, 28, 20, 12};
const int EMPTY[11] = {-8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3};
const double LV[4] = {-0.717, -0.330, 0.333, 0.725};
constexpr double RAD45 = 0.7853981633974483;   // np.radians(45.0)

inline int pymod(int a, int m) { const int r = a % m; return r < 0 ? r + m : r; }
inline double sq(double x) { return x * x; }

// least squares min ||A x - y|| (A m x k row-major, k <= 4) by Householder QR.
void lstsq_qr(std::vector<double> A, std::vector<double> y, int m, int k, double* x) {
  for (int c = 0; c < k; c++) {
    double nrm = 0;
    for (int i = c; i < m; i++) nrm += A[i * k + c] * A[i * k + c];
    nrm = std::sqrt(nrm);
    if (nrm == 0) continue;
    const double alpha = A[c * k + c] > 0 ? -nrm : nrm;
    std::vector<double> v(m - c);
    for (int i = c; i < m; i++) v[i - c] = A[i * k + c];
    v[0] -= alpha;
    double vn = 0;
    for (double t : v) vn += t * t;
    if (vn == 0) continue;
    for (int cc = c; cc < k; cc++) {
      double s = 0;
      for (int i = c; i < m; i++) s += v[i - c] * A[i * k + cc];
      s = 2 * s / vn;
      for (int i = c; i < m; i++) A[i * k + cc] -= s * v[i - c];
    }
    double s = 0;
    for (int i = c; i < m; i++) s += v[i - c] * y[i];
    s = 2 * s / vn;
    for (int i = c; i < m; i++) y[i] -= s * v[i - c];
  }
  for (int c = k - 1; c >= 0; c--) {
    double s = y[c];
    for (int cc = c + 1; cc < k; cc++) s -= A[c * k + cc] * x[cc];
    x[c] = A[c * k + c] != 0 ? s / A[c * k + c] : 0.0;
  }
}

// ---- frontend.timing ---------------------------------------------------------------------------------------
struct Timing { double t0 = 0, period = 0, fcfo = 0; bool ok = false; };

Timing timing(const cf* y, size_t n, std::vector<cf>& cs, int chunk = 32) {
  Timing R;
  if (n <= (size_t)(N + CP + 2 * T)) return R;
  // c = y[N:] * conj(y[:-N])  (complex64; conj temp elided -> conj(y[:-N]) * y[N:]); cs = [0, cumsum(c)] float32
  const size_t nc = n - N;
  const bool swap = nc * sizeof(cf) >= kElideBytes;
  cs.resize(nc + 1);
  cs[0] = cf(0.f, 0.f);
  float sr = 0.f, si = 0.f;
  for (size_t t = 0; t < nc; t++) {
    const cf a = y[t + N], b(y[t].real(), -y[t].imag());
    const cf p = swap ? cmul(b, a) : cmul(a, b);
    sr = sr + p.real();
    si = si + p.imag();
    cs[t + 1] = cf(sr, si);
  }
  // m[t] = cs[t+CP] - cs[t] in complex128
  const size_t Lm = nc + 1 - CP;
  auto m = [&](size_t t) -> cd {
    return {(double)cs[t + CP].real() - (double)cs[t].real(), (double)cs[t + CP].imag() - (double)cs[t].imag()};
  };
  const long nsym = (long)(Lm / T) - 1;
  if (nsym < 1) return R;                    // numpy: reshape fails (nsym < 0) or nothing to fold
  std::vector<double> fr(T, 0.0), fi(T, 0.0);
  for (long r = 0; r < nsym; r++)
    for (int p = 0; p < T; p++) {
      const cd v = m((size_t)r * T + p);
      fr[p] = fr[p] + v.real();
      fi[p] = fi[p] + v.imag();
    }
  int p0 = 0;
  double best = -1;
  for (int p = 0; p < T; p++) {
    const double a = npabs(cd(fr[p], fi[p]));
    if (a > best) { best = a; p0 = p; }
  }
  std::vector<double> nn, pp, ww;
  std::vector<cd> cfo;
  std::vector<double> sgr(T), sgi(T), a(T);
  for (long c0 = 0; c0 < nsym - chunk; c0 += chunk) {
    std::fill(sgr.begin(), sgr.end(), 0.0);
    std::fill(sgi.begin(), sgi.end(), 0.0);
    for (long r = c0; r < c0 + chunk; r++)
      for (int p = 0; p < T; p++) {
        const cd v = m((size_t)r * T + p);
        sgr[p] = sgr[p] + v.real();
        sgi[p] = sgi[p] + v.imag();
      }
    int p = 0;
    double bm = -1;
    for (int q = 0; q < T; q++) {
      a[q] = npabs(cd(sgr[q], sgi[q]));
      if (a[q] > bm) { bm = a[q]; p = q; }
    }
    const int rel = pymod(p - p0 + T / 2, T) - T / 2;
    if (std::abs(rel) > 40) continue;
    const double l = a[pymod(p - 1, T)], r = a[pymod(p + 1, T)];
    const double d = 0.5 * (l - r) / ((l - 2 * a[p]) + r);
    nn.push_back((double)c0 + (chunk - 1) / 2.0);
    pp.push_back((double)(p0 + rel) + d);
    ww.push_back(a[p]);
    cfo.push_back(cd(sgr[p], sgi[p]));
  }
  const int K = (int)nn.size();
  double sol[2] = {0.0, 0.0};                // numpy lstsq: no rows -> zeros; one row -> minimum-norm solution
  if (K == 1) {
    const double a0 = 1.0 * ww[0], a1 = nn[0] * ww[0], b = pp[0] * ww[0];
    const double s = b / (a0 * a0 + a1 * a1);
    sol[0] = a0 * s;
    sol[1] = a1 * s;
  } else if (K >= 2) {
    std::vector<double> A(2 * K), yv(K);
    for (int i = 0; i < K; i++) {
      A[2 * i] = 1.0 * ww[i];
      A[2 * i + 1] = nn[i] * ww[i];
      yv[i] = pp[i] * ww[i];
    }
    lstsq_qr(A, yv, K, 2, sol);
  }
  const cd sc = K ? pw_csum([&](long i) { return cfo[i]; }, K) : cd(0.0, 0.0);
  R.t0 = sol[0];
  R.period = (double)T + sol[1];
  R.fcfo = ((npangle(sc) / 6.283185307179586) * FS) / N;
  R.ok = true;
  return R;
}

// ---- frontend.symbols (only bins XC0 .. XC0+XW-1 kept) -----------------------------------------------------
void symbols(const cf* yin, size_t n, double t0, double period, double fcfo, int& nsym, std::vector<cd>& X) {
  // y = y * exp(-2j*pi*fcfo/FS*arange).astype(complex64)  (y is referenced by the caller -> elided tmp * y);
  // the windows do not overlap, so each window is mixed when it is read
  const double c = (-6.283185307179586 * fcfo) / FS;
  const bool swap = n * sizeof(cf) >= kElideBytes;
  const Ramp ramp(c, 0, (long)n);
  const long cap = (long)(((double)n - std::min(t0, 0.0)) / period) + 2;
  if ((long)X.size() < cap * XW) X.resize((size_t)(cap * XW));
  std::vector<std::pair<long, double>> win;        // (window start, fractional time) per symbol
  for (long k = 0;; k++) {
    const double t = t0 + (double)k * period;
    if (t < 0) continue;
    const double ft = std::floor(t);
    const long s = (long)ft + CP - WIN_BACK;
    if (s + N > (long)n) break;
    win.emplace_back(s, t - ft);
  }
  nsym = (int)win.size();
  if ((long)X.size() < (long)nsym * XW) X.resize((size_t)nsym * XW);
  par_rows(nsym, [&](long r0, long r1) {
  pocketfft::detail::pocketfft_c<double> plan(N);
  std::vector<cd> buf(N), ew(N);
  for (long sym = r0; sym < r1; sym++) {
    const long s = win[(size_t)sym].first;
    const double frac = win[(size_t)sym].second;
    ramp.fill_fl(s, N, ew.data());
    for (int i = 0; i < N; i++) {
      const cf ef((float)ew[i].real(), (float)ew[i].imag());
      const cf v = swap ? cmul(ef, yin[s + i]) : cmul(yin[s + i], ef);
      buf[i] = cd(v.real(), v.imag());
    }
    plan.exec((pocketfft::detail::cmplx<double>*)buf.data(), 1.0, true);   // numpy: double FFT -> complex64
    cd* row = X.data() + (size_t)sym * XW;
    const double wf = (double)WIN_BACK + frac;
    // exp(2j*pi*k*(WIN_BACK+frac)/N): theta_k = fl(fl(2*pi*k) * wf) / N; e^{i a k} from a table, corrected by
    // theta_k - a*k
    const double ak = (6.283185307179586 * wf) * (1.0 / N);
    const Ramp tw(ak, XC0 - N / 2, XW);
    for (int b = 0; b < XW; b++) {
      const int i = XC0 + b;                       // shifted index; k = i - N/2; unshifted bin (i + N/2) % N
      const cd v = buf[(i + N / 2) % N];
      const cd Xf((double)(float)v.real(), (double)(float)v.imag());
      const double kk = (double)(i - N / 2);
      const double th = ((6.283185307179586 * kk) * wf) * (1.0 / N);
      const double d = -std::fma(ak, kk, -th);
      row[b] = cmul(Xf, Ramp::corr(tw.base(i - N / 2), d));
    }
  }
  }, 8);
}

// ---- frontend.integer_offset -------------------------------------------------------------------------------
int integer_offset(const std::vector<cd>& X, int nsym, int search = 12) {
  // per column (it only depends on the column): |sum_r P[r] conj(P[r-1])| / sum_r |P[r]| |P[r-1]|, summed
  // sequentially over r as numpy's axis-0 sums; rows outer so the reads are contiguous
  const bool swap = (size_t)(nsym - 1) * 26 * sizeof(cd) >= kElideBytes;
  std::vector<double> nr(XW, 0.0), ni(XW, 0.0), den(XW, 0.0), ab0(XW), ab1(XW);
  for (int b = 0; b < XW; b++) ab0[b] = npabs(X[b]);
  for (int r = 1; r < nsym; r++) {
    const cd* xa = &X[(size_t)r * XW];
    const cd* xb = &X[(size_t)(r - 1) * XW];
    for (int b = 0; b < XW; b++) {
      const cd p = swap ? cmul(conj(xb[b]), xa[b]) : cmul(xa[b], conj(xb[b]));
      nr[b] = nr[b] + p.real();
      ni[b] = ni[b] + p.imag();
      ab1[b] = npabs(xa[b]);
      den[b] = den[b] + ab1[b] * ab0[b];
    }
    std::swap(ab0, ab1);
  }
  double best = -1;
  int bi = 0;
  double c[26];
  for (int i = -search; i <= search; i++) {
    for (int q = 0; q < 26; q++) {
      const int col = CONTINUAL[q] + i + N / 2 - XC0;
      c[q] = npabs(cd(nr[col], ni[col])) / den[col];
    }
    const double mean = pw_sum([&](long q) { return c[q]; }, 26) / 26;
    if (mean > best) { best = mean; bi = i; }
  }
  return bi;
}

// ---- frontend.common_phase (continual pilots incl. -211) ---------------------------------------------------
std::vector<double> common_phase(const std::vector<cd>& U, int nsym, int it = 2) {
  std::vector<double> ph(nsym, 0.0);
  cd ref[26];
  const double inv = 1.0 / nsym;
  for (int k = 0; k < it; k++) {
    std::vector<cd> e(nsym);
    for (int r = 0; r < nsym; r++) e[r] = cd(std::cos(-ph[r]), std::sin(-ph[r]));
    double sr[26] = {0}, si[26] = {0};
    for (int r = 0; r < nsym; r++) {
      const cd* u = &U[(size_t)r * NK + HALF];
      for (int q = 0; q < 26; q++) {
        const cd p = cmul(u[CONTINUAL[q]], e[r]);
        sr[q] = sr[q] + p.real();
        si[q] = si[q] + p.imag();
      }
    }
    for (int q = 0; q < 26; q++) ref[q] = cd(sr[q] * inv, si[q] * inv);
    for (int r = 0; r < nsym; r++) {
      const cd s = pw_csum([&](long q) { return cmul(U[(size_t)r * NK + CONTINUAL[q] + HALF], conj(ref[q])); }, 26);
      ph[r] = npangle(s);
    }
  }
  return ph;
}

// ---- frontend.scattered_phase ------------------------------------------------------------------------------
int scattered_phase(const std::vector<cd>& U, int nsym, const std::vector<char>& rows) {
  double best = -1;
  int bp = 0;
  std::vector<int> ks[4];
  for (int ph = 0; ph < 4; ph++)
    for (int j = 0; j < NK; j++)
      if (pymod(j - HALF, 32) == SCAT_MOD[ph]) ks[ph].push_back(j);
  for (int p0 = 0; p0 < 4; p0++) {
    double tot = 0;
    for (int ph = 0; ph < 4; ph++) {
      const int nc = (int)ks[ph].size();
      std::vector<double> sr(nc, 0.0), si(nc, 0.0), sa(nc, 0.0), rat(nc);
      for (int n = 0; n < nsym; n++) {
        if (!(((n + p0) % 4 == ph) && rows[n])) continue;
        for (int c = 0; c < nc; c++) {
          const cd v = U[(size_t)n * NK + ks[ph][c]];
          sr[c] = sr[c] + v.real();
          si[c] = si[c] + v.imag();
          sa[c] = sa[c] + npabs(v);
        }
      }
      for (int c = 0; c < nc; c++) rat[c] = npabs(cd(sr[c], si[c])) / sa[c];
      tot = tot + pw_sum([&](long c) { return rat[c]; }, nc) / nc;
    }
    if (tot > best) { best = tot; bp = p0; }
  }
  return bp;
}

struct Front {
  explicit Front(FrontWorkspace::Impl& w) : V(w.X), VT(w.VT), pm(w.pm), pmT(w.pmT) {}
  int nsym = 0;
  std::vector<cd>& V;         // nsym x NK (first nsym*NK elements)
  std::vector<cd>& VT;        // NK x nsym (carrier-major copy of V)
  std::vector<char>& pm;      // pilot mask (data rows only), nsym x NK
  std::vector<char>& pmT;     // NK x nsym
  std::vector<char> pre;      // preamble rows
  std::vector<int> starts;
  int p0 = 0;
  bool ok = false;
};

// ---- tracking._front_y -------------------------------------------------------------------------------------
void front_y(const cf* y, size_t n, FrontWorkspace::Impl& w, Front& F) {
  Prof prof;
  const Timing tm = timing(y, n, w.cs);
  prof.lap("timing");
  if (!tm.ok) return;
  int nsym = 0;
  symbols(y, n, tm.t0, tm.period, tm.fcfo, nsym, w.X);
  prof.lap("symbols");
  if (nsym < 16) return;
  const int io = integer_offset(w.X, nsym);
  prof.lap("integer_offset");
  const size_t NC = (size_t)nsym * NK;
  // U = X[:, KS + io + N/2]: compact the rows in place (destination never passes the unread source)
  std::vector<cd>& U = w.X;
  for (int r = 0; r < nsym; r++)
    std::memmove(&U[(size_t)r * NK], &U[(size_t)r * XW + io + N / 2 - XC0 - HALF], NK * sizeof(cd));

  // U0 = U * exp(-1j*common_phase(U))[:, None]; nc between consecutive symbols
  {
    const std::vector<double> cp = common_phase(U, nsym);
    const bool swap = (size_t)(nsym - 1) * NK * sizeof(cd) >= kElideBytes;
    std::vector<cd> rowa(NK), rowb(NK), prod(NK);       // U0 rows r+1 (a) and r (b), computed on the fly
    std::vector<double> ab(NK);
    std::vector<char> sim(nsym - 1);
    auto u0row = [&](int r, cd* o) {
      const cd e(std::cos(-cp[r]), std::sin(-cp[r]));
      for (int j = 0; j < NK; j++) o[j] = cmul(U[(size_t)r * NK + j], e);
    };
    auto pwr = [&](const cd* a) {
      for (int j = 0; j < NK; j++) ab[j] = sq(npabs(a[j]));
      return pw_sum([&](long j) { return ab[j]; }, NK);
    };
    u0row(0, rowb.data());
    double pb = pwr(rowb.data());
    for (int r = 0; r + 1 < nsym; r++) {
      u0row(r + 1, rowa.data());
      const double pa = pwr(rowa.data());
      const cd* a = rowa.data();
      const cd* b = rowb.data();
      if (swap) for (int j = 0; j < NK; j++) prod[j] = cmul(conj(b[j]), a[j]);
      else for (int j = 0; j < NK; j++) prod[j] = cmul(a[j], conj(b[j]));
      const cd s = pw_csum([&](long j) { return prod[j]; }, NK);
      const double ncv = npabs(s) / std::sqrt(pa * pb);
      sim[r] = ncv > 0.3;
      std::swap(rowa, rowb);
      pb = pa;
    }
    int k = 0;
    const int ls = nsym - 1;
    while (k < ls) {
      if (sim[k]) {
        int m = k;
        while (m < ls && sim[m]) m++;
        if (m - k >= 10) F.starts.push_back(k);
        k = m;
      } else {
        k++;
      }
    }
  }
  prof.lap("preamble nc");
  F.pre.assign(nsym, 0);
  for (int s : F.starts)
    for (int r = std::max(0, s - 4); r < std::min(nsym, s + 18); r++) F.pre[r] = 1;
  int npre = 0;
  for (int r = 0; r < nsym; r++) npre += F.pre[r];
  const int nq = nsym - npre;
  if (nq < 8) return;

  // residual tilt across carriers, twice
  for (int pass = 0; pass < 2; pass++) {
    const std::vector<double> cp = common_phase(U, nsym);
    std::vector<cd> P((size_t)nsym * 25);
    for (int r = 0; r < nsym; r++) {
      const cd e(std::cos(-cp[r]), std::sin(-cp[r]));
      for (int q = 0; q < 25; q++) P[(size_t)r * 25 + q] = cmul(U[(size_t)r * NK + CONT[q] + HALF], e);
    }
    cd ref[25];
    double w[25];
    {
      double sr[25] = {0}, si[25] = {0};
      for (int r = 0; r < nsym; r++)
        if (!F.pre[r])
          for (int q = 0; q < 25; q++) {
            sr[q] = sr[q] + P[(size_t)r * 25 + q].real();
            si[q] = si[q] + P[(size_t)r * 25 + q].imag();
          }
      const double inv = 1.0 / nq;
      for (int q = 0; q < 25; q++) {
        ref[q] = cd(sr[q] * inv, si[q] * inv);
        w[q] = npabs(ref[q]);
      }
    }
    // b[k] = lstsq([w, CONT*w], ph[k]*w)[0][1]: the weighted slope (weights w^2), closed form, centred
    double W2 = 0, xm = 0;
    for (int q = 0; q < 25; q++) { W2 += w[q] * w[q]; xm += w[q] * w[q] * CONT[q]; }
    xm /= W2;
    double cw[25], sxx = 0;
    for (int q = 0; q < 25; q++) {
      const double dx = CONT[q] - xm;
      cw[q] = w[q] * w[q] * dx;
      sxx += cw[q] * dx;
    }
    std::vector<double> bsl(nsym);
    for (int r = 0; r < nsym; r++) {
      double sxy = 0;
      for (int q = 0; q < 25; q++) sxy += cw[q] * npangle(cmul(P[(size_t)r * 25 + q], conj(ref[q])));
      bsl[r] = sxy / sxx;
    }
    // c1, c0 = np.polyfit(n[q], b[q], 1)  (columns scaled to unit norm, as numpy)
    std::vector<double> xs, ys;
    for (int r = 0; r < nsym; r++)
      if (!F.pre[r]) { xs.push_back((double)r); ys.push_back(bsl[r]); }
    const int m = (int)xs.size();
    double s0 = 0, s1 = 0;
    for (int i = 0; i < m; i++) { s0 += xs[i] * xs[i]; s1 += 1.0; }
    s0 = std::sqrt(s0); s1 = std::sqrt(s1);
    std::vector<double> L2(2 * m);
    for (int i = 0; i < m; i++) { L2[2 * i] = xs[i] / s0; L2[2 * i + 1] = 1.0 / s1; }
    double cc[2];
    lstsq_qr(L2, ys, m, 2, cc);
    const double c1 = cc[0] / s0, c0 = cc[1] / s1;
    // U = U * exp(-1j*outer(c0 + c1*n, KS))  (exp temp elided -> exp * U); -fl(v*k) = fl(-v*k)
    const bool swap = NC * sizeof(cd) >= kElideBytes;
    for (int r = 0; r < nsym; r++) {
      const double v = c0 + c1 * (double)r;
      const Ramp ramp(-v, -HALF, NK);
      cd* u = &U[(size_t)r * NK];
      for (int j = 0; j < NK; j++) {
        const cd e = ramp.fl(j - HALF);
        u[j] = swap ? cmul(e, u[j]) : cmul(u[j], e);
      }
    }
  }
  prof.lap("tilt");
  // ---- frontend.pilot_channel (only its V, pilot mask and p0 are used) ----
  {
    const std::vector<double> cp = common_phase(U, nsym);
    for (int r = 0; r < nsym; r++) {
      const cd e(std::cos(-cp[r]), std::sin(-cp[r]));
      for (int j = 0; j < NK; j++) U[(size_t)r * NK + j] = cmul(U[(size_t)r * NK + j], e);
    }
  }
  std::vector<char> rows(nsym);
  for (int r = 0; r < nsym; r++) rows[r] = !F.pre[r];
  const int p0 = scattered_phase(U, nsym, rows);
  F.pm.assign(NC, 0);
  for (int r = 0; r < nsym; r++) {
    if (!rows[r]) continue;
    char* pr = &F.pm[(size_t)r * NK];
    for (int q = 0; q < 25; q++) pr[CONT[q] + HALF] = 1;
    const int sm = SCAT_MOD[(r + p0) % 4];
    for (int j = 0; j < NK; j++)
      if (pymod(j - HALF, 32) == sm) pr[j] = 1;
  }
  std::vector<int> pj;
  std::vector<std::vector<int>> prow(NK);
  std::vector<std::vector<int>> pcols(nsym);
  for (int r = 0; r < nsym; r++)
    for (int j = 0; j < NK; j++)
      if (F.pm[(size_t)r * NK + j]) { pcols[r].push_back(j); prow[j].push_back(r); }
  for (int j = 0; j < NK; j++)
    if (!prow[j].empty()) pj.push_back(j);
  std::vector<cd> cpe(nsym, cd(1.0, 0.0));
  std::vector<cd> refc(NK, cd(0.0, 0.0));
  for (int it = 0; it < 2; it++) {
    for (int j : pj) {
      const std::vector<int>& rr = prow[j];
      const cd s = pw_csum([&](long i) { return cdiv(U[(size_t)rr[i] * NK + j], cpe[rr[i]]); }, (long)rr.size());
      refc[j] = cdivr(s, (double)rr.size());
    }
    for (int r = 0; r < nsym; r++) {
      if (!rows[r]) continue;
      const std::vector<int>& jj = pcols[r];
      const cd num = pw_csum([&](long i) { return cmul(U[(size_t)r * NK + jj[i]], conj(refc[jj[i]])); }, (long)jj.size());
      const double den = pw_sum([&](long i) { return sq(npabs(refc[jj[i]])); }, (long)jj.size());
      cpe[r] = cdivr(num, den);
    }
  }
  // V = U / cpe[:, None] (in place: V is U's storage), plus carrier-major copies of V and pm (tiled transpose)
  if (F.VT.size() < NC) F.VT.resize(NC);
  if (F.pmT.size() < NC) F.pmT.resize(NC);
  for (int r = 0; r < nsym; r++) {
    const DivBy div(cpe[r]);
    cd* u = &U[(size_t)r * NK];
    for (int j = 0; j < NK; j++) u[j] = div(u[j]);
  }
  constexpr int TR = 16, TJ = 64;
  for (int r0 = 0; r0 < nsym; r0 += TR)
    for (int j0 = 0; j0 < NK; j0 += TJ) {
      const int r1 = std::min(nsym, r0 + TR), j1 = std::min(NK, j0 + TJ);
      for (int j = j0; j < j1; j++)
        for (int r = r0; r < r1; r++) {
          F.VT[(size_t)j * nsym + r] = U[(size_t)r * NK + j];
          F.pmT[(size_t)j * nsym + r] = F.pm[(size_t)r * NK + j];
        }
    }
  prof.lap("pilot_channel");
  F.nsym = nsym;
  F.p0 = p0;
  F.ok = true;
}

// ---- helpers for the tracking stage --------------------------------------------------------------------------
// decision index (argmin |x - LV|, first minimum); thresholds away from the midpoints, exact compare near them
__attribute__((noinline, cold)) int dec1_exact(double x) {
  double best = std::fabs(x - LV[0]);
  int bi = 0;
  for (int k = 1; k < 4; k++) {
    const double d = std::fabs(x - LV[k]);
    if (d < best) { best = d; bi = k; }
  }
  return bi;
}
inline int dec1i(double x) {
  constexpr double m0 = -0.5235, m1 = 0.0015, m2 = 0.529, eps = 1e-9;
  const int lo = (x > m0 - eps) + (x > m1 - eps) + (x > m2 - eps);
  const int hi = (x > m0 + eps) + (x > m1 + eps) + (x > m2 + eps);
  if (__builtin_expect(lo == hi, 1)) return lo;
  return dec1_exact(x);
}
__attribute__((noinline, cold)) bool angle_gt45_exact(cd z) {
  return std::fabs(std::atan2(z.imag(), z.real())) > RAD45;
}
// |angle(z)| > radians(45): exact atan2 only near the boundary
inline bool angle_gt45(cd z) {
  const double x = z.real(), y = std::fabs(z.imag());
  if (__builtin_expect(x > 0, 1)) {
    if (y < x * (1 - 1e-12)) return false;
    if (y > x * (1 + 1e-12)) return true;
  }
  return angle_gt45_exact(z);
}
// np.abs(z) < 2 without the square root unless close
inline bool abs_lt2(cd z) {
  const double p = z.real() * z.real() + z.imag() * z.imag();
  if (p < 4 * (1 - 1e-12)) return true;
  if (p > 4 * (1 + 1e-12)) return false;
  return npabs(z) < 2;
}
struct DecTab {
  double na2[4][4];      // np.abs(LV[i] + 1j*LV[q]) ** 2
  DecTab() {
    for (int i = 0; i < 4; i++)
      for (int q = 0; q < 4; q++) na2[i][q] = sq(npabs(cd(LV[i], LV[q])));
  }
};
// ---- tracking._static ----------------------------------------------------------------------------------------
std::vector<cd> static_channel(const Front& F, const std::vector<int>& pj2) {
  const int nsym = F.nsym;
  std::vector<double> hr(pj2.size()), hi(pj2.size());
  std::vector<cd> buf(nsym);
  for (size_t a = 0; a < pj2.size(); a++) {
    const int j = pj2[a];
    const cd* v = &F.VT[(size_t)j * nsym];
    const char* pm = &F.pmT[(size_t)j * nsym];
    int c = 0;
    for (int r = 0; r < nsym; r++)
      if (pm[r]) buf[c++] = v[r];
    const cd s = pw_csum([&](long i) { return buf[i]; }, c);
    const cd hp = cmul(cdivr(s, (double)c), cd((double)kPilotSigns[j], 0.0));
    hr[a] = hp.real();
    hi[a] = hp.imag();
  }
  std::vector<double> ir(NK), ii(NK);
  interp_int(NK, pj2.data(), hr.data(), (int)pj2.size(), ir.data());
  interp_int(NK, pj2.data(), hi.data(), (int)pj2.size(), ii.data());
  std::vector<cd> h(NK);
  for (int j = 0; j < NK; j++) h[j] = cd(ir[j], ii[j]);
  static const DecTab dt;
  std::vector<cd> P(nsym);
  std::vector<double> D(nsym);
  for (int pass = 0; pass < 2; pass++) {
    for (int j = 0; j < NK; j++) {
      const cd* v = &F.VT[(size_t)j * nsym];
      const char* pm = &F.pmT[(size_t)j * nsym];
      int c = 0;
      for (int r = 0; r < nsym; r++)
        if (!pm[r] && !F.pre[r]) buf[c++] = v[r];
      if (c <= 100) continue;
      const DivBy div(h[j]);
      for (int i = 0; i < c; i++) {
        const cd z = div(buf[i]);
        const int I = dec1i(z.real()), Q = dec1i(z.imag());
        P[i] = cmul(buf[i], cd(LV[I], -LV[Q]));
        D[i] = dt.na2[I][Q];
      }
      const cd num = pw_csum([&](long i) { return P[i]; }, c);
      const double den = pw_sum([&](long i) { return D[i]; }, c);
      h[j] = cdivr(num, den);
    }
  }
  return h;
}

// ---- tracking._data_rows ---------------------------------------------------------------------------------------
// The correlation with the preamble rows goes through BLAS in numpy (summation order unknown); it is only
// compared with 0.3, so it is summed here in any order (vectorised).
std::vector<char> data_rows(const Front& F, const std::vector<cd>& h0, double thr = 0.3) {
  const int nsym = F.nsym;
  std::vector<char> keep(nsym);
  for (int r = 0; r < nsym; r++) keep[r] = !F.pre[r];
  for (int r = 0; r < std::min(4, nsym); r++) keep[r] = 0;
  for (int r = std::max(0, nsym - 4); r < nsym; r++) keep[r] = 0;
  std::vector<int> prer;
  for (int r = 0; r < nsym; r++)
    if (F.pre[r]) prer.push_back(r);
  if (prer.empty()) return keep;
  std::vector<DivBy> div;
  div.reserve(NK);
  for (int j = 0; j < NK; j++) div.emplace_back(h0[j]);
  // Zn = Z / norm(Z, axis=1), Z = V / h0, norm = sqrt(sum((conj(Z) * Z).real))
  std::vector<cd> z(NK);
  auto zrow = [&](int r, double* re, double* im) {
    const cd* v = &F.V[(size_t)r * NK];
    for (int j = 0; j < NK; j++) z[j] = div[j](v[j]);
    const double nr2 = pw_sum([&](long j) { return std::fma(z[j].real(), z[j].real(), z[j].imag() * z[j].imag()); }, NK);
    const double s = 1.0 / std::sqrt(nr2);
    for (int j = 0; j < NK; j++) { re[j] = z[j].real() * s; im[j] = z[j].imag() * s; }
  };
  const int np_ = (int)prer.size();
  std::vector<double> Pr((size_t)np_ * NK), Pi((size_t)np_ * NK);
  for (int p = 0; p < np_; p++) zrow(prer[p], &Pr[(size_t)p * NK], &Pi[(size_t)p * NK]);
  // rows to test, two at a time against two preamble rows at a time (register blocking), in float32; a
  // correlation within 1e-3 of the threshold is recomputed in double
  std::vector<int> cand;
  for (int r = 0; r < nsym; r++)
    if (keep[r]) cand.push_back(r);
  const double thr2 = thr * thr;
  std::vector<float> Fr((size_t)np_ * NK), Fi((size_t)np_ * NK);
  for (size_t i = 0; i < Fr.size(); i++) { Fr[i] = (float)Pr[i]; Fi[i] = (float)Pi[i]; }
  std::vector<double> Zr(2 * NK), Zi(2 * NK);
  std::vector<float> zf(4 * NK);
  float* ar = &zf[0];
  float* ai = &zf[NK];
  float* br = &zf[2 * NK];
  float* bi = &zf[3 * NK];
  auto exact = [&](const double* zr, const double* zi, int p) {
    double sr = 0, si = 0;
    for (int j = 0; j < NK; j++) {
      sr += zr[j] * Pr[(size_t)p * NK + j] + zi[j] * Pi[(size_t)p * NK + j];
      si += zi[j] * Pr[(size_t)p * NK + j] - zr[j] * Pi[(size_t)p * NK + j];
    }
    return sr * sr + si * si >= thr2;
  };
  auto test = [&](float re, float im, const double* zr, const double* zi, int p) {
    const double c2 = (double)re * re + (double)im * im;
    if (c2 < thr2 * (1 - 1e-3)) return false;
    if (c2 > thr2 * (1 + 1e-3)) return true;
    return exact(zr, zi, p);
  };
  const int npp = np_ & ~1;
  for (size_t c = 0; c < cand.size(); c += 2) {
    const int nr = (c + 1 < cand.size()) ? 2 : 1;
    zrow(cand[c], &Zr[0], &Zi[0]);
    if (nr == 2) zrow(cand[c + 1], &Zr[NK], &Zi[NK]);
    else { std::copy(Zr.begin(), Zr.begin() + NK, Zr.begin() + NK); std::copy(Zi.begin(), Zi.begin() + NK, Zi.begin() + NK); }
    for (int j = 0; j < NK; j++) {
      ar[j] = (float)Zr[j]; ai[j] = (float)Zi[j]; br[j] = (float)Zr[NK + j]; bi[j] = (float)Zi[NK + j];
    }
    bool hitA = false, hitB = false;
    auto dot2 = [&](int p, int q) {
      const float *pr = &Fr[(size_t)p * NK], *pi = &Fi[(size_t)p * NK];
      const float *qr = &Fr[(size_t)q * NK], *qi = &Fi[(size_t)q * NK];
      float s[8] = {0, 0, 0, 0, 0, 0, 0, 0};
      for (int j = 0; j < NK; j++) {
#pragma clang fp reassociate(on) contract(fast)
        s[0] += ar[j] * pr[j] + ai[j] * pi[j];
        s[1] += ai[j] * pr[j] - ar[j] * pi[j];
        s[2] += br[j] * pr[j] + bi[j] * pi[j];
        s[3] += bi[j] * pr[j] - br[j] * pi[j];
        s[4] += ar[j] * qr[j] + ai[j] * qi[j];
        s[5] += ai[j] * qr[j] - ar[j] * qi[j];
        s[6] += br[j] * qr[j] + bi[j] * qi[j];
        s[7] += bi[j] * qr[j] - br[j] * qi[j];
      }
      hitA = hitA || test(s[0], s[1], &Zr[0], &Zi[0], p) || test(s[4], s[5], &Zr[0], &Zi[0], q);
      hitB = hitB || test(s[2], s[3], &Zr[NK], &Zi[NK], p) || test(s[6], s[7], &Zr[NK], &Zi[NK], q);
    };
    for (int p = 0; p < npp && !(hitA && hitB); p += 2) dot2(p, p + 1);
    if (npp < np_) dot2(npp, npp);
    if (hitA) keep[cand[c]] = 0;
    if (nr == 2 && hitB) keep[cand[c + 1]] = 0;
  }
  return keep;
}

// numpy pairwise-sum leaves of a length-n vector: (offset, length) of each block summed directly
void pw_leaves(long off, long n, std::vector<std::pair<long, long>>& out) {
  if (n <= 128) { out.push_back({off, n}); return; }
  long n2 = n / 2;
  n2 -= n2 % 8;
  pw_leaves(off, n2, out);
  pw_leaves(off + n2, n - n2, out);
}
// one leaf's numpy sum where only [i0, i1) is nonzero (+0.0 elsewhere)
double leaf_sum(long off, long n, long i0, long i1, const double* v /* v[i - i0] */) {
  auto get = [&](long i) { return (i >= i0 && i < i1) ? v[i - i0] : 0.0; };
  if (n < 8) {
    double r = -0.0;
    for (long i = off; i < off + n; i++) r += get(i);
    return r;
  }
  double r[8];
  for (int k = 0; k < 8; k++) r[k] = get(off + k);
  const long lim = off + n - (n % 8);
  for (long i = std::max(i0, off + 8); i < std::min(i1, lim); i++) r[(i - off) % 8] += get(i);
  double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
  for (long i = lim; i < off + n; i++) res += get(i);
  return res;
}

// ---- tracking._pilot_grid --------------------------------------------------------------------------------------
void pilot_grid(const Front& F, const std::vector<int>& pj, const std::vector<cd>& h_static, int W,
                std::vector<cd>& Hout, std::vector<cd>& qj) {
  const int nsym = F.nsym;
  const int npj = (int)pj.size();
  std::vector<cd> HpT((size_t)npj * nsym);          // pilot carrier-major
  std::vector<double> gr, gi, wv(2 * W + 1);
  std::vector<int> r;
  std::vector<std::pair<long, long>> leaves;
  for (int a = 0; a < npj; a++) {
    const int j = pj[a];
    const cd* v = &F.VT[(size_t)j * nsym];
    const char* pm = &F.pmT[(size_t)j * nsym];
    r.clear();
    for (int k = 0; k < nsym; k++)
      if (pm[k]) r.push_back(k);
    const int nr = (int)r.size();
    gr.resize(nr);
    gi.resize(nr);
    for (int i = 0; i < nr; i++) {
      const cd g = cmul(v[r[i]], cd((double)kPilotSigns[j], 0.0));
      gr[i] = g.real();
      gi[i] = g.imag();
    }
    leaves.clear();
    pw_leaves(0, nr, leaves);
    cd* hp = &HpT[(size_t)a * nsym];
    int lo = 0, li = 0;
    for (int n = 0; n < nsym; n++) {
      while (lo < nr && r[lo] < n - W) lo++;
      int hi = lo;
      while (hi < nr && r[hi] <= n + W) hi++;
      double sr = 0, si = 0;
      for (int i = lo; i < hi; i++) {
        const double wt = std::max(0.0, 1.0 - (double)std::abs(n - r[i]) / (double)(W + 1));
        wv[i - lo] = wt;
        sr += wt * gr[i];
        si += wt * gi[i];
      }
      // s = wgt.sum(1): numpy pairwise over all nr weights; zeros outside [lo, hi) -> sum of the touched leaves
      double s = 0.0;
      if (hi > lo) {
        while (li > 0 && leaves[li].first > lo) li--;
        while (leaves[li].first + leaves[li].second <= lo) li++;
        bool first = true;
        for (size_t L = li; L < leaves.size() && leaves[L].first < hi; L++) {
          const double ls = leaf_sum(leaves[L].first, leaves[L].second, lo, hi, wv.data());
          s = first ? ls : s + ls;
          first = false;
        }
      }
      if (s > 0) hp[n] = cdivr(cd(sr, si), s);
      else hp[n] = cd(interp1((double)n, r.data(), gr.data(), nr), interp1((double)n, r.data(), gi.data(), nr));
    }
  }
  // continuity across pilot carriers (m = Hp.mean(0))
  std::vector<cd> m(npj);
  for (int a = 0; a < npj; a++) {
    double sr = 0, si = 0;
    const cd* hp = &HpT[(size_t)a * nsym];
    for (int n = 0; n < nsym; n++) { sr = sr + hp[n].real(); si = si + hp[n].imag(); }
    m[a] = cdivr(cd(sr, si), (double)nsym);
  }
  std::vector<char> flip(npj, 0);
  {
    bool f = false;
    for (int a = 1; a < npj; a++) {
      const cd ma = f ? -m[a] : m[a];
      const cd mp = flip[a - 1] ? -m[a - 1] : m[a - 1];
      if (cmul(ma, conj(mp)).real() < 0) f = !f;
      flip[a] = f;
    }
  }
  // Hc: interpolate each symbol across carriers; the quadrant mean needs Hc.mean(0) (sequential over symbols)
  std::vector<cd>& Hc = Hout;
  if (Hc.size() < (size_t)nsym * NK) Hc.resize((size_t)nsym * NK);
  std::vector<double> sR(NK, 0.0), sI(NK, 0.0);
  {
    std::vector<double> fr(npj), fi(npj), orr(NK), oi(NK);
    for (int n = 0; n < nsym; n++) {
      for (int a = 0; a < npj; a++) {
        const cd h = HpT[(size_t)a * nsym + n];
        fr[a] = flip[a] ? -h.real() : h.real();
        fi[a] = flip[a] ? -h.imag() : h.imag();
      }
      interp_int(NK, pj.data(), fr.data(), npj, orr.data());
      interp_int(NK, pj.data(), fi.data(), npj, oi.data());
      cd* hc = &Hc[(size_t)n * NK];
      for (int k = 0; k < NK; k++) {
        hc[k] = cd(orr[k], oi[k]);
        sR[k] = sR[k] + orr[k];
        sI[k] = sI[k] + oi[k];
      }
    }
  }
  cd q[4];
  for (int i = 0; i < 4; i++) {
    const double th = 1.5707963267948966 * (double)i;
    q[i] = cd(std::cos(th), std::sin(th));
  }
  std::vector<int> qi(NK);
  for (int k = 0; k < NK; k++) {
    const cd hm = cdivr(cd(sR[k], sI[k]), (double)nsym);
    const cd mh = cmul(hm, conj(h_static[k]));
    int bi = 0;
    double bv = cmul(q[0], mh).real();
    for (int i = 1; i < 4; i++) {
      const double v = cmul(q[i], mh).real();
      if (v > bv) { bv = v; bi = i; }
    }
    qi[k] = bi;
  }
  std::vector<int> qs = qi;
  for (int k = 0; k < NK; k++) {
    int c[4] = {0, 0, 0, 0};
    for (int i = std::max(0, k - 4); i < std::min(NK, k + 5); i++) c[qi[i]]++;
    int cm = 0;
    for (int i = 1; i < 4; i++)
      if (c[i] > c[cm]) cm = i;
    if (c[cm] > c[qi[k]] + 1) qs[k] = cm;
  }
  qj.resize(NK);
  for (int k = 0; k < NK; k++) qj[k] = q[qs[k]];
  for (int n = 0; n < nsym; n++)
    for (int k = 0; k < NK; k++) Hc[(size_t)n * NK + k] = cmul(Hc[(size_t)n * NK + k], qj[k]);
}

// ---- tracking._image_fit (order 3) -------------------------------------------------------------------------------
// numpy solves lstsq(A, e[fit]) by SVD; here the normal equations (A^H A is real: sum |R|^2 B_m B_n) are summed
// per carrier and solved directly. Differences are at the 1e-13 level of b.
std::vector<cd> image_fit(const std::vector<cd>& Zr, int nsym, const std::vector<cd>& qj, const std::vector<char>& fit) {
  constexpr int ORD = 4;
  std::vector<cd> d(NK);
  for (int j = 0; j < NK; j++) d[j] = cmul(qj[j], qj[NK - 1 - j]);
  std::vector<double> B((size_t)NK * ORD);
  for (int j = 0; j < NK; j++) {
    const double x = (double)(j - HALF) / (double)HALF;
    B[j * ORD + 0] = 1.0;
    B[j * ORD + 1] = x;
    B[j * ORD + 2] = x * x;
    B[j * ORD + 3] = std::pow(x, 3.0);
  }
  std::vector<double> SR(NK, 0.0), CR(NK, 0.0), CI(NK, 0.0);
  for (int r = 0; r < nsym; r++) {
    const cd* z = &Zr[(size_t)r * NK];
    const char* f = &fit[(size_t)r * NK];
    for (int j = 0; j < NK; j++) {
      if (!f[j]) continue;
      const double er = z[j].real() - LV[dec1i(z[j].real())], ei = z[j].imag() - LV[dec1i(z[j].imag())];
      const cd R = cmul(d[j], conj(z[NK - 1 - j]));
      SR[j] += R.real() * R.real() + R.imag() * R.imag();
      CR[j] += R.real() * er + R.imag() * ei;          // conj(R) * e
      CI[j] += R.real() * ei - R.imag() * er;
    }
  }
  double M[ORD][ORD] = {{0}};
  double yr[ORD] = {0}, yi[ORD] = {0};
  for (int j = 0; j < NK; j++)
    for (int a = 0; a < ORD; a++) {
      yr[a] += B[j * ORD + a] * CR[j];
      yi[a] += B[j * ORD + a] * CI[j];
      for (int b = 0; b < ORD; b++) M[a][b] += SR[j] * B[j * ORD + a] * B[j * ORD + b];
    }
  for (int c = 0; c < ORD; c++) {          // Gaussian elimination, partial pivoting
    int pv = c;
    for (int r = c + 1; r < ORD; r++)
      if (std::fabs(M[r][c]) > std::fabs(M[pv][c])) pv = r;
    if (M[pv][c] == 0) return std::vector<cd>(NK, cd(0, 0));
    if (pv != c) {
      for (int k = 0; k < ORD; k++) std::swap(M[c][k], M[pv][k]);
      std::swap(yr[c], yr[pv]);
      std::swap(yi[c], yi[pv]);
    }
    for (int r = c + 1; r < ORD; r++) {
      const double f = M[r][c] / M[c][c];
      for (int k = c; k < ORD; k++) M[r][k] -= f * M[c][k];
      yr[r] -= f * yr[c];
      yi[r] -= f * yi[c];
    }
  }
  double cr[ORD], ci[ORD];
  for (int c = ORD - 1; c >= 0; c--) {
    double sr = yr[c], si = yi[c];
    for (int k = c + 1; k < ORD; k++) { sr -= M[c][k] * cr[k]; si -= M[c][k] * ci[k]; }
    cr[c] = sr / M[c][c];
    ci[c] = si / M[c][c];
  }
  std::vector<cd> b(NK);
  for (int j = 0; j < NK; j++) {
    double sr = 0, si = 0;
    for (int a = 0; a < ORD; a++) { sr += B[j * ORD + a] * cr[a]; si += B[j * ORD + a] * ci[a]; }
    b[j] = cmul(d[j], cd(sr, si));
  }
  return b;
}


// Runs the whole chain; the results stay in ws (Z, H) and the returned Front (starts, p0).
bool run(const std::complex<float>* y27, size_t n, FrontWorkspace::Impl& w, Front& F) {
  front_y(y27, n, w, F);
  if (!F.ok) return false;
  const int nsym = F.nsym;
  const size_t NC = (size_t)nsym * NK;
  const int W = 4, L = 24, iters = 2;     // (the image step below relies on iters == 2: V1 == V before it)
  std::vector<int> pj;
  for (int j = 0; j < NK; j++) {
    if (kPilotSigns[j] == 0) continue;
    bool any = false;
    for (int r = 0; r < nsym && !any; r++) any = F.pmT[(size_t)j * nsym + r];
    if (any) pj.push_back(j);
  }
  if (pj.size() < 2) return false;
  Prof prof;
  const std::vector<cd> h0 = static_channel(F, pj);
  prof.lap("static");
  const std::vector<char> rows = data_rows(F, h0);
  prof.lap("data_rows");
  std::vector<cd> qj;
  std::vector<cd>& Hp = w.Hp;
  pilot_grid(F, pj, h0, W, Hp, qj);
  prof.lap("pilot_grid");
  // V1 shares V's storage: V1 == V until the image step, which replaces it in place (V is not used after it)
  std::vector<cd>& V = F.V;
  std::vector<cd>& V1 = F.V;
  // pil = pm & (sref != 0); wt in {0, 1}
  auto grow = [](auto& v, size_t k) { if (v.size() < k) v.resize(k); };
  std::vector<char>& pil = w.pil;
  std::vector<char>& wt = w.wt;
  grow(pil, NC);
  grow(wt, NC);
  bool emptyc[NK] = {false};
  for (int e : EMPTY) emptyc[e + HALF] = true;
  for (int r = 0; r < nsym; r++)
    for (int j = 0; j < NK; j++) {
      const size_t i = (size_t)r * NK + j;
      pil[i] = F.pm[i] && kPilotSigns[j] != 0;
      bool w = rows[r] != 0;
      if (emptyc[j]) w = false;
      if (F.pm[i] && !pil[i]) w = false;
      wt[i] = w;
    }
  static const DecTab dt;
  const bool swap = NC * sizeof(cd) >= kElideBytes;
  std::vector<cd>& Z = w.Z;
  std::vector<cd>& H = w.H;
  std::vector<cd>& cN = w.cN;
  std::vector<double>& cD = w.cD;
  std::vector<cd>& num = w.VT;          // VT is not needed any more
  std::vector<double>& den = w.den;
  std::vector<cd>& cN2 = w.cN2;
  std::vector<double>& cD2 = w.cD2;
  grow(Z, NC);
  grow(H, NC);
  grow(cN, (size_t)(nsym + 1) * NK);
  grow(cD, (size_t)(nsym + 1) * NK);
  grow(cN2, (size_t)(nsym + 1) * NK);
  grow(cD2, (size_t)(nsym + 1) * NK);
  grow(den, NC);
  // per cell: 0 = weight 0, 1 = pilot with a known sign (S = sref), 2 = data (S = decide(Z))
  std::vector<char>& kd = w.pil;
  for (size_t i = 0; i < NC; i++) kd[i] = wt[i] ? (pil[i] ? 1 : 2) : 0;
  // S = decide(Z), pilots = sref; num = V1 * conj(S) * wt (conj temp elided -> conj(S) * V1); den = |S|^2 * wt;
  // and the running column sums c = [0; cumsum(num, 0)] (row r + 1 of cn/cd)
  auto numden_elems = [&](int r) {
    const size_t o = (size_t)r * NK;
    cd* nm = &num[o];
    double* dn = &den[o];
    const char* k = &kd[o];
    const cd* z = &Z[o];
    const cd* v = &V1[o];
    for (int j = 0; j < NK; j++) {
      if (k[j] == 0) { nm[j] = cd(0.0, 0.0); dn[j] = 0.0; continue; }
      cd S;
      if (k[j] == 1) {
        S = cd((double)kPilotSigns[j], 0.0);
        dn[j] = 1.0;
      } else {
        const int I = dec1i(z[j].real()), Q = dec1i(z[j].imag());
        S = cd(LV[I], LV[Q]);
        dn[j] = dt.na2[I][Q];
      }
      nm[j] = swap ? cmul(conj(S), v[j]) : cmul(v[j], conj(S));
    }
  };
  // the running column sums c = [0; cumsum(num, 0)]: row by row within a column, columns split over threads
  auto prefix = [&](cd* cn, double* cd_) {
    par_rows(2 * NK, [&](long j0, long j1) {
      for (int r = 0; r < nsym; r++) {
        const size_t o = (size_t)r * NK;
        const double* nmd = reinterpret_cast<const double*>(&num[o]);
        const double* c0 = reinterpret_cast<const double*>(cn + o);
        double* c1 = reinterpret_cast<double*>(cn + o + NK);
        for (long j = j0; j < j1; j++) c1[j] = c0[j] + nmd[j];
      }
    }, 64);
    par_rows(NK, [&](long j0, long j1) {
      for (int r = 0; r < nsym; r++) {
        const size_t o = (size_t)r * NK;
        const double* d0 = cd_ + o;
        double* d1 = cd_ + o + NK;
        for (long j = j0; j < j1; j++) d1[j] = d0[j] + den[o + j];
      }
    }, 64);
  };
  auto zero_row0 = [&](std::vector<cd>& cn, std::vector<double>& cdd) {
    for (int j = 0; j < NK; j++) { cn[j] = cd(0, 0); cdd[j] = 0; }
  };
  // Z = V / Hp, and the first iteration's sums
  zero_row0(cN, cD);
  par_rows(nsym, [&](long r0, long r1) {
    for (long r = r0; r < r1; r++) {
      const size_t o = (size_t)r * NK;
      for (int j = 0; j < NK; j++) Z[o + j] = cdiv(V[o + j], Hp[o + j]);
      numden_elems((int)r);
    }
  });
  prefix(cN.data(), cD.data());
  prof.lap("track setup");
  for (int it = 0; it < iters + 1; it++) {
    // H = (win(num) - num) / max(win(den) - den, 1e-9), win[n] = c[min(n+L+1, nsym)] - c[max(n-L, 0)];
    // guard against Hp; Z = V1 / H. Unless the image step follows, the next iteration's num/den and sums are
    // computed right after each row (into the other sum buffer).
    const bool fuse = it < iters - 1;
    if (fuse) zero_row0(cN2, cD2);
    par_rows(nsym, [&](long r0, long r1) {
    for (int r = (int)r0; r < (int)r1; r++) {
      const size_t hiR = (size_t)std::min(r + L + 1, nsym) * NK, loR = (size_t)std::max(r - L, 0) * NK;
      for (int j = 0; j < NK; j++) {
        const size_t i = (size_t)r * NK + j;
        const cd nm = num[i];
        const double dn = den[i];
        const cd wn(cN[hiR + j].real() - cN[loR + j].real(), cN[hiR + j].imag() - cN[loR + j].imag());
        const cd Nn(wn.real() - nm.real(), wn.imag() - nm.imag());
        const double Dn = (cD[hiR + j] - cD[loR + j]) - dn;
        cd h = cdivr(Nn, std::fmax(Dn, 1e-9));
        if (Dn < 4 || angle_gt45(swap ? cmul(conj(Hp[i]), h) : cmul(h, conj(Hp[i])))) h = Hp[i];
        H[i] = h;
        Z[i] = cdiv(V1[i], h);
      }
      if (fuse) numden_elems((int)r);
    }
    });
    if (fuse) { prefix(cN2.data(), cD2.data()); std::swap(cN, cN2); std::swap(cD, cD2); }
    prof.lap("  sweep");
    if (it == iters - 1) {
      // mirror image from the tracked cells, then one more DD pass on the image-free cells.
      // Zr = V / H equals Z here (V1 is still V before the first image step), bit for bit.
      std::vector<char>& fit = w.fit;
      grow(fit, NC);
      for (size_t i = 0; i < NC; i++) fit[i] = wt[i] && !F.pm[i] && abs_lt2(Z[i]);
      const std::vector<cd> b = image_fit(Z, nsym, qj, fit);
      zero_row0(cN, cD);
      par_rows(nsym, [&](long r0, long r1) {
      std::vector<cd> zr(NK);
      for (long r = r0; r < r1; r++) {
        std::copy(Z.begin() + (size_t)r * NK, Z.begin() + (size_t)(r + 1) * NK, zr.begin());
        for (int j = 0; j < NK; j++) {
          const size_t i = (size_t)r * NK + j;
          const cd t1 = cmul(H[i], b[j]);
          const cd t2 = cmul(t1, conj(zr[NK - 1 - j]));
          V1[i] = cd(V[i].real() - t2.real(), V[i].imag() - t2.imag());     // in place (V1 aliases V)
          Z[i] = cdiv(V1[i], H[i]);
        }
        numden_elems((int)r);
      }
      });
      prefix(cN.data(), cD.data());
      prof.lap("image");
    }
  }
  return true;
}

}  // namespace

void demod_iq_d(const std::complex<float>* y27, size_t n, FrontResultD& out, FrontWorkspace& ws) {
  Front F(*ws.impl);
  out.ok = run(y27, n, *ws.impl, F);
  out.nsym = out.ok ? F.nsym : 0;
  out.starts = F.starts;
  out.p0 = F.p0;
  const size_t NC = (size_t)out.nsym * NK;
  out.Z.assign(ws.impl->Z.begin(), ws.impl->Z.begin() + NC);
  out.H.assign(ws.impl->H.begin(), ws.impl->H.begin() + NC);
}

FrontResultD demod_iq_d(const std::complex<float>* y27, size_t n) {
  FrontWorkspace ws;
  FrontResultD out;
  demod_iq_d(y27, n, out, ws);
  return out;
}

void demod_iq(const std::complex<float>* y27, size_t n, FrontResult& out, FrontWorkspace& ws) {
  Front F(*ws.impl);
  out.ok = run(y27, n, *ws.impl, F);
  out.nsym = out.ok ? F.nsym : 0;
  out.starts = F.starts;
  out.p0 = F.p0;
  const size_t NC = (size_t)out.nsym * NK;
  out.Z.resize(NC);
  out.H.resize(NC);
  const cd* z = ws.impl->Z.data();
  const cd* h = ws.impl->H.data();
  for (size_t i = 0; i < NC; i++) {
    out.Z[i] = std::complex<float>((float)z[i].real(), (float)z[i].imag());
    out.H[i] = std::complex<float>((float)h[i].real(), (float)h[i].imag());
  }
}

FrontResult demod_iq(const std::complex<float>* y27, size_t n) {
  FrontWorkspace ws;
  FrontResult out;
  demod_iq(y27, n, out, ws);
  return out;
}

}  // namespace hdz
