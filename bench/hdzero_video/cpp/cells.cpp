// Port of bench/hdzero_video/live.py frame_copies: per frame copy, the cells with their soft information.
#include "cells.hpp"
#include <string>

#include <algorithm>
#include <cmath>
#include <limits>
#include <thread>
#include <chrono>
#include <cstdio>
#include <cstdlib>

namespace hdz {

static const int CONT[] = {-444, -400, -360, -312, -280, -240, -224, -200, -168, -136, -96, -56, 0,
                           56,   104,  128,  160,  184,  216,  264,  280,  312,  364,  404,  444};  // -211 is data
static const int SCAT_MOD[4] = {4, 28, 20, 12};
static const double LV[4] = {-0.717, -0.330, 0.333, 0.725};
static const double BOUND[3] = {-0.525, 0.0, 0.525};

static inline int ks(int j) { return j - HALFC; }
static inline int pymod(int a, int m) { int r = a % m; return r < 0 ? r + m : r; }
static inline bool empty_car(int k) { return (k >= -8 && k <= -1) || (k >= 1 && k <= 3); }
static inline bool datalink(int k) { return k == -9 || k == -10 || k == -11; }

std::vector<uint8_t> pilot_mask(int nsym, int p0) {
  std::vector<uint8_t> m(size_t(nsym) * NCAR, 0);
  for (int n = 0; n < nsym; n++) {
    uint8_t* r = &m[size_t(n) * NCAR];
    for (int k : CONT) r[k + HALFC] = 1;
    int sm = SCAT_MOD[pymod(n + p0, 4)];
    for (int j = 0; j < NCAR; j++)
      if (pymod(ks(j), 32) == sm) r[j] = 1;
  }
  return m;
}

static inline int nearest_lv(double v) {     // np.argmin(|v - LV|): first of equal distances
  int b = 0; double bd = std::abs(v - LV[0]);
  for (int i = 1; i < 4; i++) { double d = std::abs(v - LV[i]); if (d < bd) { bd = d; b = i; } }
  return b;
}

static inline double qf(double z) {          // clip(0.5 erfc(z / sqrt 2), 1e-12, 0.5)
  double p = 0.5 * std::erfc(z / std::sqrt(2.0));
  return std::min(std::max(p, 1e-12), 0.5);
}

static double median_of(std::vector<double>& v) {
  size_t n = v.size();
  std::sort(v.begin(), v.end());
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

const LowSnr& lowsnr() {
  static const LowSnr v = [] {
    LowSnr l;
    auto on = [](const char* k, bool d) { const char* e = std::getenv(k); return e ? std::string(e) != "0" : d; };
    l.trainw = on("HDZ_TRAINW", true); l.signrep = on("HDZ_SIGNREP", true); l.alignrel = on("HDZ_ALIGNREL", true);
    if (const char* e = std::getenv("HDZ_FINEPEN")) l.finepen = std::atof(e);
    if (const char* e = std::getenv("HDZ_PEMAX")) l.pemax = std::atof(e);
    return l;
  }();
  return v;
}

std::vector<Copy> frame_copies(const std::vector<std::complex<float>>& Z, const std::vector<std::complex<float>>& Hm,
                               int nsym, const std::vector<int>& starts, int p0) {
  std::vector<Copy> out;
  if (starts.empty() || nsym <= 0) return out;
  auto T = std::chrono::steady_clock::now();
  auto lap = [&](const char* n) { if (!std::getenv("HDZ_PROF")) return; auto t = std::chrono::steady_clock::now(); std::fprintf(stderr, "  fc %s %.1f\n", n, std::chrono::duration<double, std::milli>(t - T).count()); T = t; };
  const auto pm = pilot_mask(nsym, p0);
  // channel level per cell against its carrier's rms over the block
  std::vector<double> rms(NCAR, 0.0);
  for (int n = 0; n < nsym; n++)
    for (int j = 0; j < NCAR; j++) rms[j] += std::norm(std::complex<double>(Hm[size_t(n) * NCAR + j]));
  for (int j = 0; j < NCAR; j++) rms[j] = std::sqrt(rms[j] / nsym);
  std::vector<uint8_t> I(size_t(nsym) * NCAR), Q(size_t(nsym) * NCAR), okc(size_t(nsym) * NCAR);
  for (size_t c = 0; c < I.size(); c++) {
    I[c] = uint8_t(nearest_lv(double(Z[c].real())));
    Q[c] = uint8_t(nearest_lv(double(Z[c].imag())));
    okc[c] = !pm[c] && !empty_car(ks(int(c % NCAR)));
  }
  lap("decide");
  // noise per carrier from the block's own decisions: median |e|^2 = 2 sigma^2 ln 2
  std::vector<double> sig(NCAR, 1.0);
  {
    // |e|^2 per usable cell, gathered per carrier in one row-major pass; the median by selection (the same value
    // as sorting)
    std::vector<int> cnt(NCAR, 0);
    for (size_t c = 0; c < okc.size(); c++) cnt[c % NCAR] += okc[c];
    std::vector<size_t> off(NCAR + 1, 0);
    for (int j = 0; j < NCAR; j++) off[size_t(j) + 1] = off[size_t(j)] + size_t(cnt[size_t(j)]);
    std::vector<double> e(off[NCAR]);
    std::vector<size_t> fill(off.begin(), off.end() - 1);
    for (int n = 0; n < nsym; n++)
      for (int j = 0; j < NCAR; j++) {
        const size_t c = size_t(n) * NCAR + j;
        if (!okc[c]) continue;
        std::complex<double> d(LV[I[c]], LV[Q[c]]);
        e[fill[size_t(j)]++] = std::norm(std::complex<double>(Z[c]) - d);
      }
    auto med = [&](int j0, int j1) {
      for (int j = j0; j < j1; j++) {
        double* v = &e[off[size_t(j)]];
        const size_t n = size_t(cnt[size_t(j)]);
        if (!n) continue;
        std::nth_element(v, v + n / 2, v + n);
        double m = v[n / 2];
        if (n % 2 == 0) m = 0.5 * (*std::max_element(v, v + n / 2) + m);
        double sg = std::sqrt(m / (2 * std::log(2.0)));
        sig[size_t(j)] = std::isfinite(sg) ? sg : 1.0;
      }
    };
    std::thread t2(med, NCAR / 2, NCAR);
    med(0, NCAR / 2);
    t2.join();
  }
  lap("sigma");
  const LowSnr& L = lowsnr();
  // preamble / training-copy test: correlation with the preamble, each carrier weighted by its channel power with
  // HDZ_TRAINW (unweighted, the noise of faded carriers pulls training copies below 0.5 at ~6 dB SNR)
  std::vector<double> wk(NCAR, 1.0);
  if (L.trainw) for (int j = 0; j < NCAR; j++) wk[j] = rms[j] * rms[j];
  const double HI = L.trainw ? 0.3 : 0.5, LO = 0.3;
  const double NaN = std::numeric_limits<double>::quiet_NaN();
  int s = -1;
  std::vector<std::complex<float>> T0(NCAR, 0.0f);       // Z[s+1:s+9].mean(0), summed row by row in complex64
  auto cr = [&](int m) -> double {
    if (m < 0 || m >= nsym) return NaN;
    std::complex<double> v = 0; double a = 0, b = 0;
    for (int j = 0; j < NCAR; j++) {
      if (!(okc[size_t(m) * NCAR + j] && okc[size_t(s + 1) * NCAR + j])) continue;
      std::complex<double> t(T0[j]), z(Z[size_t(m) * NCAR + j]);
      v += wk[j] * (std::conj(t) * z); a += wk[j] * std::norm(t); b += wk[j] * std::norm(z);
    }
    return std::abs(v) / std::sqrt(a * b);
  };
  // frame start: template at 0, 1-2 not, 3..11 template (the preamble copies); a preamble cut by the block start:
  // the next one
  int f0 = -1;
  for (int s1 : starts) {
    if (s1 + 9 > nsym) break;
    s = s1;
    std::fill(T0.begin(), T0.end(), std::complex<float>(0.0f));
    for (int n = s + 1; n < s + 9; n++)
      for (int j = 0; j < NCAR; j++) T0[j] += Z[size_t(n) * NCAR + j];
    for (int j = 0; j < NCAR; j++) T0[j] /= 8.0f;
    for (int a = s - 8; a < s + 3 && f0 < 0; a++) {
      if (!(cr(a) > HI && cr(a + 1) < LO && cr(a + 2) < LO)) continue;
      bool ok = true;
      for (int i = 3; i < 12; i++) if (!(cr(a + i) > HI)) { ok = false; break; }
      if (ok) f0 = a;
    }
    if (f0 >= 0) break;
  }
  if (f0 < 0) return out;
  lap("start");
  // carriers from the highest down, without the empty centre and the data link
  std::vector<int> order(NCAR);
  for (int j = 0; j < NCAR; j++) order[j] = NCAR - 1 - j;
  int ncells0 = 0;                                        // cells in an unseen symbol: symbol 0's count
  for (int j : order) if (!pm[j] && !empty_car(ks(j)) && !datalink(ks(j))) ncells0++;
  // the copies are independent: one thread each
  const int FS[4] = {f0 - FRAME, f0, f0 + FRAME, f0 + 2 * FRAME};
  std::vector<Copy> got(4);
  std::vector<char> keep(4, 0);
  auto one = [&](int ci) {
    const int fs0 = FS[ci];
    if (fs0 >= nsym || fs0 + FRAME <= 0) return;
    std::vector<double> crs(FRAME);
    bool whole = true;
    for (int k = 0; k < FRAME; k++) { crs[k] = cr(fs0 + k); if (std::isnan(crs[k])) whole = false; }
    int first = 3;
    if (L.trainw) first = crs[16] > HI ? 17 : 16;      // preamble = frame symbols 3..15 or 3..16 (406 picture symbols)
    else while (first < FRAME && (crs[first] > HI || (std::isnan(crs[first]) && first < 16))) first++;
    Copy cp;
    cp.whole = whole;
    bool nan_after = false;
    for (int k = first; k < FRAME; k++) if (std::isnan(crs[k])) nan_after = true;
    cp.rel = (fs0 - f0 >= 0) ? (fs0 - f0) / FRAME : -((f0 - fs0 + FRAME - 1) / FRAME);
    cp.w.assign(NC, 0); cp.keys.assign(NC, 0); cp.pe.assign(NC, 1.0f);
    cp.zi.assign(NC, 0.0); cp.zq.assign(NC, 0.0); cp.mi.assign(NC, 0); cp.mq.assign(NC, 0);
    cp.pi.assign(NC, 0.5); cp.pq.assign(NC, 0.5);   // qf(0): unseen cells
    cp.zfi.assign(NC, 0.0); cp.zfq.assign(NC, 0.0); cp.pfi.assign(NC, 0.5); cp.pfq.assign(NC, 0.5);
    // cell positions first (serial: a position depends on the cells before it), then every cell on its own
    struct Cell { int pos, m, j; };
    std::vector<Cell> cells;
    cells.reserve(NC);
    int pos = 0;
    for (int k = first; k < FRAME; k++) {
      if (crs[k] > HI) continue;                          // training copy (NaN > HI is false: unseen stays)
      if (pos >= NC) break;
      if (std::isnan(crs[k])) { pos += ncells0; continue; }
      const int m = fs0 + k;
      const size_t row = size_t(m) * NCAR;
      for (int j : order) {
        if (pm[row + j] || empty_car(ks(j)) || datalink(ks(j))) continue;
        if (pos >= NC) break;
        cells.push_back({pos, m, j});
        pos++;
      }
    }
    auto fill = [&](size_t a, size_t b) {
      for (size_t e = a; e < b; e++) {
        const int pos = cells[e].pos, m = cells[e].m, j = cells[e].j;
        const size_t c = size_t(m) * NCAR + j;
        const int i = I[c], q = Q[c];
        const uint8_t b0 = (q == 0 || q == 3), b1 = (i == 0 || i == 3), b2 = (q >= 2), b3 = (i >= 2);
        cp.w[pos] = uint8_t((b0 << 3) | (b1 << 2) | (b2 << 1) | b3);
        cp.keys[pos] = pymod(m + p0, 4) * 1024 + ks(j) + 512;
        const double zr = double(Z[c].real()), zm = double(Z[c].imag());
        int ai = 0, aq = 0; double dI = std::abs(zr - BOUND[0]), dQ = std::abs(zm - BOUND[0]);
        for (int t = 1; t < 3; t++) {
          double di = std::abs(zr - BOUND[t]), dq = std::abs(zm - BOUND[t]);
          if (di < dI) { dI = di; ai = t; }
          if (dq < dQ) { dQ = dq; aq = t; }
        }
        const double hs = std::abs(std::complex<double>(Hm[c])) / rms[j];
        const double sc = sig[j] / std::max(hs, 0.05);
        if (L.signrep) {                                  // sign bits: alternative = nearest point across zero
          dI = std::abs(zr); dQ = std::abs(zm);
          const double pI = qf(dI / sc), pQ = qf(dQ / sc);
          cp.pe[pos] = float(std::min(0.999, pI + pQ));
          cp.pi[pos] = pI; cp.pq[pos] = pQ;
          cp.mi[pos] = dI < BOUND[2] ? 1 : 5; cp.mq[pos] = dQ < BOUND[2] ? 2 : 10;
        } else {
          const double pI = qf(dI / sc), pQ = qf(dQ / sc);
          cp.pe[pos] = float(std::min(1.0, pI + pQ));
          cp.pi[pos] = pI; cp.pq[pos] = pQ;
          cp.mi[pos] = ai == 1 ? 1 : 4; cp.mq[pos] = aq == 1 ? 2 : 8;
        }
        cp.zi[pos] = dI / sc; cp.zq[pos] = dQ / sc;
        cp.zfi[pos] = std::abs(std::abs(zr) - BOUND[2]) / sc; cp.zfq[pos] = std::abs(std::abs(zm) - BOUND[2]) / sc;
        cp.pfi[pos] = qf(cp.zfi[pos]); cp.pfq[pos] = qf(cp.zfq[pos]);
      }
    };
    {
      std::thread t2(fill, cells.size() / 2, cells.size());
      fill(0, cells.size() / 2);
      t2.join();
    }
    cp.complete = !nan_after && pos >= NC;
    int seen = 0;
    for (float p : cp.pe) seen += p < 1.0f;
    if (seen < UC * 20) return;
    got[size_t(ci)] = std::move(cp); keep[size_t(ci)] = 1;
  };
  {
    std::vector<std::thread> th;
    for (int ci = 1; ci < 4; ci++) th.emplace_back(one, ci);
    one(0);
    for (auto& t : th) t.join();
  }
  lap("copies");
  for (int ci = 0; ci < 4; ci++) if (keep[size_t(ci)]) out.push_back(std::move(got[size_t(ci)]));
  return out;
}

}  // namespace hdz
