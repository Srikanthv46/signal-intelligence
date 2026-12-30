// Port of bench/hdzero_video/live.py HdzeroDecoder.process / _align / _repair (2026-12-18).
#include "repair.hpp"

#include <functional>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <thread>
#include <cstdio>
#include <cstdlib>

#include "front.hpp"

namespace hdz {

namespace {

constexpr int PX = 384;                          // 8 x 16 x 3 per unit
constexpr int GRID = 5400;                       // 90 x 60 units, the last 10 black
constexpr double INF = std::numeric_limits<double>::infinity();

inline double qf(double z) {
  double p = 0.5 * std::erfc(z / std::sqrt(2.0));
  return std::min(std::max(p, 1e-12), 0.5);
}
inline double llr_p(double p) { return std::log((1 - p) / p); }   // llr(z) = llr_p(qf(z))

// a picture as units: NU x 384 floats (pixel values), grid lookups give black past NU
struct Units {
  std::vector<float> v;
  const float* u(int i) const { return &v[size_t(i) * PX]; }
  float* u(int i) { return &v[size_t(i) * PX]; }
};

const float* ZERO_UNIT() { static std::vector<float> z(PX, 0.0f); return z.data(); }
inline const float* grid_unit(const Units& g, int i) { return i < NU ? g.u(i) : ZERO_UNIT(); }

// _border_cost / _border_units: candidate pixels P of unit u against its neighbours in G
double border(const float* P, int u, const Units& G) {
  const int y = u / 60, x = u % 60;
  double C = 0; int M = 0;
  auto at = [](const float* U, int r, int c, int ch) { return U[(r * 16 + c) * 3 + ch]; };
  if (y > 0) {
    const float* N = grid_unit(G, u - 60); double s = 0;
    for (int c = 0; c < 16; c++) for (int ch = 0; ch < 3; ch++) s += std::abs(double(at(P, 0, c, ch)) - at(N, 7, c, ch));
    C += s / 48; M++;
  }
  if (y < 89) {
    const float* N = grid_unit(G, u + 60); double s = 0;
    for (int c = 0; c < 16; c++) for (int ch = 0; ch < 3; ch++) s += std::abs(double(at(P, 7, c, ch)) - at(N, 0, c, ch));
    C += s / 48; M++;
  }
  if (x > 0) {
    const float* N = grid_unit(G, u - 1); double s = 0;
    for (int r = 0; r < 8; r++) for (int ch = 0; ch < 3; ch++) s += std::abs(double(at(P, r, 0, ch)) - at(N, r, 15, ch));
    C += s / 24; M++;
  }
  if (x < 59) {
    const float* N = grid_unit(G, u + 1); double s = 0;
    for (int r = 0; r < 8; r++) for (int ch = 0; ch < 3; ch++) s += std::abs(double(at(P, r, 15, ch)) - at(N, r, 0, ch));
    C += s / 24; M++;
  }
  return C / std::max(M, 1);
}

inline double mean_absdiff(const float* a, const float* b) {
  double s = 0;
  for (int i = 0; i < PX; i++) s += std::abs(double(a[i]) - double(b[i]));
  return s / PX;
}

struct Guide {                                   // time reference (history median) and its weight per unit
  bool on = false;
  Units tref;
  std::vector<int16_t> tref2;                    // 2 x tref (exact: the median of integers is a multiple of 0.5)
  std::vector<double> tw;
};

// The same costs on uint8 pixels (every pixel is an integer 0..255 from the oracle). The sums of |differences| are
// exact integers in both versions and then divided in the same order, so the results are bit-identical.
const uint8_t* ZERO8() { static std::vector<uint8_t> z(PX, 0); return z.data(); }
inline const uint8_t* grid8(const std::vector<uint8_t>& g, int i) { return i < NU ? &g[size_t(i) * PX] : ZERO8(); }

double border8(const uint8_t* P, int u, const std::vector<uint8_t>& G) {
  const int y = u / 60, x = u % 60;
  double C = 0; int M = 0;
  if (y > 0) {
    const uint8_t* N = grid8(G, u - 60) + 7 * 48; int s = 0;
    for (int i = 0; i < 48; i++) s += std::abs(int(P[i]) - int(N[i]));
    C += double(s) / 48; M++;
  }
  if (y < 89) {
    const uint8_t* N = grid8(G, u + 60); const uint8_t* Q = P + 7 * 48; int s = 0;
    for (int i = 0; i < 48; i++) s += std::abs(int(Q[i]) - int(N[i]));
    C += double(s) / 48; M++;
  }
  if (x > 0) {
    const uint8_t* N = grid8(G, u - 1); int s = 0;
    for (int r = 0; r < 8; r++) for (int ch = 0; ch < 3; ch++) s += std::abs(int(P[r * 48 + ch]) - int(N[r * 48 + 45 + ch]));
    C += double(s) / 24; M++;
  }
  if (x < 59) {
    const uint8_t* N = grid8(G, u + 1); int s = 0;
    for (int r = 0; r < 8; r++) for (int ch = 0; ch < 3; ch++) s += std::abs(int(P[r * 48 + 45 + ch]) - int(N[r * 48 + ch]));
    C += double(s) / 24; M++;
  }
  return C / std::max(M, 1);
}

inline double tcost8(const Params& p, const Guide& g, const uint8_t* P, int u) {
  if (!g.on || g.tw[u] == 0.0) return 0.0;
  const int16_t* t = &g.tref2[size_t(u) * PX];
  int s = 0;
  for (int i = 0; i < PX; i++) s += std::abs(2 * int(P[i]) - int(t[i]));
  return p.LAM * g.tw[u] * ((double(s) / 2) / PX);
}

inline double tcost(const Params& p, const Guide& g, const float* P, int u) {
  return (g.on && g.tw[u] != 0.0) ? p.LAM * g.tw[u] * mean_absdiff(P, g.tref.u(u)) : 0.0;
}

// _align: a partial copy placed on the whole frame's cell grid by agreement (exact counts for every shift
// -3000..3000 of the copy's sampled cells against the base's)
bool align(const Copy& c, const std::vector<uint8_t>& base, Copy& al) {
  std::vector<int> seen;
  for (int i = 0; i < NC; i++) if (c.pe[i] < 1.0f) seen.push_back(i);
  std::vector<int> idx;
  for (size_t i = 0; i < seen.size(); i += 5) idx.push_back(seen[i]);
  if (idx.empty()) return false;
  std::array<std::vector<int>, 16> pos;          // base positions per cell value
  for (int i = 0; i < NC; i++) pos[base[i] & 15].push_back(i);
  // integer counts: summing per-thread histograms is exact
  std::vector<int64_t> agree(6001, 0);
  {
    const size_t nt = 2;
    std::vector<std::vector<int64_t>> part(nt, std::vector<int64_t>(6001, 0));
    auto count = [&](size_t t) {
      for (size_t e = idx.size() * t / nt; e < idx.size() * (t + 1) / nt; e++) {
        const int i = idx[e];
        const auto& P = pos[c.cells[i] & 15];
        auto it = std::lower_bound(P.begin(), P.end(), i - 3000);
        for (; it != P.end() && *it <= i + 3000; ++it) part[t][size_t(*it - i + 3000)]++;
      }
    };
    std::thread t1(count, 1);
    count(0);
    t1.join();
    for (size_t t = 0; t < nt; t++) for (size_t k = 0; k < 6001; k++) agree[k] += part[t][k];
  }
  double best_r = -1.0; int best_sh = 0;
  std::vector<double> pos_r;                     // the positive ratios (their median: HDZ_ALIGNREL)
  for (int k = 0; k < 6001; k++) {
    const int sh = k - 3000;
    const long ok = long(std::lower_bound(idx.begin(), idx.end(), NC - sh) - idx.begin()) -
                    long(std::lower_bound(idx.begin(), idx.end(), -sh) - idx.begin());
    const double r = ok >= 500 ? double(agree[k]) / double(ok) : -1.0;
    if (r > 0) pos_r.push_back(r);
    if (r > best_r) { best_r = r; best_sh = sh; }
  }
  double best = best_r > 0 ? best_r : 0.0;
  if (!(best_r > 0)) best_sh = 0;
  const double a0 = double(agree[3000]) / double(idx.size());
  const bool old_ok = best >= 0.17 && best >= 1.5 * std::min(a0, 0.12);
  // low SNR: the right shift still stands out (~2x the median agreement at 6 dB SNR) while its absolute agreement
  // drops to 0.14-0.16 (noisy fine bits)
  bool rel_ok = false;
  if (lowsnr().alignrel && best >= 0.12 && !pos_r.empty()) {
    const size_t n = pos_r.size();
    std::nth_element(pos_r.begin(), pos_r.begin() + long(n / 2), pos_r.end());
    double med = pos_r[n / 2];
    if (n % 2 == 0) med = 0.5 * (*std::max_element(pos_r.begin(), pos_r.begin() + long(n / 2)) + med);
    rel_ok = best >= 1.6 * med;
  }
  if (!(old_ok || rel_ok)) return false;
  al = Copy();
  al.rel = c.rel; al.whole = false;
  al.cells.assign(NC, 0); al.pe.assign(NC, 1.0f); al.zi.assign(NC, 0.0); al.zq.assign(NC, 0.0);
  al.pi.assign(NC, 0.5); al.pq.assign(NC, 0.5);   // qf(0): unseen cells
  al.mi.assign(NC, 0); al.mq.assign(NC, 0);
  al.zfi.assign(NC, 0.0); al.zfq.assign(NC, 0.0); al.pfi.assign(NC, 0.5); al.pfq.assign(NC, 0.5);
  for (int s = 0; s < NC; s++) {
    const int d = s + best_sh;
    if (d < 0 || d >= NC || !(c.pe[s] < 1.0f)) continue;
    al.cells[d] = c.cells[s]; al.pe[d] = c.pe[s]; al.zi[d] = c.zi[s]; al.zq[d] = c.zq[s];
    al.pi[d] = c.pi[s]; al.pq[d] = c.pq[s];
    al.mi[d] = c.mi[s]; al.mq[d] = c.mq[s];
    al.zfi[d] = c.zfi[s]; al.zfq[d] = c.zfq[s]; al.pfi[d] = c.pfi[s]; al.pfq[d] = c.pfq[s];
  }
  al.have.assign(NU, 1);
  for (int u = 0; u < NU; u++)
    for (int k = 0; k < UC; k++) if (!(al.pe[u * UC + k] < 1.0f)) { al.have[u] = 0; break; }
  return true;
}

// repair state of one frame copy
struct Rep {
  Copy* cp = nullptr;
  std::vector<uint8_t> Uc;                       // NU x 62 current cells
  Units px;                                      // current pixels
  std::vector<double> oc;                        // NU x NOPT flip costs (I, Q [, I fine, Q fine] per cell)
  std::vector<uint8_t> om;                       // NU x NOPT flip masks
  std::vector<int16_t> order;                    // NU x NOPT flip options, likeliest first
  std::vector<double> cost;                      // NU x K candidate costs
  std::vector<uint8_t> changed;
  bool done = false;
  // per round
  std::vector<int> uu, kk;
  std::vector<uint8_t> cand;                     // survivors' cells
  std::vector<double> best0, best;
  std::vector<int> next, choice;                 // per unit: next candidate to consider, the winner (-1 none)
  std::vector<uint8_t> ccells;                   // per unit: the winner's cells
  std::vector<float> cpx;                        // per unit: the winner's pixels
  std::vector<uint8_t> dirty;                    // per unit: may change this round (it or a neighbour changed)
  std::vector<uint8_t> px8;                      // current pixels as uint8 (NU x 384)
  std::vector<double> tot;                       // per survivor: its total cost
};

}  // namespace

Decoder::Decoder(double carrier_hz, const std::string& replay, const std::vector<uint8_t>& xor_table, Params p)
    : carrier_(carrier_hz), p_(p), xor_(xor_table), rend_(new Renderer(replay)) {
  if (!rend_->ok()) err_ = rend_->error();
}

namespace {
// independent elements over 4 threads (no reduction crosses a split: identical to the serial loop)
void par_elems(size_t n, const std::function<void(size_t, size_t)>& f) {
  const size_t nt = std::min<size_t>(4, std::max<size_t>(1, n / 256));
  if (nt <= 1) { f(0, n); return; }
  std::vector<std::thread> th;
  for (size_t t = 1; t < nt; t++) th.emplace_back([&, t] { f(n * t / nt, n * (t + 1) / nt); });
  f(0, n / nt);
  for (auto& x : th) x.join();
}

struct Prof {
  bool on = std::getenv("HDZ_PROF") != nullptr;
  std::chrono::steady_clock::time_point t = std::chrono::steady_clock::now();
  std::string line;
  void lap(const char* name) {
    if (!on) return;
    auto n = std::chrono::steady_clock::now();
    char b[64]; std::snprintf(b, sizeof b, " %s %.1f", name, std::chrono::duration<double, std::milli>(n - t).count());
    line += b; t = n;
  }
  ~Prof() { if (on && !line.empty()) std::fprintf(stderr, "hdz prof ms:%s\n", line.c_str()); }
};
}  // namespace

int Decoder::process(const std::complex<float>* x, size_t n, double fs, double fc, Picture& out) {
  using clk = std::chrono::steady_clock;
  const auto t0 = clk::now();
  Prof pf;
  const double off = carrier_ - fc;
  if (std::abs(off) + 11.7e6 > fs / 2) return 0;
  const auto y = to_27msps(x, n, fs, off);
  pf.lap("to27");
  demod_iq(y.data(), y.size(), fr_, ws_);
  const FrontResult& fr = fr_;
  pf.lap("demod");
  if (!fr.ok) return 0;
  std::vector<Copy> copies = frame_copies(fr.Z, fr.H, fr.nsym, fr.starts, fr.p0);
  int bi = -1;
  for (size_t i = 0; i < copies.size(); i++) if (copies[i].whole) { bi = int(i); break; }
  if (bi < 0)                                    // only preamble symbols cut by the block edge
    for (size_t i = 0; i < copies.size(); i++) if (copies[i].complete) { bi = int(i); break; }
  if (bi < 0) return 0;
  double sign_err = 0;                           // mean sign-bit error probability per seen cell: too weak above pemax
  {
    double sum = 0; long cnt = 0;
    for (float p : copies[size_t(bi)].pe) if (p < 1.0f) { sum += double(p); cnt++; }
    sign_err = cnt ? sum / double(cnt) : 1.0;
    if (lowsnr().signrep && lowsnr().pemax > 0 && sign_err > lowsnr().pemax) return 0;
  }
  for (auto& c : copies) {
    c.cells.resize(NC);
    for (int i = 0; i < NC; i++) c.cells[i] = uint8_t(c.w[i] ^ xor_[size_t(c.keys[i])]);
  }
  pf.lap("copies");
  const double t_fe = std::chrono::duration<double>(clk::now() - t0).count();
  Copy& base = copies[size_t(bi)];
  base.have.assign(NU, 1);
  std::vector<Copy> aligned;
  const bool repair_on = p_.IT > 0;
  if (repair_on) {                               // the partial copies, aligned at the same time
    std::vector<Copy> al(copies.size());
    std::vector<char> okv(copies.size(), 0);
    std::vector<std::thread> th;
    for (size_t i = 0; i < copies.size(); i++)
      if (int(i) != bi) th.emplace_back([&, i] { okv[i] = align(copies[i], base.cells, al[i]); });
    for (auto& t : th) t.join();
    for (size_t i = 0; i < copies.size(); i++) if (okv[i]) aligned.push_back(std::move(al[i]));
  }
  pf.lap("align");
  std::vector<Copy*> use{&base};
  for (auto& a : aligned) use.push_back(&a);
  for (Copy* c : use) {
    c->R.assign(NU, 0.0);
    for (int u = 0; u < NU; u++) { double s = 0; for (int k = 0; k < UC; k++) s += c->pe[u * UC + k]; c->R[u] = s; }
  }
  // time guidance: the recent pictures, where they agree (a still scene there)
  Guide g;
  if (p_.guide && repair_on && hist_.size() >= 2) {
    g.on = true;
    const size_t H = hist_.size();
    g.tref.v.assign(size_t(NU) * PX, 0.0f);
    auto medians = [&](size_t i0, size_t i1) {    // per pixel, the median over the history (insertion sort)
      float vals[16];
      for (size_t i = i0; i < i1; i++) {
        for (size_t h = 0; h < H; h++) {
          float v = hist_[h][i]; size_t j = h;
          while (j > 0 && vals[j - 1] > v) { vals[j] = vals[j - 1]; j--; }
          vals[j] = v;
        }
        g.tref.v[i] = H % 2 ? vals[H / 2] : (vals[H / 2 - 1] + vals[H / 2]) / 2.0f;
      }
    };
    par_elems(g.tref.v.size(), medians);
    g.tref2.resize(g.tref.v.size());
    par_elems(g.tref.v.size(), [&](size_t a, size_t b) {
      for (size_t i = a; i < b; i++) g.tref2[i] = int16_t(std::lround(2.0 * double(g.tref.v[i])));
    });
    g.tw.assign(NU, 0.0);
    par_elems(size_t(NU), [&](size_t a, size_t b) {
      std::vector<double> d(H);
      for (size_t u = a; u < b; u++) {
        for (size_t h = 0; h < H; h++) d[h] = mean_absdiff(&hist_[h][u * PX], g.tref.u(int(u)));
        std::sort(d.begin(), d.end());
        const double sp = H % 2 ? d[H / 2] : 0.5 * (d[H / 2 - 1] + d[H / 2]);
        g.tw[u] = sp < p_.SPREAD ? 1.0 : 0.0;
      }
    });
  }
  pf.lap("guide");
  // ---- repair of every copy, the copies' oracle calls batched together -------------------------------------
  std::vector<std::vector<int>> cands;
  for (int o = 0; o < p_.NS; o++) cands.push_back({o});
  for (int a = 0; a < p_.NP; a++) for (int b = a + 1; b < p_.NP; b++) cands.push_back({a, b});
  const int KC = int(cands.size());
  std::vector<Rep> reps(use.size());
  std::vector<uint8_t> batch;
  std::vector<uint8_t> pxb;
  // first pictures of all copies in one call
  batch.clear();
  for (size_t r = 0; r < use.size(); r++) {
    reps[r].cp = use[r];
    reps[r].Uc.assign(use[r]->cells.begin(), use[r]->cells.begin() + size_t(NU) * UC);
    batch.insert(batch.end(), reps[r].Uc.begin(), reps[r].Uc.end());
  }
  pf.lap("prep");
  if (!rend_->render_units(batch.data(), batch.size() / UC, pxb)) { err_ = rend_->error(); return -1; }
  pf.lap(("render0/" + std::to_string(batch.size() / UC)).c_str());
  for (size_t r = 0; r < use.size(); r++) {
    reps[r].px.v.assign(pxb.begin() + long(r * NU * PX), pxb.begin() + long((r + 1) * NU * PX));
    reps[r].px8.assign(pxb.begin() + long(r * NU * PX), pxb.begin() + long((r + 1) * NU * PX));
    reps[r].changed.assign(NU, 0);
  }
  const int KA = int(use.size()) - 1;            // alternatives for the base: the other copies' units
  // flip options per cell: I, Q (sign bits with HDZ_SIGNREP) + the fine bits when their penalty is >= 0
  const int NO = (lowsnr().signrep && lowsnr().finepen >= 0) ? 4 : 2, NOPT = NO * UC;
  const int MTOP = std::min(NOPT, std::max(p_.NS, p_.NP));
  if (repair_on) {
    auto prep = [&](size_t r) {
      Rep& R = reps[r];
      const Copy& c = *R.cp;
      const int K = KC + (r == 0 ? KA : 0);
      R.oc.resize(size_t(NU) * NOPT); R.om.resize(size_t(NU) * NOPT); R.order.resize(size_t(NU) * NOPT);
      std::vector<double> rk(NOPT);
      for (int u = 0; u < NU; u++) {
        for (int k = 0; k < UC; k++) {
          const size_t i = size_t(u) * UC + k, j = size_t(u) * NOPT + size_t(NO) * k;
          R.oc[j] = llr_p(c.pi[i]); R.oc[j + 1] = llr_p(c.pq[i]);
          R.om[j] = c.mi[i]; R.om[j + 1] = c.mq[i];
          if (NO == 4) {                             // fine-bit flips, ranked after a penalty (small pixel effect)
            R.oc[j + 2] = llr_p(c.pfi[i]); R.oc[j + 3] = llr_p(c.pfq[i]);
            R.om[j + 2] = 4; R.om[j + 3] = 8;
          }
        }
        int16_t* o = &R.order[size_t(u) * NOPT];
        std::iota(o, o + NOPT, int16_t(0));
        const double* v = &R.oc[size_t(u) * NOPT];
        for (int t = 0; t < NOPT; t++) rk[size_t(t)] = v[t] + ((NO == 4 && t % 4 >= 2) ? lowsnr().finepen : 0.0);
        const double* w = rk.data();
        // only the first max(NS, NP) options are used: partial sort, ties by index = the stable order's head (exact)
        std::partial_sort(o, o + MTOP, o + NOPT,
                          [w](int16_t a, int16_t b) { return w[a] < w[b] || (w[a] == w[b] && a < b); });
      }
      R.cost.assign(size_t(NU) * K, INF);
      for (int u = 0; u < NU; u++) {
        const double* v = &R.oc[size_t(u) * NOPT];
        const int16_t* o = &R.order[size_t(u) * NOPT];
        for (int k = 0; k < KC; k++) {
          double s = 0;
          for (int f : cands[size_t(k)]) s += v[o[f]];
          R.cost[size_t(u) * K + k] = s;
        }
        if (r == 0)
          for (int a = 0; a < KA; a++) R.cost[size_t(u) * K + KC + a] = use[size_t(a) + 1]->have[size_t(u)] ? 1.0 : INF;
      }
    };
    {
      std::vector<std::thread> th;
      for (size_t r = 1; r < use.size(); r++) th.emplace_back(prep, r);
      prep(0);
      for (auto& t : th) t.join();
    }
    // Each round: per unit, its candidates in candidate order; a candidate wins when it beats the unit's best so
    // far by 0.5. Border and time costs are >= 0, so a candidate whose own cost is >= best - 0.5 cannot win and is
    // not rendered. Best only falls, so the candidates are rendered in waves (the next W still possible per unit),
    // and every later candidate is checked against the best after all earlier ones: the same result as rendering
    // them all, with far fewer renders.
    const int W = std::max(1, std::atoi(std::getenv("HDZ_WAVE") ? std::getenv("HDZ_WAVE") : "1000"));
    for (int it = 0; it < p_.IT; it++) {
      size_t nlive = 0;
      for (size_t r = 0; r < use.size(); r++) {
        Rep& R = reps[r];
        if (R.done) continue;
        // a unit whose cells and neighbours did not change last round gets the same costs again: no candidate can
        // win there (none did last round), so only units at or beside a change are tried again
        if (it == 0) R.dirty.assign(NU, 1);
        R.best0.assign(NU, 0.0);
        R.next.assign(NU, 0);
        const int Kr = KC + (r == 0 ? KA : 0);
        par_elems(size_t(NU), [&](size_t a, size_t b) {
          for (int u = int(a); u < int(b); u++) {
            if (!R.dirty[size_t(u)]) { R.next[size_t(u)] = Kr; continue; }
            R.best0[u] = border(R.px.u(u), u, R.px) / p_.T + tcost(p_, g, R.px.u(u), u);
          }
        });
        R.best = R.best0;
        R.choice.assign(NU, -1);
        R.ccells.resize(size_t(NU) * UC);
        R.cpx.resize(size_t(NU) * PX);
        nlive++;
      }
      if (!nlive) break;
      pf.lap("cost");
      size_t nrend = 0; int nwave = 0;
      for (;;) {
        batch.clear();
        for (size_t r = 0; r < use.size(); r++) {
          Rep& R = reps[r];
          R.uu.clear(); R.kk.clear();
          if (R.done) continue;
          const int K = KC + (r == 0 ? KA : 0);
          for (int u = 0; u < NU; u++) {
            int taken = 0;
            int& k = R.next[size_t(u)];
            const double* cu = &R.cost[size_t(u) * K];
            while (k < K && taken < W) {
              if (cu[k] < R.best[size_t(u)] - 0.5) { R.uu.push_back(u); R.kk.push_back(k); taken++; }
              k++;
            }
          }
          R.cand.resize(R.uu.size() * UC);
          for (size_t s2 = 0; s2 < R.uu.size(); s2++) {
            const int u = R.uu[s2], k = R.kk[s2];
            uint8_t* cc = &R.cand[s2 * UC];
            if (k < KC) {
              std::copy(&R.Uc[size_t(u) * UC], &R.Uc[size_t(u) * UC] + UC, cc);
              for (int f : cands[size_t(k)]) {
                const int oi = R.order[size_t(u) * NOPT + f];
                cc[oi / NO] ^= R.om[size_t(u) * NOPT + oi];
              }
            } else {
              const Copy& a = *use[size_t(k - KC) + 1];
              std::copy(&a.cells[size_t(u) * UC], &a.cells[size_t(u) * UC] + UC, cc);
            }
          }
          batch.insert(batch.end(), R.cand.begin(), R.cand.end());
        }
        if (batch.empty()) break;
        if (!rend_->render_units(batch.data(), batch.size() / UC, pxb)) { err_ = rend_->error(); return -1; }
        nrend += batch.size() / UC; nwave++;
        // the candidates' totals (independent, on 2 threads), then per unit in candidate order: the winners
        std::vector<size_t> roff(use.size(), 0);
        {
          size_t off_px = 0;
          for (size_t r = 0; r < use.size(); r++) {
            Rep& R = reps[r];
            roff[r] = off_px;
            if (R.done || R.uu.empty()) continue;
            R.tot.resize(R.uu.size());
            off_px += R.uu.size();
          }
        }
        auto score = [&](size_t r, size_t a, size_t b) {
          Rep& R = reps[r];
          const int K = KC + (r == 0 ? KA : 0);
          for (size_t s2 = a; s2 < b; s2++) {
            const int u = R.uu[s2], k = R.kk[s2];
            const uint8_t* q = &pxb[(roff[r] + s2) * PX];
            R.tot[s2] = border8(q, u, R.px8) / p_.T + tcost8(p_, g, q, u) + R.cost[size_t(u) * K + k];
          }
        };
        {
          std::vector<std::thread> th;
          for (size_t r = 0; r < use.size(); r++) {
            Rep& R = reps[r];
            if (R.done || R.uu.empty()) continue;
            const size_t n2 = R.uu.size(), h = n2 / 2;
            if (n2 > 4096) th.emplace_back(score, r, h, n2); else { score(r, 0, n2); continue; }
            score(r, 0, h);
          }
          for (auto& t : th) t.join();
        }
        for (size_t r = 0; r < use.size(); r++) {
          Rep& R = reps[r];
          if (R.done || R.uu.empty()) continue;
          for (size_t s2 = 0; s2 < R.uu.size(); s2++) {   // in unit, then candidate order
            const int u = R.uu[s2], k = R.kk[s2];
            if (R.tot[s2] < R.best[size_t(u)] - 0.5) {
              R.best[size_t(u)] = R.tot[s2]; R.choice[size_t(u)] = k;
              std::copy(&R.cand[s2 * UC], &R.cand[s2 * UC] + UC, &R.ccells[size_t(u) * UC]);
              const uint8_t* q = &pxb[(roff[r] + s2) * PX];
              for (int i = 0; i < PX; i++) R.cpx[size_t(u) * PX + i] = float(q[i]);
            }
          }
        }
      }
      pf.lap(("render+score/" + std::to_string(nrend) + "/w" + std::to_string(nwave)).c_str());
      for (size_t r = 0; r < use.size(); r++) {
        Rep& R = reps[r];
        if (R.done) continue;
        bool any = false;
        std::vector<uint8_t> nd(NU, 0);
        for (int u = 0; u < NU; u++) {
          if (R.choice[size_t(u)] < 0) continue;
          any = true;
          nd[size_t(u)] = 1;
          if (u >= 60) nd[size_t(u - 60)] = 1;
          if (u + 60 < NU) nd[size_t(u + 60)] = 1;
          if (u % 60 > 0) nd[size_t(u - 1)] = 1;
          if (u % 60 < 59 && u + 1 < NU) nd[size_t(u + 1)] = 1;
          std::copy(&R.ccells[size_t(u) * UC], &R.ccells[size_t(u) * UC] + UC, &R.Uc[size_t(u) * UC]);
          std::copy(&R.cpx[size_t(u) * PX], &R.cpx[size_t(u) * PX] + PX, R.px.u(u));
          for (int i = 0; i < PX; i++) R.px8[size_t(u) * PX + i] = uint8_t(R.cpx[size_t(u) * PX + i]);
          R.changed[size_t(u)] = 1;
        }
        R.dirty.swap(nd);
        if (!any) R.done = true;
      }
    }
  }
  pf.lap("score");
  // ---- per unit, the best repaired copy -------------------------------------------------------------------
  std::vector<int> pick(NU, 0);
  if (use.size() > 1) {
    const Units& bimg = reps[0].px;
    for (int u = 0; u < NU; u++) {
      double bs = INF; int bp = 0;
      for (size_t r = 0; r < use.size(); r++) {
        if (!use[r]->have[size_t(u)]) continue;
        const float* P = reps[r].px.u(u);
        double sc = border(P, u, bimg) / p_.T + p_.CPE * use[r]->R[size_t(u)];
        if (g.on) sc += p_.LAM * g.tw[size_t(u)] * mean_absdiff(P, g.tref.u(u));
        if (sc < bs) { bs = sc; bp = int(r); }
      }
      pick[size_t(u)] = bp;
    }
  }
  Units o;
  o.v.resize(size_t(NU) * PX);
  for (int u = 0; u < NU; u++) std::copy(reps[size_t(pick[u])].px.u(u), reps[size_t(pick[u])].px.u(u) + PX, o.u(u));
  hist_.push_back(o.v);
  while (hist_.size() > p_.NHIST) hist_.pop_front();
  int nconc = 0;
  if (g.on)
    for (int u = 0; u < NU; u++) {
      const double dist = mean_absdiff(o.u(u), g.tref.u(u));
      const double Rp = use[size_t(pick[u])]->R[size_t(u)];
      if (g.tw[size_t(u)] > 0 && dist > p_.CONC && Rp > p_.CONCR) {
        std::copy(g.tref.u(u), g.tref.u(u) + PX, o.u(u));
        nconc++;
      }
    }
  // ---- picture ----------------------------------------------------------------------------------------------
  out.rgb.assign(size_t(720) * 960 * 3, 0);
  out.luma.assign(size_t(720) * 960, 0);
  for (int u = 0; u < NU; u++) {
    const int y0 = (u / 60) * 8, x0 = (u % 60) * 16;
    const float* P = o.u(u);
    for (int r = 0; r < 8; r++)
      for (int c = 0; c < 16; c++) {
        const size_t pix = size_t(y0 + r) * 960 + size_t(x0 + c);
        uint8_t v3[3];
        for (int ch = 0; ch < 3; ch++) {
          float v = std::min(std::max(P[(r * 16 + c) * 3 + ch], 0.0f), 255.0f);
          v3[ch] = uint8_t(v);                     // astype(uint8): truncation
          out.rgb[pix * 3 + size_t(ch)] = v3[ch];
        }
        out.luma[pix] = uint8_t(0.299 * v3[0] + 0.587 * v3[1] + 0.114 * v3[2]);
      }
  }
  pf.lap("pick+out");
  if (pf.on) {
    char b[160]; std::snprintf(b, sizeof b, " units asked %zu drawn %zu | render %.0f draw %.0f", rend_->stats.asked, rend_->stats.drawn, rend_->stats.t_all, rend_->stats.t_draw);
    pf.line += b; rend_->stats = {};
  }
  int nrep = 0, nunrel = 0;
  for (int u = 0; u < NU; u++) {
    bool ch = pick[size_t(u)] > 0;
    for (auto& R : reps) ch = ch || R.changed[size_t(u)];
    nrep += ch;
    nunrel += base.R[size_t(u)] > 1.0;
  }
  out.units_repaired = nrep; out.units_concealed = nconc; out.units_unreliable = nunrel;
  out.frame_copies = int(use.size()); out.guided = g.on; out.offset_hz = off; out.sign_err = sign_err;
  out.t_front_s = t_fe;
  out.t_total_s = std::chrono::duration<double>(clk::now() - t0).count();
  return 1;
}

}  // namespace hdz
