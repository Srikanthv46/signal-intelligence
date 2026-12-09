#include "receivers/lte/sib1.hpp"

#include <algorithm>
#include <chrono>
#include <limits>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

#include "core/npcompat.hpp"
#include "core/seq3gpp.hpp"

namespace si::rx::lte::sib1 {

namespace {

using Clock = std::chrono::steady_clock;
double ms_since(Clock::time_point t) {
  return std::chrono::duration<double, std::milli>(Clock::now() - t).count();
}

inline int64_t pymod(int64_t a, int64_t b) {
  int64_t r = a % b;
  return r < 0 ? r + b : r;
}

// 36.212 Table 5.1.3-3: K -> (f1, f2)
struct QppRow {
  int K, f1, f2;
};
constexpr QppRow kQpp[] = {
    {40, 3, 10}, {48, 7, 12}, {56, 19, 42}, {64, 7, 16}, {72, 7, 18}, {80, 11, 20}, {88, 5, 22}, {96, 11, 24}, {104,
    7, 26}, {112, 41, 84}, {120, 103, 90}, {128, 15, 32}, {136, 9, 34}, {144, 17, 108}, {152, 9, 38}, {160, 21,
    120}, {168, 101, 84}, {176, 21, 44}, {184, 57, 46}, {192, 23, 48}, {200, 13, 50}, {208, 27, 52}, {216, 11, 36},
    {224, 27, 56}, {232, 85, 58}, {240, 29, 60}, {248, 33, 62}, {256, 15, 32}, {264, 17, 198}, {272, 33, 68}, {280,
    103, 210}, {288, 19, 36}, {296, 19, 74}, {304, 37, 76}, {312, 19, 78}, {320, 21, 120}, {328, 21, 82}, {336, 115,
    84}, {344, 193, 86}, {352, 21, 44}, {360, 133, 90}, {368, 81, 46}, {376, 45, 94}, {384, 23, 48}, {392, 243, 98},
    {400, 151, 40}, {408, 155, 102}, {416, 25, 52}, {424, 51, 106}, {432, 47, 72}, {440, 91, 110}, {448, 29, 168},
    {456, 29, 114}, {464, 247, 58}, {472, 29, 118}, {480, 89, 180}, {488, 91, 122}, {496, 157, 62}, {504, 55, 84},
    {512, 31, 64}, {528, 17, 66}, {544, 35, 68}, {560, 227, 420}, {576, 65, 96}, {592, 19, 74}, {608, 37, 76}, {624,
    41, 234}, {640, 39, 80}, {656, 185, 82}, {672, 43, 252}, {688, 21, 86}, {704, 155, 44}, {720, 79, 120}, {736,
    139, 92}, {752, 23, 94}, {768, 217, 48}, {784, 25, 98}, {800, 17, 80}, {816, 127, 102}, {832, 25, 52}, {848,
    239, 106}, {864, 17, 48}, {880, 137, 110}, {896, 215, 112}, {912, 29, 114}, {928, 15, 58}, {944, 147, 118},
    {960, 29, 60}, {976, 59, 122}, {992, 65, 124}, {1008, 55, 84}, {1024, 31, 64}, {1056, 17, 66}, {1088, 171, 204},
    {1120, 67, 140}, {1152, 35, 72}, {1184, 19, 74}, {1216, 39, 76}, {1248, 19, 78}, {1280, 199, 240}, {1312, 21,
    82}, {1344, 211, 252}, {1376, 21, 86}, {1408, 43, 88}, {1440, 149, 60}, {1472, 45, 92}, {1504, 49, 846}, {1536,
    71, 48}, {1568, 13, 28}, {1600, 17, 80}, {1632, 25, 102}, {1664, 183, 104}, {1696, 55, 954}, {1728, 127, 96},
    {1760, 27, 110}, {1792, 29, 112}, {1824, 29, 114}, {1856, 57, 116}, {1888, 45, 354}, {1920, 31, 120}, {1952, 59,
    610}, {1984, 185, 124}, {2016, 113, 420}, {2048, 31, 64}, {2112, 17, 66}, {2176, 171, 136}, {2240, 209, 420},
    {2304, 253, 216}, {2368, 367, 444}, {2432, 265, 456}, {2496, 181, 468}, {2560, 39, 80}, {2624, 27, 164}, {2688,
    127, 504}, {2752, 143, 172}, {2816, 43, 88}, {2880, 29, 300}, {2944, 45, 92}, {3008, 157, 188}, {3072, 47, 96},
    {3136, 13, 28}, {3200, 111, 240}, {3264, 443, 204}, {3328, 51, 104}, {3392, 51, 212}, {3456, 451, 192}, {3520,
    257, 220}, {3584, 57, 336}, {3648, 313, 228}, {3712, 271, 232}, {3776, 179, 236}, {3840, 331, 120}, {3904, 363,
    244}, {3968, 375, 248}, {4032, 127, 168}, {4096, 31, 64}, {4160, 33, 130}, {4224, 43, 264}, {4288, 33, 134},
    {4352, 477, 408}, {4416, 35, 138}, {4480, 233, 280}, {4544, 357, 142}, {4608, 337, 480}, {4672, 37, 146}, {4736,
    71, 444}, {4800, 71, 120}, {4864, 37, 152}, {4928, 39, 462}, {4992, 127, 234}, {5056, 39, 158}, {5120, 39, 80},
    {5184, 31, 96}, {5248, 113, 902}, {5312, 41, 166}, {5376, 251, 336}, {5440, 43, 170}, {5504, 21, 86}, {5568, 43,
    174}, {5632, 45, 176}, {5696, 45, 178}, {5760, 161, 120}, {5824, 89, 182}, {5888, 323, 184}, {5952, 47, 186},
    {6016, 23, 94}, {6080, 47, 190}, {6144, 263, 480}
};

// 36.213 Table 7.1.7.2.1-1, columns N_PRB = 2 and 3
constexpr int kTbs1a2[27] = {32,  56,  72,  104, 120, 144, 176, 224,  256,  296,  328,  376,  440, 488,
                             552, 600, 632, 696, 776, 840, 904, 1000, 1064, 1128, 1192, 1256, 1480};
constexpr int kTbs1a3[27] = {56,  88,  144, 176, 208,  224,  256,  328,  392,  456,  504,  584,  680, 744,
                             840, 904, 968, 1064, 1160, 1288, 1384, 1480, 1608, 1736, 1800, 1864, 2216};
// 36.213 Table 7.1.7.2.3-1 (DCI 1C)
constexpr int kTbs1c[32] = {40,  56,  72,  120, 136, 144, 176,  208,  224,  256,  280,  296,  328,  336,  392,  488,
                            552, 600, 632, 696, 776, 840, 904, 1000, 1064, 1128, 1224, 1288, 1384, 1480, 1608, 1736};

const int kCfiCw[3][3] = {{0, 1, 1}, {1, 0, 1}, {1, 1, 0}};

double ng_value(const std::string& ng) {
  if (ng == "1/6") return 1.0 / 6;
  if (ng == "1/2") return 0.5;
  if (ng == "1") return 1.0;
  return 2.0;
}

const char* kSibTypes[16] = {"sibType3",  "sibType4",  "sibType5",  "sibType6",  "sibType7",  "sibType8",
                             "sibType9",  "sibType10", "sibType11", "sibType12", "sibType13", "sibType14",
                             "sibType15", "sibType16", "sibType17", "sibType18"};
const char* kSibTypesExt[7] = {"sibType19", "sibType20", "sibType21", "sibType24", "sibType25", "sibType26",
                               "sibType26a"};


}  // namespace

int n_gap(int n_rb, bool gap2) {
  int g1, g2 = -1;
  if (n_rb <= 10) {
    g1 = (n_rb + 1) / 2;
  } else if (n_rb == 11) {
    g1 = 4;
  } else if (n_rb <= 19) {
    g1 = 8;
  } else if (n_rb <= 26) {
    g1 = 12;
  } else if (n_rb <= 44) {
    g1 = 18;
  } else if (n_rb <= 49) {
    g1 = 27;
  } else if (n_rb <= 63) {
    g1 = 27, g2 = 9;
  } else if (n_rb <= 79) {
    g1 = 32, g2 = 16;
  } else {
    g1 = 48, g2 = 16;
  }
  return gap2 ? g2 : g1;
}

int rbg_size(int n_rb) { return n_rb <= 10 ? 1 : n_rb <= 26 ? 2 : n_rb <= 63 ? 3 : 4; }

// ============================================================== control region geometry
int reg_size(int l, int n_ports, const std::string& cp) {
  const int nsym = pbch::symbols_per_slot(cp);
  if (l == 0 || (n_ports == 4 && l == 1)) return 6;
  if (cp == "extended" && l == nsym - 3) return 6;
  return 4;
}

std::vector<int> reg_res(int k0, int l, int n_ports, const std::string& cp, int pci) {
  const int sz = reg_size(l, n_ports, cp);
  std::vector<int> k;
  for (int i = k0; i < k0 + sz; ++i)
    if (sz != 6 || pymod(i - pci, 3) != 0) k.push_back(i);
  return k;
}

std::vector<int> pcfich_regs(int n_rb, int pci) {
  const int kbar = 6 * (pci % (2 * n_rb));
  const int n_sc = 12 * n_rb;
  std::vector<int> out;
  for (int i = 0; i < 4; ++i) out.push_back((kbar + (i * n_rb / 2) * 6) % n_sc);
  return out;
}

std::vector<std::pair<int, int>> phich_regs(int n_rb, int pci, const std::string& ng, const std::string& duration,
                                            const std::string& cp, int n_ports, int m_i) {
  int ngroup = static_cast<int>(std::ceil(ng_value(ng) * n_rb / 8));
  if (cp == "extended") ngroup *= 2;
  const int n_units = cp == "normal" ? ngroup * m_i : ngroup * m_i / 2;
  const auto pcf = pcfich_regs(n_rb, pci);
  const int nsyms = duration == "normal" ? 1 : 3;
  std::vector<std::vector<int>> avail(nsyms);
  for (int l = 0; l < nsyms; ++l) {
    const int sz = reg_size(l, n_ports, cp);
    for (int k = 0; k < 12 * n_rb; k += sz)
      if (!(l == 0 && std::find(pcf.begin(), pcf.end(), k) != pcf.end())) avail[l].push_back(k);
  }
  const int n0 = static_cast<int>(avail[0].size());
  std::vector<std::pair<int, int>> out;
  for (int mp = 0; mp < n_units; ++mp)
    for (int i = 0; i < 3; ++i) {
      const int li = duration == "normal" ? 0 : i;
      const int nl = static_cast<int>(avail[li].size());
      const int ni = (pci * nl / n0 + mp + (i * nl) / 3) % nl;
      out.emplace_back(li, avail[li][ni]);
    }
  return out;
}

std::vector<std::pair<int, int>> pdcch_regs(int n_rb, int pci, int n_sym, int n_ports, const std::string& cp,
                                            const std::vector<std::pair<int, int>>& phich) {
  std::set<std::pair<int, int>> used(phich.begin(), phich.end());
  for (int k : pcfich_regs(n_rb, pci)) used.insert({0, k});
  std::vector<int> sizes(n_sym);
  for (int l = 0; l < n_sym; ++l) sizes[l] = reg_size(l, n_ports, cp);
  std::vector<std::pair<int, int>> out;
  for (int k = 0; k < 12 * n_rb; ++k)
    for (int l = 0; l < n_sym; ++l)
      if (k % sizes[l] == 0 && !used.count({l, k})) out.emplace_back(l, k);
  return out;
}

// ============================================================== DCI
int ceil_log2(double n) { return n > 1 ? static_cast<int>(std::ceil(std::log2(n))) : 0; }

std::pair<int, int> dci_sizes(int n_rb, const std::string& duplex) {
  const int rba = ceil_log2(n_rb * (n_rb + 1) / 2.0);
  const bool tdd = duplex == "TDD";
  const int f1a = 1 + 1 + rba + 5 + (tdd ? 4 : 3) + 1 + 2 + 2 + (tdd ? 2 : 0);
  const int f0 = 1 + 1 + rba + 5 + 1 + 2 + 3 + 1 + (tdd ? 2 : 0);
  int s1a = std::max(f1a, f0);
  static const std::set<int> ambig = {12, 14, 16, 20, 24, 26, 32, 40, 44, 56};
  if (ambig.count(s1a)) s1a += 1;
  const int nstep = n_rb < 50 ? 2 : 4;
  const int nv = 2 * std::min(n_gap(n_rb), n_rb - n_gap(n_rb)) / nstep;
  const int s1c = (n_rb >= 50 ? 1 : 0) + ceil_log2(nv * (nv + 1) / 2.0) + 5;
  return {s1a, s1c};
}

std::pair<int64_t, int64_t> riv_decode(int64_t riv, int64_t n) {
  const int64_t L1 = riv / n, s0 = riv % n;  // riv >= 0, n > 0
  int64_t L = L1 + 1, s = s0;
  if (s + L > n) {
    L = n - L1 + 1;
    s = n - 1 - s;
  }
  return {s, L};
}

int vrb_count(int n_rb, int distributed, bool gap2) {
  if (!distributed) return n_rb;
  const int g = n_gap(n_rb, gap2);
  if (!gap2) return 2 * std::min(g, n_rb - g);
  return (n_rb / (2 * g)) * 2 * g;
}

namespace {
struct Taker {
  const Bits& a;
  size_t p = 0;
  int64_t take(int n) {
    int64_t v = 0;
    if (n) {
      const size_t e = std::min(a.size(), p + static_cast<size_t>(n));
      v = static_cast<int64_t>(pbch::bits_to_int(a.data() + std::min(p, a.size()), e - std::min(p, a.size())));
    }
    p += static_cast<size_t>(n);
    return v;
  }
};
}  // namespace

Json parse_1a(const Bits& a, int n_rb, const std::string& duplex) {
  Taker t{a};
  Json f = Json::object();
  f["format"] = "1A";
  f["flag_1a"] = t.take(1);
  const int64_t distributed = t.take(1);
  f["distributed"] = distributed;
  const int rba = ceil_log2(n_rb * (n_rb + 1) / 2.0);
  const int64_t riv = t.take(rba);
  f["riv"] = riv;
  const int64_t mcs = t.take(5);
  f["mcs"] = mcs;
  f["harq"] = t.take(duplex == "TDD" ? 4 : 3);
  const int64_t ndi = t.take(1);
  f["ndi_or_gap"] = ndi;
  f["rv"] = t.take(2);
  const int64_t tpc = t.take(2);
  f["tpc"] = tpc;
  if (duplex == "TDD") f["dai"] = t.take(2);
  const int n_prb_1a = (tpc & 1) ? 3 : 2;
  f["n_prb_1a"] = n_prb_1a;
  const bool gap2 = distributed && n_rb >= 50 && ndi;
  f["gap2"] = gap2;
  const int nvrb = vrb_count(n_rb, static_cast<int>(distributed), gap2);
  const auto [s, L] = riv_decode(riv, n_rb);
  f["vrb_start"] = s;
  f["n_vrb"] = L;
  const bool ok = f["flag_1a"].get<int64_t>() == 1 && s + L <= (distributed ? nvrb : n_rb) && mcs <= 26;
  f["ok"] = ok;
  if (ok) f["tbs"] = n_prb_1a == 3 ? kTbs1a3[mcs] : kTbs1a2[mcs];
  return f;
}

Json parse_1c(const Bits& a, int n_rb) {
  Taker t{a};
  Json f = Json::object();
  f["format"] = "1C";
  f["distributed"] = 1;
  const bool gap2 = n_rb >= 50 ? t.take(1) != 0 : false;
  f["gap2"] = gap2;
  const int nstep = n_rb < 50 ? 2 : 4;
  const int nv1 = 2 * std::min(n_gap(n_rb), n_rb - n_gap(n_rb)) / nstep;
  const int64_t riv = t.take(ceil_log2(nv1 * (nv1 + 1) / 2.0));
  f["riv"] = riv;
  const int64_t mcs = t.take(5);
  f["mcs"] = mcs;
  const int nvrb = vrb_count(n_rb, 1, gap2);
  const int nv = nvrb / nstep;
  const auto [s, L] = riv_decode(riv, nv);
  f["vrb_start"] = s * nstep;
  f["n_vrb"] = L * nstep;
  f["rv"] = nullptr;
  f["ok"] = s * nstep + L * nstep <= nvrb;
  f["tbs"] = kTbs1c[mcs];
  return f;
}

std::pair<std::vector<int64_t>, std::vector<int64_t>> vrb_to_prb(const std::vector<int64_t>& vrbs, int n_rb,
                                                                  int distributed, bool gap2) {
  if (!distributed) return {vrbs, vrbs};
  const int64_t g = n_gap(n_rb, gap2);
  const int64_t nvrb = vrb_count(n_rb, 1, gap2);
  const int64_t nt = !gap2 ? nvrb : 2 * g;
  const int64_t P = rbg_size(n_rb);
  const int64_t nrow = static_cast<int64_t>(std::ceil(static_cast<double>(nt) / (4 * P))) * P;
  const int64_t nnull = 4 * nrow - nt;
  std::vector<int64_t> out0, out1;
  for (int64_t v : vrbs) {
    const int64_t nv = v % nt;
    const int64_t base = nt * (v / nt);
    const int64_t p1 = 2 * nrow * (nv % 2) + nv / 2 + base;
    const int64_t p2 = nrow * (nv % 4) + nv / 4 + base;
    int64_t e;
    if (nnull && nv >= nt - nnull && nv % 2 == 1) {
      e = p1 - nrow;
    } else if (nnull && nv >= nt - nnull && nv % 2 == 0) {
      e = p1 - nrow + nnull / 2;
    } else if (nnull && nv < nt - nnull && nv % 4 >= 2) {
      e = p2 - nnull / 2;
    } else {
      e = p2;
    }
    const int64_t o = pymod(e - base + nt / 2, nt) + base;
    auto fix = [&](int64_t x) { return x - base < nt / 2 ? x : x + g - nt / 2; };
    out0.push_back(fix(e));
    out1.push_back(fix(o));
  }
  return {out0, out1};
}

// ============================================================== turbo code
bool qpp_has(int K) {
  for (const auto& r : kQpp)
    if (r.K == K) return true;
  return false;
}

std::vector<int64_t> qpp(int K) {
  for (const auto& r : kQpp)
    if (r.K == K) {
      std::vector<int64_t> p(K);
      for (int64_t i = 0; i < K; ++i) p[i] = (r.f1 * i + r.f2 * i * i) % K;
      return p;
    }
  throw std::out_of_range("QPP K");
}

namespace {

// 8-state RSC g0 = 1 + D^2 + D^3 (feedback), g1 = 1 + D + D^3; state s1*4+s2*2+s3
struct Rsc {
  int next[8][2], par[8][2];
  int ps[8][2], pu[8][2];  // predecessors (state, input) of each next state, python _PS / _PU
  Rsc() {
    for (int s = 0; s < 8; ++s) {
      const int s1 = (s >> 2) & 1, s2 = (s >> 1) & 1, s3 = s & 1;
      for (int u = 0; u < 2; ++u) {
        const int a = u ^ s2 ^ s3;
        par[s][u] = a ^ s1 ^ s3;
        next[s][u] = (a << 2) | (s1 << 1) | s2;
      }
    }
    for (int t = 0; t < 8; ++t) {
      int n = 0;
      for (int s = 0; s < 8; ++s)
        for (int u = 0; u < 2; ++u)
          if (next[s][u] == t && n < 2) {
            ps[t][n] = s;
            pu[t][n] = u;
            ++n;
          }
    }
  }
};
const Rsc& rsc() {
  static const Rsc r;
  return r;
}

constexpr double kNeg = -1e9;

}  // namespace

dvec maxlog_map(const dvec& ls, const dvec& lp, const dvec& la, const double tail_s[3], const double tail_p[3]) {
  const Rsc& R = rsc();
  const size_t K = ls.size();
  const size_t T = K + 3;
  const size_t W = std::max<size_t>(16, (T + 31) / 32);
  const size_t ov = 24;
  // g[t][s][u]
  std::vector<double> g(T * 16);
  for (size_t t = 0; t < T; ++t) {
    const double Ls = t < K ? ls[t] + la[t] : tail_s[t - K];
    const double Lp = t < K ? lp[t] : tail_p[t - K];
    for (int s = 0; s < 8; ++s)
      for (int u = 0; u < 2; ++u) {
        const double su = u == 0 ? 1.0 : -1.0;
        const double sp = 1.0 - 2 * R.par[s][u];
        g[t * 16 + s * 2 + u] = 0.5 * (Ls * su + Lp * sp);
      }
  }
  const size_t nw = (T + W - 1) / W;
  const size_t span = nw * W;
  const size_t NP = ov + span + ov;
  // padded gamma: gp[t][s][u]; forced steps keep the encoder in state 0
  auto gp = [&](size_t t, int s, int u) -> double {
    if (t < ov || t >= ov + T) return (s == 0 && u == 0) ? 0.0 : kNeg;
    return g[(t - ov) * 16 + s * 2 + u];
  };
  (void)NP;
  std::vector<double> alpha(W * nw * 8), beta((W + 1) * nw * 8);
  for (size_t w = 0; w < nw; ++w) {
    const size_t start = w * W;
    double A[8], An[8];
    for (int s = 0; s < 8; ++s) A[s] = w == 0 ? (s == 0 ? 0.0 : kNeg) : 0.0;
    for (size_t j = 0; j < ov + W; ++j) {
      if (j >= ov) std::copy(A, A + 8, alpha.begin() + ((j - ov) * nw + w) * 8);
      const size_t t = start + j;
      for (int s = 0; s < 8; ++s) {
        const double c0 = A[R.ps[s][0]] + gp(t, R.ps[s][0], R.pu[s][0]);
        const double c1 = A[R.ps[s][1]] + gp(t, R.ps[s][1], R.pu[s][1]);
        An[s] = std::max(c0, c1);  // np.maximum (no NaN here)
      }
      const double a0 = An[0];
      for (int s = 0; s < 8; ++s) A[s] = An[s] - a0;
    }
    const size_t end = start + W + ov;
    double B[8], Bn[8];
    for (int s = 0; s < 8; ++s) B[s] = end >= T ? (s == 0 ? 0.0 : kNeg) : 0.0;
    for (size_t j = 0; j < ov + W; ++j) {
      if (j == ov) std::copy(B, B + 8, beta.begin() + (W * nw + w) * 8);
      const size_t t = end - 1 - j + ov;
      for (int s = 0; s < 8; ++s) {
        const double c0 = gp(t, s, 0) + B[R.next[s][0]];
        const double c1 = gp(t, s, 1) + B[R.next[s][1]];
        Bn[s] = std::max(c0, c1);
      }
      const double b0 = Bn[0];
      for (int s = 0; s < 8; ++s) B[s] = Bn[s] - b0;
      if (j >= ov) std::copy(B, B + 8, beta.begin() + ((W - 1 - (j - ov)) * nw + w) * 8);
    }
  }
  dvec out(K);
  for (size_t tau = 0; tau < K; ++tau) {
    const size_t w = tau / W, jj = tau % W;
    const double* al = alpha.data() + (jj * nw + w) * 8;
    const double* bn = beta.data() + ((jj + 1) * nw + w) * 8;
    double m0 = -std::numeric_limits<double>::infinity(), m1 = m0;
    for (int s = 0; s < 8; ++s) {
      const double v0 = al[s] + g[tau * 16 + s * 2 + 0] + bn[R.next[s][0]];
      const double v1 = al[s] + g[tau * 16 + s * 2 + 1] + bn[R.next[s][1]];
      m0 = std::max(m0, v0);
      m1 = std::max(m1, v1);
    }
    out[tau] = m0 - m1;
  }
  return out;
}

TurboOut turbo_decode(const dmat& d, int K, int F, int n_iter, const std::function<bool(const Bits&)>& crc_check) {
  const auto pi = qpp(K);
  const double big = 1e3;
  dvec xs(K), z1(K), z2(K), xp(K), la(K, 0.0), la2(K), post(K);
  for (int i = 0; i < K; ++i) {
    xs[i] = i < F ? big : d(0, i);
    z1[i] = d(1, i);
    z2[i] = d(2, i);
  }
  const double t1s[3] = {d(0, K), d(2, K), d(1, K + 1)};
  const double t1p[3] = {d(1, K), d(0, K + 1), d(2, K + 1)};
  const double t2s[3] = {d(0, K + 2), d(2, K + 2), d(1, K + 3)};
  const double t2p[3] = {d(1, K + 2), d(0, K + 3), d(2, K + 3)};
  for (int i = 0; i < K; ++i) xp[i] = xs[pi[i]];
  TurboOut out;
  out.bits.assign(K, 0);
  for (int it = 1; it <= n_iter; ++it) {
    const dvec post1 = maxlog_map(xs, z1, la, t1s, t1p);
    dvec ext1(K);
    for (int i = 0; i < K; ++i) ext1[i] = 0.7 * ((post1[i] - xs[i]) - la[i]);
    for (int i = 0; i < K; ++i) la2[i] = ext1[pi[i]];
    const dvec post2 = maxlog_map(xp, z2, la2, t2s, t2p);
    for (int i = 0; i < K; ++i) {
      la[pi[i]] = 0.7 * ((post2[i] - xp[i]) - la2[i]);
      post[pi[i]] = post2[i];
    }
    for (int i = 0; i < K; ++i) out.bits[i] = post[i] < 0 ? 1 : 0;
    if (crc_check && crc_check(out.bits)) {
      out.iterations = it;
      out.crc_ok = true;
      return out;
    }
  }
  out.iterations = n_iter;
  out.crc_ok = false;
  return out;
}

namespace {
constexpr int kPTc[32] = {0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
                          1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31};
}

std::vector<int64_t> turbo_rm_index(int K, int64_t E, int rv, int F) {
  const int64_t D = K + 4, C = 32, R = (D + C - 1) / C, KP = R * C, ND = KP - D;
  auto y = [&](int64_t i) { return i < ND ? int64_t(-1) : i - ND; };
  std::vector<int64_t> v01(KP), v2(KP);
  for (int64_t c = 0; c < C; ++c)
    for (int64_t r = 0; r < R; ++r) v01[c * R + r] = y(r * C + kPTc[c]);
  for (int64_t k = 0; k < KP; ++k) v2[k] = y((kPTc[k / R] + C * (k % R) + 1) % KP);
  std::vector<int64_t> w(3 * KP);
  for (int64_t k = 0; k < KP; ++k) {
    const bool null01 = v01[k] < 0 || (v01[k] >= 0 && v01[k] < F);
    w[k] = null01 ? -1 : v01[k];
    w[KP + 2 * k] = null01 ? -1 : D + v01[k];
    w[KP + 2 * k + 1] = v2[k] < 0 ? -1 : 2 * D + v2[k];
  }
  const int64_t kw = 3 * KP, n_cb = kw;
  const int64_t k0 = R * (2 * static_cast<int64_t>(std::ceil(static_cast<double>(n_cb) / (8 * R))) * rv + 2);
  std::vector<int64_t> out(E);
  int64_t j = 0, n = 0;
  while (n < E) {
    const int64_t v = w[(k0 + j) % n_cb];
    if (v >= 0) out[n++] = v;
    ++j;
  }
  return out;
}

std::pair<int, int> code_block_params(int tbs) {
  const int B = tbs + 24;
  if (B > 6144) throw std::invalid_argument("TB needs segmentation (not implemented)");
  for (const auto& r : kQpp)
    if (r.K >= B) return {r.K, r.K - B};
  throw std::invalid_argument("TB size");
}

// ============================================================== SIB1 (UPER)
namespace {
struct UperBits {
  const Bits& b;
  size_t p = 0;
  int64_t u(int n) {
    if (p + static_cast<size_t>(n) > b.size()) throw std::runtime_error("SIB1 truncated");
    const int64_t v = n ? static_cast<int64_t>(pbch::bits_to_int(b.data() + p, static_cast<size_t>(n))) : 0;
    p += static_cast<size_t>(n);
    return v;
  }
};
}  // namespace

Json parse_sib1(const Bits& bits) {
  UperBits r{bits};
  if (r.u(1) != 0) return Json{{"message", "messageClassExtension"}};
  if (r.u(1) != 1) return Json{{"message", "SystemInformation (not SIB1)"}};
  Json out = Json::object();
  out["message"] = "SystemInformationBlockType1";
  const int64_t opt_pmax = r.u(1), opt_tdd = r.u(1), opt_nce = r.u(1);
  const int64_t opt_csg = r.u(1);
  const int64_t n_plmn = r.u(3) + 1;
  Json plmns = Json::array();
  Json mcc_prev = nullptr;
  for (int64_t i = 0; i < n_plmn; ++i) {
    const int64_t has_mcc = r.u(1);
    Json mcc = mcc_prev;
    if (has_mcc) {
      std::string s;
      for (int d = 0; d < 3; ++d) s += std::to_string(r.u(4));
      mcc = s;
    }
    const int64_t n_mnc = 2 + r.u(1);
    std::string mnc;
    for (int64_t d = 0; d < n_mnc; ++d) mnc += std::to_string(r.u(4));
    const bool reserved = r.u(1) == 0;
    Json p = Json::object();
    p["mcc"] = mcc;
    p["mnc"] = mnc;
    p["cellReservedForOperatorUse"] = reserved;
    plmns.push_back(p);
    mcc_prev = mcc;
  }
  out["plmn_identity_list"] = plmns;
  out["tracking_area_code"] = r.u(16);
  const int64_t cid = r.u(28);
  out["cell_identity"] = cid;
  out["enb_id"] = cid >> 8;
  out["cell_id_in_enb"] = cid & 0xFF;
  out["cell_barred"] = r.u(1) == 0 ? "barred" : "notBarred";
  out["intra_freq_reselection"] = r.u(1) == 0 ? "allowed" : "notAllowed";
  out["csg_indication"] = r.u(1) != 0;
  if (opt_csg) out["csg_identity"] = r.u(27);
  const int64_t opt_off = r.u(1);
  out["q_rx_lev_min_dbm"] = 2 * (r.u(6) - 70);
  if (opt_off) out["q_rx_lev_min_offset_db"] = 2 * (r.u(3) + 1);
  if (opt_pmax) out["p_max_dbm"] = r.u(6) - 30;
  out["freq_band_indicator"] = r.u(6) + 1;
  const int64_t n_si = r.u(5) + 1;
  Json sched = Json::array();
  for (int64_t i = 0; i < n_si; ++i) {
    const int64_t per = int64_t(8) << r.u(3);
    const int64_t n_map = r.u(5);
    Json sibs = Json::array();
    if (sched.empty()) sibs.push_back("sibType2");
    for (int64_t m = 0; m < n_map; ++m) {
      const int64_t ext = r.u(1);
      if (ext) {
        const int64_t small = r.u(1);
        if (small == 0) {
          const int64_t v = r.u(6);
          sibs.push_back(v < 7 ? std::string(kSibTypesExt[v]) : "sibType-ext" + std::to_string(v));
        } else {
          sibs.push_back("sibType-extNone");
        }
      } else {
        sibs.push_back(kSibTypes[r.u(4)]);
      }
    }
    Json s = Json::object();
    s["si_periodicity_rf"] = per;
    s["sibs"] = sibs;
    sched.push_back(s);
  }
  out["scheduling_info_list"] = sched;
  if (opt_tdd) {
    Json t = Json::object();
    t["subframe_assignment"] = r.u(3);
    t["special_subframe_patterns"] = r.u(4);
    out["tdd_config"] = t;
  }
  static const int kWin[7] = {1, 2, 5, 10, 15, 20, 40};
  const int64_t wi = r.u(3);
  if (wi >= 7) throw std::out_of_range("tuple index out of range");
  out["si_window_length_ms"] = kWin[wi];
  out["system_info_value_tag"] = r.u(5);
  out["non_critical_extension_present"] = opt_nce != 0;
  out["bits_parsed"] = r.p;
  return out;
}

// ============================================================== receiver
CfiOut cfi(pbch::Grid& g, int fi, int sf, const std::vector<cfmat>& Hs, int n_ports) {
  const int pci = g.tim.pci, n_rb = g.n_rb;
  std::vector<int> ks;
  for (int k : pcfich_regs(n_rb, pci)) {
    const auto rr = reg_res(k, 0, n_ports, g.cp, pci);
    ks.insert(ks.end(), rr.begin(), rr.end());
  }
  cfvec r(ks.size());
  std::vector<cfvec> H(Hs.size(), cfvec(ks.size()));
  const cf* row = g.Yp(fi, sf, 0);
  for (size_t i = 0; i < ks.size(); ++i) {
    r[i] = row[ks[i]];
    for (size_t p = 0; p < Hs.size(); ++p) H[p][i] = Hs[p](0, ks[i]);
  }
  dvec llr = pbch::qpsk_llr(pbch::td_combine(r, H));
  const auto c = seq3gpp::gold(static_cast<uint32_t>((sf + 1) * (2 * pci + 1) * 512 + pci), 32);
  for (size_t i = 0; i < llr.size(); ++i) llr[i] = llr[i] * (1.0 - 2.0 * c[i]);
  CfiOut out;
  for (int q = 0; q < 3; ++q) {
    double s = 0.0;
    for (size_t i = 0; i < llr.size(); ++i) s += llr[i] * (1.0 - 2.0 * kCfiCw[q][i % 3]);
    out.scores[q] = s;
  }
  int best = 0;
  for (int q = 1; q < 3; ++q)
    if (out.scores[q] > out.scores[best]) best = q;
  out.cfi = best + 1;
  dvec s(out.scores, out.scores + 3);
  std::sort(s.begin(), s.end());
  dvec ab(llr.size());
  for (size_t i = 0; i < llr.size(); ++i) ab[i] = std::fabs(llr[i]);
  out.margin = (s[2] - s[1]) / (np::pairwise_sum(ab.data(), ab.size()) + 1e-30);
  return out;
}

std::pair<dvec, int> pdcch_llr(pbch::Grid& g, int fi, int sf, const std::vector<cfmat>& Hs, int n_ports, int n_sym,
                               const std::vector<std::pair<int, int>>& phich) {
  const int pci = g.tim.pci, n_rb = g.n_rb;
  const auto regs = pdcch_regs(n_rb, pci, n_sym, n_ports, g.cp, phich);
  const size_t n = regs.size() * 4;
  cfvec r(n);
  std::vector<cfvec> H(Hs.size(), cfvec(n));
  size_t i = 0;
  for (const auto& [l, k] : regs) {
    const auto rr = reg_res(k, l, n_ports, g.cp, pci);
    const cf* row = g.Yp(fi, sf, l);
    for (int kk : rr) {
      r[i] = row[kk];
      for (size_t p = 0; p < Hs.size(); ++p) H[p][i] = Hs[p](l, kk);
      ++i;
    }
  }
  const cdvec z = pbch::td_combine(r, H);
  const int64_t Mq = static_cast<int64_t>(regs.size());
  cdvec w(n), zq(n);
  for (int64_t m = 0; m < Mq; ++m) {
    const int64_t dst = (m + pci) % Mq;
    for (int j = 0; j < 4; ++j) w[dst * 4 + j] = z[m * 4 + j];
  }
  std::vector<int64_t> perm;
  for (int64_t v : pbch::subblock_perm(Mq))
    if (v >= 0) perm.push_back(v);
  for (int64_t m = 0; m < Mq; ++m)
    for (int j = 0; j < 4; ++j) zq[perm[m] * 4 + j] = w[m * 4 + j];
  dvec llr = pbch::qpsk_llr(zq);
  const auto c = seq3gpp::gold(static_cast<uint32_t>(sf * 512 + pci), llr.size());
  for (size_t q = 0; q < llr.size(); ++q) llr[q] = llr[q] * (1.0 - 2.0 * c[q]);
  return {llr, static_cast<int>(Mq / 9)};
}

std::optional<DciCand> search_dci(const dvec& llr, int n_cce, int n_rb, const std::string& duplex, uint32_t rnti) {
  const auto [s1a, s1c] = dci_sizes(n_rb, duplex);
  const std::vector<std::vector<std::pair<std::string, int>>> passes = {
      {{"1A", s1a}, {"1C", s1c}},
      {{"1A", s1a - 2}, {"1A", s1a - 1}, {"1A", s1a + 1}, {"1A", s1a + 2}, {"1C", s1c - 1}, {"1C", s1c + 1}}};
  const Bits mask = pbch::int_to_bits(rnti, 16);
  std::vector<std::pair<int, int>> cands;
  for (const auto& [L, ncand] : {std::make_pair(4, 4), std::make_pair(8, 2)}) {
    const int nc = n_cce / L;
    for (int m = 0; m < std::min(ncand, nc); ++m) cands.emplace_back(L, L * (m % nc));
  }
  std::map<std::tuple<int, int, int>, dmat> soft;
  for (const auto& sizes : passes)
    for (const auto& [L, cce] : cands) {
      const size_t a0 = std::min(llr.size(), static_cast<size_t>(72 * cce));
      const size_t a1 = std::min(llr.size(), static_cast<size_t>(72 * (cce + L)));
      for (const auto& [fmt, A] : sizes) {
        const auto key = std::make_tuple(L, cce, A);
        auto it = soft.find(key);
        if (it == soft.end()) it = soft.emplace(key, pbch::cc_rate_recover(llr.data() + a0, a1 - a0, A + 16)).first;
        const dmat& d3 = it->second;
        const Bits a = pbch::viterbi_tb(d3);
        const Bits crc = pbch::crc_bits(a.data(), A, "16");
        bool ok = true;
        for (int i = 0; i < 16 && ok; ++i) ok = (crc[i] ^ mask[i]) == a[A + i];
        if (ok) {
          const auto enc = pbch::cc_encode(a);
          size_t agree = 0;
          for (size_t i = 0; i < d3.data.size(); ++i) {
            const double v = d3.data[i];
            const double sg = v > 0 ? 1.0 : v < 0 ? -1.0 : 0.0;
            if (sg == 1.0 - 2.0 * enc.data[i]) ++agree;
          }
          DciCand out;
          out.fmt = fmt;
          out.size = A;
          out.cce = cce;
          out.L = L;
          out.bits.assign(a.begin(), a.begin() + A);
          out.agree = static_cast<double>(agree) / static_cast<double>(d3.data.size());
          return out;
        }
      }
    }
  return std::nullopt;
}

std::vector<std::pair<int, int>> pdsch_res(const pbch::Grid& g, int sf, int n_sym_ctrl,
                                           const std::vector<int64_t>& prb0, const std::vector<int64_t>& prb1,
                                           int n_ports, int sync_excl) {
  const int pci = g.tim.pci, n_sc = g.n_sc, nsym = g.nsym, ns = nsym / 2;
  std::set<int> sync_syms;
  if (sf == 0 || sf == 5) {
    if (g.tim.duplex == "FDD") {
      sync_syms = {ns - 2, ns - 1};
    } else {
      sync_syms = {nsym - 1};
    }
  }
  const int c0 = n_sc / 2 - sync_excl / 2, c1 = n_sc / 2 + sync_excl / 2;
  std::vector<int64_t> s0(prb0), s1(prb1);
  std::sort(s0.begin(), s0.end());
  std::sort(s1.begin(), s1.end());
  std::vector<std::pair<int, int>> out;
  for (int l = n_sym_ctrl; l < nsym; ++l) {
    const auto& prbs = l < ns ? s0 : s1;
    const int lsl = l % ns;
    const bool has_crs = lsl == 0 || lsl == ns - 3 || (n_ports == 4 && lsl == 1);
    const int v = lsl == 0 ? 0 : 3;
    for (int64_t p : prbs)
      for (int64_t k = 12 * p; k < 12 * p + 12; ++k) {
        if (has_crs) {
          if (n_ports == 1) {
            if (pymod(k - (v + pci) % 6, 6) == 0) continue;
          } else if (pymod(k - pci, 3) == 0) {
            continue;
          }
        }
        if (sync_syms.count(l) && !(k < c0 || k >= c1)) continue;
        out.emplace_back(l, static_cast<int>(k));
      }
  }
  return out;
}

int sib1_rv(int sfn) {
  const int k = (sfn / 2) % 4;
  return static_cast<int>(std::ceil(1.5 * k)) % 4;
}

namespace {

std::string payload_hex(const Bits& b, size_t off, int tbs) {
  const int pad = (4 - tbs % 4) % 4;
  std::string s;
  int v = 0, nb = pad;
  for (int i = 0; i < tbs; ++i) {
    v = (v << 1) | b[off + i];
    if (++nb == 4) {
      s += "0123456789abcdef"[v];
      v = 0;
      nb = 0;
    }
  }
  return s;
}

bool crc24_ok(const Bits& bits, int F, int tbs) {
  const Bits c = pbch::crc_bits(bits.data() + F, tbs, "24A");
  for (int i = 0; i < 24; ++i)
    if (c[i] != bits[F + tbs + i]) return false;
  return true;
}

}  // namespace

Sib1Result decode_sib1(const Channelizer& ch, const Cell& cell, const pbch::Mib& mib, const pbch::Grid* grid6,
                       const pbch::CellTiming* timing, const RawIq* iq) {
  const auto t0 = Clock::now();
  Sib1Result res;
  const int n_rb = mib.dl_bandwidth_n_rb, n_ports = mib.n_ports;
  if (n_rb == 0) throw std::invalid_argument("unsupported operand type(s) for *: 'int' and 'NoneType'");
  auto t = Clock::now();
  pbch::Grid g = (iq != nullptr && grid6 != nullptr)
                     ? pbch::front_end_raw(iq->x, iq->fs, iq->fc, cell, n_rb, grid6->tim, {0, 5})
                     : pbch::front_end(ch, cell, n_rb, timing, {0, 5});
  res.t_fe_ms = ms_since(t);
  const auto& tim = g.tim;
  const int sfn_f0 =
      static_cast<int>(pymod(mib.sfn - (mib.frame_index + (grid6 != nullptr ? grid6->f0 : g.f0)), 1024));
  res.n_rb = n_rb;
  res.n_ports = n_ports;
  res.notes = tim.notes;
  for (const auto& [fi, sf] : g.subframes({5})) {
    const int sfn = static_cast<int>(pymod(sfn_f0 + g.f0 + fi, 1024));
    if (sfn % 2) continue;
    res.occasions.emplace_back();
    Occasion& oc = res.occasions.back();
    Json& occ = oc.f;
    occ["sfn"] = sfn;
    occ["frame_index"] = fi;
    t = Clock::now();
    std::vector<cfmat> Hs;
    for (int p = 0; p < n_ports; ++p) Hs.push_back(g.channel(fi, sf, p));
    occ["crs_snr_db"] = py_round(g.crs_snr_db(fi, sf), 1);
    res.t_chest_ms += ms_since(t);
    t = Clock::now();
    const CfiOut cf_ = cfi(g, fi, sf, Hs, n_ports);
    occ["cfi"] = cf_.cfi;
    occ["cfi_margin"] = py_round(cf_.margin, 3);
    res.t_pcfich_ms += ms_since(t);
    const int n_sym = cf_.cfi + (n_rb <= 10 ? 1 : 0);
    const std::vector<int> mis = tim.duplex == "FDD" ? std::vector<int>{1} : std::vector<int>{0, 1, 2};
    t = Clock::now();
    std::optional<DciCand> dci;
    for (int mi : mis) {
      const auto ph = mi ? phich_regs(n_rb, tim.pci, mib.phich_resource, mib.phich_duration, tim.cp, n_ports, mi)
                         : std::vector<std::pair<int, int>>{};
      const auto [llr, n_cce] = pdcch_llr(g, fi, sf, Hs, n_ports, n_sym, ph);
      dci = search_dci(llr, n_cce, n_rb, tim.duplex);
      if (dci) {
        occ["phich_mi"] = mi;
        occ["n_cce"] = n_cce;
        break;
      }
    }
    res.t_pdcch_ms += ms_since(t);
    if (!dci) {
      occ["fail"] = "PDCCH: no DCI with SI-RNTI CRC in the common search space";
      continue;
    }
    Json f = dci->fmt == "1A" ? parse_1a(dci->bits, n_rb, tim.duplex) : parse_1c(dci->bits, n_rb);
    f["cce"] = dci->cce;
    f["aggregation"] = dci->L;
    f["size"] = dci->size;
    f["dci_agreement"] = py_round(dci->agree, 3);
    occ["dci"] = f;
    if (!f["ok"].get<bool>()) {
      occ["fail"] = "DCI: fields inconsistent";
      continue;
    }
    const int64_t vs = f["vrb_start"].get<int64_t>(), nv = f["n_vrb"].get<int64_t>();
    std::vector<int64_t> vr;
    for (int64_t v = vs; v < vs + nv; ++v) vr.push_back(v);
    const auto [p0, p1] = vrb_to_prb(vr, n_rb, f["distributed"].get<int>(), f["gap2"].get<bool>());
    occ["prb_slot0"] = p0;
    occ["prb_slot1"] = p1;
    const int tbs = f["tbs"].get<int>();
    const int rv = f["rv"].is_null() ? sib1_rv(sfn) : f["rv"].get<int>();
    occ["tbs"] = tbs;
    occ["rv"] = rv;
    const auto [K, F] = code_block_params(tbs);
    t = Clock::now();
    bool overlap = false;
    {
      const int lo = n_rb / 2 - 3 - (n_rb % 2), hi = n_rb / 2 + 4;
      for (const auto* pv : {&p0, &p1})
        for (int64_t p : *pv) overlap = overlap || (p >= lo && p < hi);
    }
    struct Variant {
      int excl, smooth;
      bool est;
    };
    std::vector<Variant> variants = {{72, 0, false}, {72, 0, true}, {72, 4, true}};
    if (overlap) variants.push_back({62, 0, false});
    TurboOut to;
    int excl = 72;
    int64_t G = 0;
    for (const auto& var : variants) {
      excl = var.excl;
      std::vector<cfmat> Hv_own;
      if (var.est)
        for (int p = 0; p < n_ports; ++p) Hv_own.push_back(g.channel(fi, sf, p, var.smooth, true));
      const std::vector<cfmat>& Hv = var.est ? Hv_own : Hs;
      const auto re = pdsch_res(g, sf, n_sym, p0, p1, n_ports, excl);
      const size_t nre = re.size();
      cdvec z;
      const size_t blk = n_ports == 2 ? 2 : 4;
      if (n_ports > 1 && nre % blk) {
        const size_t pad = blk - nre % blk;
        cdvec r(nre + pad, cd(0, 0));
        std::vector<cdvec> Hm(n_ports, cdvec(nre + pad, cd(1, 0)));
        for (size_t i = 0; i < nre; ++i) {
          const cf y = g.Yp(fi, sf, re[i].first)[re[i].second];
          r[i] = cd(y.real(), y.imag());
          for (int p = 0; p < n_ports; ++p) {
            const cf h = Hv[p](re[i].first, re[i].second);
            Hm[p][i] = cd(h.real(), h.imag());
          }
        }
        z = pbch::td_combine(r, Hm);
      } else {
        cfvec r(nre);
        std::vector<cfvec> Hm(n_ports, cfvec(nre));
        for (size_t i = 0; i < nre; ++i) {
          r[i] = g.Yp(fi, sf, re[i].first)[re[i].second];
          for (int p = 0; p < n_ports; ++p) Hm[p][i] = Hv[p](re[i].first, re[i].second);
        }
        z = pbch::td_combine(r, Hm);
      }
      z.resize(nre);
      dvec llr = pbch::qpsk_llr(z);
      G = static_cast<int64_t>(llr.size());
      const uint32_t cinit = (kSiRnti << 14) + (static_cast<uint32_t>(sf) << 9) + static_cast<uint32_t>(tim.pci);
      const auto c = seq3gpp::gold(cinit, llr.size());
      dvec ab(llr.size());
      for (size_t i = 0; i < llr.size(); ++i) {
        llr[i] = llr[i] * (1.0 - 2.0 * c[i]);
        ab[i] = std::fabs(llr[i]);
      }
      const double sc = np::mean(ab) + 1e-30;
      for (auto& v : llr) v /= sc;
      const auto idx = turbo_rm_index(K, G, rv, F);
      dmat d(3, K + 4, 0.0);
      for (int64_t i = 0; i < G; ++i) d.data[idx[i]] += llr[i];
      oc.soft.push_back(d);
      const int64_t nb = 3 * K + 12 - 2 * F;
      if (G > nb) {
        dvec pr(G - nb), apr(G - nb);
        for (int64_t i = 0; i < G - nb; ++i) {
          pr[i] = llr[i] * llr[i + nb];
          apr[i] = std::fabs(pr[i]);
        }
        occ["repeat_corr"] =
            py_round(np::pairwise_sum(pr.data(), pr.size()) / (np::pairwise_sum(apr.data(), apr.size()) + 1e-30), 3);
      }
      dmat d2 = d;
      for (auto& v : d2.data) v *= 2.0;
      to = turbo_decode(d2, K, F, 8, [&](const Bits& b) { return crc24_ok(b, F, tbs); });
      if (to.crc_ok) {
        occ["estimator"] = !var.est ? std::string("default") : "smooth " + std::to_string(var.smooth);
        break;
      }
    }
    res.t_pdsch_ms += ms_since(t);
    occ["G_bits"] = G;
    occ["K"] = K;
    occ["F"] = F;
    occ["turbo_iterations"] = to.iterations;
    occ["sync_excl"] = excl;
    occ["crc24a_ok"] = to.crc_ok;
    if (to.crc_ok) {
      occ["payload_hex"] = payload_hex(to.bits, F, tbs);
      try {
        occ["sib1"] = parse_sib1(Bits(to.bits.begin() + F, to.bits.begin() + F + tbs));
      } catch (const std::exception& e) {
        occ["sib1_error"] = e.what();
      }
    } else {
      occ["fail"] = "PDSCH: turbo/CRC-24A failed";
    }
  }
  // soft combining across occasions with the same DCI allocation (different RVs) when none decoded alone
  bool any_ok = false;
  for (const auto& o : res.occasions) any_ok = any_ok || (o.f.contains("crc24a_ok") && o.f["crc24a_ok"].get<bool>());
  if (!any_ok) {
    std::vector<const Occasion*> cand;
    for (const auto& o : res.occasions)
      if (!o.soft.empty() && o.f.contains("tbs") && o.f["tbs"].get<int>() != 0) cand.push_back(&o);
    std::set<int> tbss;
    for (const auto* o : cand) tbss.insert(o->f["tbs"].get<int>());
    if (cand.size() >= 2 && tbss.size() == 1) {
      const int tbs = cand[0]->f["tbs"].get<int>();
      const auto [K, F] = code_block_params(tbs);
      dmat d = cand[0]->soft[0];
      for (size_t i = 1; i < cand.size(); ++i)
        for (size_t q = 0; q < d.data.size(); ++q) d.data[q] += cand[i]->soft[0].data[q];
      for (auto& v : d.data) v *= 2.0;
      const TurboOut to = turbo_decode(d, K, F, 8, [&](const Bits& b) { return crc24_ok(b, F, tbs); });
      Json cmb = Json::object();
      cmb["n"] = cand.size();
      cmb["crc24a_ok"] = to.crc_ok;
      cmb["iterations"] = to.iterations;
      if (to.crc_ok) cmb["sib1"] = parse_sib1(Bits(to.bits.begin() + F, to.bits.begin() + F + tbs));
      res.combined = cmb;
    }
  }
  for (auto& o : res.occasions) o.soft.clear();
  res.t_total_ms = ms_since(t0);
  for (const auto& o : res.occasions)
    if (o.f.contains("sib1") && !o.f["sib1"].empty()) {
      res.sib1 = o.f["sib1"];
      break;
    }
  if (!res.sib1 && res.combined && res.combined->contains("sib1")) res.sib1 = (*res.combined)["sib1"];
  return res;
}

}  // namespace si::rx::lte::sib1
