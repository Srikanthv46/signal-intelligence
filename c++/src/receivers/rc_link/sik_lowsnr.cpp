// SiK packets at low SNR (python receivers/rc_link/sik_lowsnr.py; see the header).
#include "receivers/rc_link/sik_lowsnr.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <cstdio>
#include <map>
#include <mutex>
#include <numeric>
#include <string>

#include "core/fft.hpp"
#include "core/mavlink.hpp"
#include "core/npcompat.hpp"
#include "receivers/rc_link/sik.hpp"

namespace si::rx::rc_link::sik_lowsnr {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kSyncMin = 0.45;         // mean soft agreement with the 32 known bits (noise: sd ~ 0.1)
constexpr double kHwOnlySyncMin = 0.58;   // a packet only the radio CRC verifies: sync above any noise sync
constexpr int kChaseFrameBits = 12;       // Chase per failing MAVLink frame: 2^12 patterns
constexpr int kGolayChase = 5;            // Chase-II flips per Golay word
constexpr double kW90Ratio = 0.68;        // 90 % power width / (2 dev + rate)

const std::map<double, int>& rate_reg() {
  static const std::map<double, int> m = {{2e3, 0x1062},  {4e3, 0x20C5},  {8e3, 0x4189},  {16e3, 0x8312},
                                          {19e3, 0x9BA6}, {24e3, 0xC49C}, {32e3, 0x0831}, {48e3, 0x0C4A},
                                          {64e3, 0x1062}, {96e3, 0x1893}, {128e3, 0x20C5}, {192e3, 0x3127},
                                          {250e3, 0x4000}};
  return m;
}
const std::map<double, int>& dev_reg() {
  static const std::map<double, int> m = {{2e3, 0x03},  {4e3, 0x06},  {8e3, 0x0D},  {16e3, 0x1A}, {19e3, 0x1E},
                                          {24e3, 0x26}, {32e3, 0x33}, {48e3, 0x4D}, {64e3, 0x66}, {96e3, 0x9A},
                                          {128e3, 0xCD}, {192e3, 0xFE}, {250e3, 0xFE}};
  return m;
}

const std::array<int, 32>& sync_bits() {
  static const std::array<int, 32> b = [] {
    std::array<int, 32> a{};
    for (int i = 0; i < 16; ++i) a[i] = (i % 2 == 0) ? 1 : 0;
    for (int i = 0; i < 16; ++i) a[16 + i] = (0x2DD4 >> (15 - i)) & 1;
    return a;
  }();
  return b;
}

// ---------------------------------------------------------------- CRCs
std::array<uint16_t, 256> make_tab(int poly, bool refl) {
  std::array<uint16_t, 256> t{};
  for (int i = 0; i < 256; ++i) {
    int c = refl ? i : i << 8;
    for (int k = 0; k < 8; ++k) {
      if (refl)
        c = (c & 1) ? (c >> 1) ^ poly : c >> 1;
      else
        c = (c & 0x8000) ? ((c << 1) ^ poly) & 0xFFFF : (c << 1) & 0xFFFF;
    }
    t[i] = static_cast<uint16_t>(c);
  }
  return t;
}
int crc_ibm(const uint8_t* d, size_t n, int init, bool refl) {
  static const auto tm = make_tab(0x8005, false), tr = make_tab(0xA001, true);
  int c = init;
  for (size_t i = 0; i < n; ++i) {
    if (refl)
      c = (c >> 8) ^ tr[(c ^ d[i]) & 0xFF];
    else
      c = ((c << 8) & 0xFFFF) ^ tm[((c >> 8) ^ d[i]) & 0xFF];
  }
  return c;
}
struct HwVar {
  std::string name;
  int init;
  bool refl, hi_first;
};
const std::vector<HwVar>& hw_variants() {
  static const std::vector<HwVar> v = [] {
    std::vector<HwVar> o;
    for (int init : {0x0000, 0xFFFF})
      for (bool refl : {false, true})
        for (bool hi : {true, false}) {
          char b[64];
          std::snprintf(b, sizeof b, "ibm_%s_init%04x_%s", refl ? "refl" : "msb", init, hi ? "hi_first" : "lo_first");
          o.push_back({b, init, refl, hi});
        }
    return o;
  }();
  return v;
}

// ---------------------------------------------------------------- Golay (23,12), g = 0xC75
int gmod(int a) {
  for (int i = 22; i > 10; --i)
    if ((a >> i) & 1) a ^= 0xC75 << (i - 11);
  return a;
}
const std::vector<int>& g_enc() {
  static const std::vector<int> t = [] {
    std::vector<int> v(4096);
    for (int d = 0; d < 4096; ++d) v[d] = gmod(d << 11);
    return v;
  }();
  return t;
}
const std::vector<int>& g_err() {
  static const std::vector<int> t = [] {
    std::vector<int> v(2048, 0);
    // python fills weight 3, then 2, then 1 (later weights overwrite)
    for (int w = 3; w >= 1; --w) {
      std::function<void(int, int, int)> rec = [&](int start, int left, int e) {
        if (left == 0) {
          v[gmod(e)] = e;
          return;
        }
        for (int p = start; p < 23; ++p) rec(p + 1, left - 1, e | (1 << p));
      };
      rec(0, w, 0);
    }
    return v;
  }();
  return t;
}
// air-bit index (MSB first within 3 bytes) of word bit j
const std::array<int, 23>& wbit() {
  static const std::array<int, 23> a = [] {
    std::array<int, 23> w{};
    for (int j = 0; j < 8; ++j) w[j] = 7 - j;
    for (int j = 8; j < 11; ++j) w[j] = 8 + 7 - (j - 8);
    for (int i = 0; i < 5; ++i) w[11 + i] = 8 + 7 - (i + 3);
    for (int i = 5; i < 12; ++i) w[11 + i] = 16 + 7 - (i - 5);
    return w;
  }();
  return a;
}

std::vector<uint8_t> whiten_bits_sign(const std::vector<uint8_t>& w, size_t nby, std::vector<double>& sgn) {
  sgn.assign(8 * nby, 1.0);
  for (size_t b = 0; b < nby; ++b)
    for (int i = 0; i < 8; ++i) sgn[8 * b + i] = ((w[b] >> (7 - i)) & 1) ? -1.0 : 1.0;
  return {};
}

std::vector<uint8_t> pack(const std::vector<double>& soft, size_t nby, const std::vector<uint8_t>* w) {
  std::vector<uint8_t> d(nby);
  for (size_t b = 0; b < nby; ++b) {
    unsigned v = 0;
    for (int i = 0; i < 8; ++i) v = (v << 1) | (soft[8 * b + i] > 0 ? 1u : 0u);
    d[b] = static_cast<uint8_t>(v ^ (w ? (*w)[b] : 0));
  }
  return d;
}

std::string hexs(const uint8_t* p, size_t n) {
  static const char* h = "0123456789abcdef";
  std::string s;
  for (size_t i = 0; i < n; ++i) s += h[p[i] >> 4], s += h[p[i] & 15];
  return s;
}

bool crc_true(const Json& f) { return f.contains("crc_ok") && f["crc_ok"].is_boolean() && f["crc_ok"].get<bool>(); }
int n_crc_ok(const Json& frames) {
  int n = 0;
  for (const auto& f : frames) n += crc_true(f);
  return n;
}

// python mav_chain: frames when data is a chain of CRC-valid frames up to the 2-byte trailer, else null
Json mav_chain(const std::vector<uint8_t>& data) {
  if (data.size() <= 2) return nullptr;
  const Json fr = mavlink::scan(std::vector<uint8_t>(data.begin(), data.end() - 2));
  if (fr.empty()) return nullptr;
  size_t tot = 0;
  for (const auto& f : fr) {
    if (!crc_true(f)) return nullptr;
    tot += (f["version"].get<int>() == 1 ? 8 : 12) + f["len"].get<size_t>();
  }
  return tot == data.size() - 2 ? fr : Json(nullptr);
}

Json plain_check(const std::vector<uint8_t>& d, size_t L) {
  Json names = Json::array();
  if (d.size() < 5 + L) return names;
  const int hi = (d[3 + L] << 8) | d[4 + L], lo = (d[4 + L] << 8) | d[3 + L];
  for (const auto& v : hw_variants())
    if (crc_ibm(d.data(), 3 + L, v.init, v.refl) == (v.hi_first ? hi : lo)) names.push_back(v.name);
  return names;
}

Json packet_dict(const std::vector<uint8_t>& d, size_t L, const std::string& wname, const Json& names, const Json& frames,
                 int bits_corrected) {
  const uint8_t* data = d.data() + 3;
  Json o = {{"netid", (d[0] << 8) | d[1]},
            {"length", L},
            {"whitening", wname},
            {"hw_crc_variant", names.empty() ? Json(nullptr) : names},
            {"hw_crc_ok", !names.empty()},
            {"mavlink_frames", frames},
            {"mavlink_crc_ok", n_crc_ok(frames)},
            {"ecc", false},
            {"tdm_trailer_hex", L >= 2 ? Json(hexs(data + L - 2, 2)) : Json(nullptr)},
            {"data_hex", hexs(data, L)},
            {"bits_corrected", bits_corrected}};
  const Json pr = mavlink::packet_role(frames);
  for (auto it = pr.begin(); it != pr.end(); ++it) o[it.key()] = it.value();
  return o;
}

struct Fix {
  std::vector<uint8_t> fb;
  int k;
};

// python _chase_frame
std::vector<Fix> chase_frame(const std::vector<uint8_t>& fb, const double* soft_f, int hdr, int extra) {
  const size_t n = fb.size(), body_end = n - 2;
  std::vector<int> cand;
  for (int p = 0; p < static_cast<int>(8 * n); ++p)
    if (!(p < 16 || (hdr == 6 && p >= 40 && p < 48) || (hdr == 10 && p >= 56 && p < 80))) cand.push_back(p);
  std::stable_sort(cand.begin(), cand.end(), [&](int a, int b) { return std::fabs(soft_f[a]) < std::fabs(soft_f[b]); });
  if (static_cast<int>(cand.size()) > kChaseFrameBits) cand.resize(kChaseFrameBits);
  const int K = static_cast<int>(cand.size());
  const int rx = fb[n - 2] | (fb[n - 1] << 8);
  const uint8_t ex = static_cast<uint8_t>(extra);
  const int res0 = mavlink::x25(&ex, 1, mavlink::x25(fb.data() + 1, body_end - 1)) ^ rx;
  std::vector<int> con(K, 0);
  for (int j = 0; j < K; ++j) {
    const int p = cand[j];
    if (p < static_cast<int>(8 * body_end)) {
      std::vector<uint8_t> u(body_end, 0);           // message fb[1:body_end] + extra byte
      const int q = p - 8;
      u[q >> 3] = static_cast<uint8_t>(0x80 >> (q & 7));
      con[j] = mavlink::x25(u.data(), u.size(), 0);
    } else {
      const int q = p - static_cast<int>(8 * body_end);
      con[j] = (0x80 >> (q & 7)) << (q >= 8 ? 8 : 0);
    }
  }
  std::vector<std::pair<int, int>> hits;  // (weight, pattern)
  for (int pat = 1; pat < (1 << K); ++pat) {
    int r = res0;
    for (int j = 0; j < K; ++j)
      if ((pat >> j) & 1) r ^= con[j];
    if (r == 0) hits.emplace_back(__builtin_popcount(pat), pat);
  }
  std::stable_sort(hits.begin(), hits.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  std::vector<Fix> out;
  for (size_t h = 0; h < hits.size() && h < 4; ++h) {
    std::vector<uint8_t> b = fb;
    for (int j = 0; j < K; ++j)
      if ((hits[h].second >> j) & 1) b[cand[j] >> 3] ^= static_cast<uint8_t>(0x80 >> (cand[j] & 7));
    out.push_back({b, hits[h].first});
  }
  return out;
}

// python _chase_plain
Json chase_plain(const std::vector<double>& soft, const std::string& wname, const std::vector<uint8_t>& w) {
  const size_t nby = soft.size() / 8;
  const std::vector<uint8_t> d0 = pack(soft, nby, &w);
  const size_t L = d0[2];
  if (L < 10 || 5 + L > nby) return nullptr;
  std::vector<double> sgn;
  whiten_bits_sign(w, nby, sgn);
  std::vector<double> sd(8 * nby);
  for (size_t i = 0; i < 8 * nby; ++i) sd[i] = soft[i] * sgn[i];
  struct Fr {
    size_t pos, n;
    std::vector<Fix> opts;
  };
  std::vector<Fr> frames;
  size_t pos = 3;
  const size_t end = 3 + L - 2;
  while (pos < end) {
    const int stx = d0[pos];
    if ((stx != 0xFE && stx != 0xFD) || pos + 2 > end) return nullptr;
    const int hdr = stx == 0xFE ? 6 : 10;
    const size_t ln = d0[pos + 1], n = hdr + ln + 2;
    if (pos + n > end || (stx == 0xFD && (d0[pos + 2] & 0x01))) return nullptr;
    const int msgid = stx == 0xFE ? d0[pos + 5] : d0[pos + 7] | (d0[pos + 8] << 8) | (d0[pos + 9] << 16);
    const int extra = mavlink::crc_extra(msgid);
    if (extra < 0) return nullptr;
    const std::vector<uint8_t> fb(d0.begin() + static_cast<ptrdiff_t>(pos), d0.begin() + static_cast<ptrdiff_t>(pos + n));
    const uint8_t ex = static_cast<uint8_t>(extra);
    const bool ok = mavlink::x25(&ex, 1, mavlink::x25(fb.data() + 1, n - 3)) == (fb[n - 2] | (fb[n - 1] << 8));
    Fr f{pos, n, ok ? std::vector<Fix>{{fb, 0}} : chase_frame(fb, sd.data() + 8 * pos, hdr, extra)};
    if (f.opts.empty()) return nullptr;
    frames.push_back(std::move(f));
    pos += n;
  }
  if (pos != end) return nullptr;
  bool any_fix = false;
  for (const auto& f : frames) any_fix |= f.opts[0].k != 0;
  if (!any_fix) return nullptr;
  std::vector<size_t> ix(frames.size(), 0);  // itertools.product order (last index fastest)
  while (true) {
    std::vector<uint8_t> b(d0.begin(), d0.begin() + static_cast<ptrdiff_t>(5 + L));
    int k = 0;
    for (size_t i = 0; i < frames.size(); ++i) {
      const Fix& fx = frames[i].opts[ix[i]];
      std::copy(fx.fb.begin(), fx.fb.end(), b.begin() + static_cast<ptrdiff_t>(frames[i].pos));
      k += fx.k;
    }
    const Json names = plain_check(b, L);
    if (!names.empty()) {
      const Json fr = mav_chain(std::vector<uint8_t>(b.begin() + 3, b.begin() + static_cast<ptrdiff_t>(3 + L)));
      if (!fr.is_null()) return packet_dict(b, L, wname, names, fr, k);
    }
    size_t i = frames.size();
    while (i > 0) {
      --i;
      if (++ix[i] < frames[i].opts.size()) break;
      ix[i] = 0;
      if (i == 0) return nullptr;
    }
    if (frames.empty()) return nullptr;
  }
}

// python _decode_golay
Json decode_golay(const std::vector<double>& soft, const std::string& wname, const std::vector<uint8_t>& w) {
  const size_t nby = soft.size() / 8;
  if (nby < 13) return nullptr;
  std::vector<double> sgn;
  whiten_bits_sign(w, nby, sgn);
  std::vector<double> s(8 * nby);
  for (size_t i = 0; i < 8 * nby; ++i) s[i] = soft[i] * sgn[i];
  const GolayOut hd = golay_soft_decode(s.data() + 8, 96);
  const auto& hdr = hd.data;
  const int netid = hdr[0] | (hdr[1] << 8);
  const size_t L = hdr[2];
  if (hdr[5] != L || L == 0) return nullptr;
  const size_t rlen = (L + 2) / 3 * 3;
  if (1 + 12 + 2 * rlen > nby) return nullptr;
  GolayOut dd = golay_soft_decode(s.data() + 8 + 96, 16 * rlen);
  std::vector<uint8_t> data(dd.data.begin(), dd.data.begin() + static_cast<ptrdiff_t>(L));
  if (crc16_sik(data) != (hdr[3] | (hdr[4] << 8))) return nullptr;
  unsigned elen = 0;
  for (int i = 0; i < 8; ++i) elen = (elen << 1) | (s[i] > 0 ? 1u : 0u);
  const Json frames = mavlink::scan(L > 2 ? std::vector<uint8_t>(data.begin(), data.end() - 2) : data);
  Json o = {{"netid", netid},
            {"length", L},
            {"whitening", wname},
            {"ecc", true},
            {"golay_bits_corrected", hd.nfix + dd.nfix},
            {"golay_words_corrected", hd.changed + dd.changed},
            {"sik_crc_ok", true},
            {"hw_crc_ok", false},
            {"hw_crc_variant", nullptr},
            {"length_byte_ok", elen == 2 * (rlen + 6)},
            {"mavlink_frames", frames},
            {"mavlink_crc_ok", n_crc_ok(frames)},
            {"tdm_trailer_hex", L >= 2 ? Json(hexs(data.data() + L - 2, 2)) : Json(nullptr)},
            {"data_hex", hexs(data.data(), L)}};
  const Json pr = mavlink::packet_role(frames);
  for (auto it = pr.begin(); it != pr.end(); ++it) o[it.key()] = it.value();
  return o;
}

// python _frames_anywhere
Json frames_anywhere(const std::vector<double>& soft) {
  const size_t nby = soft.size() / 8;
  const std::vector<uint8_t> raw = pack(soft, nby, nullptr);
  Json best_fr;
  std::string best_w;
  std::vector<uint8_t> best_d;
  for (const auto& [wname, w] : sik::whitenings()) {
    std::vector<uint8_t> d(nby);
    for (size_t i = 0; i < nby; ++i) d[i] = raw[i] ^ (i < w.size() ? w[i] : 0);
    if (nby <= 3) continue;
    Json fr = Json::array();
    for (const auto& f : mavlink::scan(std::vector<uint8_t>(d.begin() + 3, d.end())))
      if (crc_true(f)) fr.push_back(f);
    if (!fr.empty() && (best_fr.is_null() || fr.size() > best_fr.size())) best_fr = fr, best_w = wname, best_d = d;
  }
  if (best_fr.is_null()) return nullptr;
  Json o = {{"netid", (best_d[0] << 8) | best_d[1]}, {"length", nullptr}, {"whitening", best_w}, {"hw_crc_ok", false},
            {"hw_crc_variant", nullptr}, {"mavlink_frames", best_fr}, {"mavlink_crc_ok", best_fr.size()},
            {"ecc", false}, {"frames_only", true}};
  const Json pr = mavlink::packet_role(best_fr);
  for (auto it = pr.begin(); it != pr.end(); ++it) o[it.key()] = it.value();
  return o;
}

// python _templates(h)
std::array<std::array<cd, 8>, 8> templates(double h) {
  const int fine = 64;
  const double sig = std::sqrt(std::log(2.0)) / (2 * kPi * 0.5) * fine;
  const int k0 = -static_cast<int>(5 * sig) - 1, k1 = static_cast<int>(5 * sig) + 2;
  std::vector<double> g;
  for (int k = k0; k < k1; ++k) g.push_back(std::exp(-static_cast<double>(k) * k / (2 * sig * sig)));
  const double gs = std::accumulate(g.begin(), g.end(), 0.0);
  for (auto& v : g) v /= gs;
  std::vector<double> pul(fine + g.size() - 1, 0.0);
  for (int i = 0; i < fine; ++i)
    for (size_t j = 0; j < g.size(); ++j) pul[i + j] += g[j];
  std::vector<double> P(pul.size());
  double acc = 0;
  for (size_t i = 0; i < pul.size(); ++i) acc += pul[i], P[i] = acc / fine;
  const int off = static_cast<int>(g.size()) / 2;
  std::array<std::array<cd, 8>, 8> T{};
  for (int c = 0; c < 8; ++c) {
    const int bits[3] = {(c >> 2) & 1, (c >> 1) & 1, c & 1};
    for (int i = 0; i < 8; ++i) {
      const double t = (i + 0.5) * fine / 8;
      double th = 0;
      for (int jj = 0; jj < 3; ++jj) {
        const int j = jj - 1;
        const double tau = t - j * fine + off;
        double q = tau < 0 ? 0.0 : (tau >= static_cast<double>(P.size()) ? 1.0 : P[static_cast<size_t>(tau)]);
        if (j == -1) q -= 1.0;
        th += kPi * h * (2 * bits[jj] - 1) * q;
      }
      T[c][i] = std::polar(1.0, th);
    }
  }
  return T;
}

}  // namespace

const std::vector<double> kWeakRates = {16e3, 19e3, 24e3, 32e3, 48e3, 64e3, 96e3, 128e3, 192e3, 250e3};
const std::vector<std::pair<double, double>> kBands = {{414e6, 490e6}, {849e6, 935e6}};
double dev_hz(double rate) { return 625.0 * dev_reg().at(rate); }
double exact_rate(double rate) { return rate_reg().at(rate) * 1e6 / static_cast<double>(1 << (rate < 30e3 ? 21 : 16)); }
int golay_enc_table(int v) { return g_enc()[v]; }

int crc16_sik(const std::vector<uint8_t>& d) {
  int r = 0;
  for (uint8_t b : d)
    for (int i = 7; i >= 0; --i) {
      r = (r << 1) | ((b >> i) & 1);
      if (r & 0x10000) r ^= 0x11021;
    }
  return r;
}

std::vector<uint8_t> golay_encode(const uint8_t* g3) {
  std::vector<uint8_t> o(6);
  int v = g3[0] | ((g3[1] & 0x0F) << 8), s = g_enc()[v];
  o[0] = s & 0xFF;
  o[1] = static_cast<uint8_t>(((g3[0] & 0x1F) << 3) | (s >> 8));
  o[2] = static_cast<uint8_t>(((g3[0] & 0xE0) >> 5) | ((g3[1] & 0x0F) << 3));
  v = g3[2] | ((g3[1] & 0xF0) << 4);
  s = g_enc()[v];
  o[3] = s & 0xFF;
  o[4] = static_cast<uint8_t>(((g3[2] & 0x1F) << 3) | (s >> 8));
  o[5] = static_cast<uint8_t>(((g3[2] & 0xE0) >> 5) | ((g3[1] & 0xF0) >> 1));
  return o;
}

GolayOut golay_soft_decode(const double* soft, size_t n) {
  const size_t nb = n / 48, nw = 2 * nb;
  GolayOut out;
  std::vector<int> data(nw);
  for (size_t wi = 0; wi < nw; ++wi) {
    std::array<double, 23> sw{}, rel{};
    int r = 0;
    for (int j = 0; j < 23; ++j) {
      sw[j] = soft[24 * wi + wbit()[j]];
      rel[j] = std::fabs(sw[j]);
      if (sw[j] > 0) r |= 1 << j;
    }
    std::array<int, 23> ord{};
    std::iota(ord.begin(), ord.end(), 0);
    std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return rel[a] < rel[b]; });
    int best = 0;
    double best_cost = std::numeric_limits<double>::infinity();
    for (int m = 0; m < (1 << kGolayChase); ++m) {
      int flip = 0;
      for (int k = 0; k < kGolayChase; ++k)
        if ((m >> k) & 1) flip |= 1 << ord[k];
      const int rf = r ^ flip;
      const int syn = g_enc()[(rf >> 11) & 0xFFF] ^ (rf & 0x7FF);
      const int cw = rf ^ g_err()[syn];
      const int diff = cw ^ r;
      double cost = 0;
      for (int j = 0; j < 23; ++j)
        if ((diff >> j) & 1) cost += rel[j];
      if (cost < best_cost) best_cost = cost, best = cw;
    }
    out.nfix += __builtin_popcount(best ^ r);
    out.changed += (best ^ r) != 0;
    data[wi] = (best >> 11) & 0xFFF;
  }
  for (size_t i = 0; i < nb; ++i) {
    const int v1 = data[2 * i], v2 = data[2 * i + 1];
    out.data.push_back(static_cast<uint8_t>(v1 & 0xFF));
    out.data.push_back(static_cast<uint8_t>(((v1 >> 8) & 0x0F) | ((v2 >> 4) & 0xF0)));
    out.data.push_back(static_cast<uint8_t>(v2 & 0xFF));
  }
  return out;
}

std::vector<float> tone_soft(const cfvec& y, double ofs, double rate, double dev, double cfo) {
  const size_t n = y.size();
  const size_t L = std::max<size_t>(1, static_cast<size_t>(std::llround(ofs / rate)));
  if (n < L) return {};
  std::vector<float> e[2];
  int k = 0;
  for (double f : {cfo + dev, cfo - dev}) {
    std::vector<cf> c(n + 1, cf(0, 0));
    for (size_t i = 0; i < n; ++i) {
      double ph = std::fmod((-f / ofs) * static_cast<double>(i), 1.0);
      if (ph < 0) ph += 1.0;
      const float a = static_cast<float>(2 * kPi) * static_cast<float>(ph);
      c[i + 1] = c[i] + y[i] * cf(std::cos(a), std::sin(a));
    }
    e[k].resize(n - L + 1);
    for (size_t i = 0; i + L <= n; ++i) {
      const cf d = c[i + L] - c[i];
      e[k][i] = d.real() * d.real() + d.imag() * d.imag();
    }
    ++k;
  }
  std::vector<float> out(e[0].size());
  for (size_t i = 0; i < out.size(); ++i) out[i] = (e[0][i] - e[1][i]) / (e[0][i] + e[1][i] + 1e-30f);
  return out;
}

std::vector<Sync> sync_search(const std::vector<float>& soft, double sps, int top) {
  const int K = 32;
  std::array<int64_t, 32> idx{};
  for (int k = 0; k < K; ++k) idx[k] = static_cast<int64_t>(std::nearbyint(k * sps));
  const int64_t n = static_cast<int64_t>(soft.size()) - idx[K - 1] - 1;
  if (n <= 0) return {};
  std::vector<double> c(static_cast<size_t>(n), 0.0);
  for (int k = 0; k < K; ++k) {
    const double p = sync_bits()[k] * 2 - 1;
    for (int64_t i = 0; i < n; ++i) c[i] += p * soft[idx[k] + i];
  }
  std::vector<double> a(c.size());
  for (size_t i = 0; i < c.size(); ++i) c[i] /= K, a[i] = std::fabs(c[i]);
  std::vector<Sync> out;
  const int64_t w = static_cast<int64_t>(8 * sps);
  for (int t = 0; t < top; ++t) {
    const int64_t i = std::max_element(a.begin(), a.end()) - a.begin();
    if (a[i] < kSyncMin) break;
    out.push_back({a[i], i, c[i] < 0});
    for (int64_t j = std::max<int64_t>(0, i - w); j < std::min<int64_t>(n, i + w); ++j) a[j] = 0;
  }
  return out;
}

std::vector<double> soft_bits(const std::vector<float>& soft, double start, double sps, int64_t nbits, int track) {
  std::vector<double> out(static_cast<size_t>(nbits), 0.0);
  double t = start;
  int64_t k = 0;
  const int64_t N = static_cast<int64_t>(soft.size());
  while (k < nbits) {
    const int64_t m = std::min<int64_t>(track, nbits - k);
    bool have = false;
    double bsc = 0;
    int bd = 0;
    std::vector<double> bv;
    for (int d : {-1, 0, 1}) {
      std::vector<int64_t> ii(static_cast<size_t>(m));
      for (int64_t j = 0; j < m; ++j) ii[j] = static_cast<int64_t>(std::nearbyint(t + d + j * sps));
      if (ii.back() >= N || ii[0] < 0) continue;
      std::vector<double> v(static_cast<size_t>(m));
      double sc = 0;
      for (int64_t j = 0; j < m; ++j) v[j] = soft[ii[j]], sc += std::fabs(v[j]);
      sc /= static_cast<double>(m);
      if (!have || sc > bsc) have = true, bsc = sc, bd = d, bv = std::move(v);
    }
    if (!have) {
      for (int64_t j = 0; j < m; ++j) {
        const int64_t ii = static_cast<int64_t>(std::nearbyint(t + j * sps));
        if (ii < N && ii >= 0) out[k + j] = soft[ii];
      }
      break;
    }
    for (int64_t j = 0; j < m; ++j) out[k + j] = bv[j];
    t += bd + m * sps;
    k += m;
  }
  return out;
}

std::vector<double> coherent_soft(const cfvec& y, double ofs, double rate, double dev, double cfo, double start,
                                  bool inv, const std::vector<double>& soft0, int iters, int W) {
  const double h = 2 * dev / rate;
  static std::map<long, std::array<std::array<cd, 8>, 8>> cache;
  static std::mutex mu;
  std::array<std::array<cd, 8>, 8> T;
  {
    std::lock_guard<std::mutex> lk(mu);
    const long key = std::lround(h * 1e4);
    auto it = cache.find(key);
    if (it == cache.end()) it = cache.emplace(key, templates(h)).first;
    T = it->second;
  }
  if (inv) {
    auto T2 = T;
    for (int c = 0; c < 8; ++c) T[c] = T2[7 - c];
  }
  const double sgn = inv ? -1.0 : 1.0;
  const double sps = ofs / rate;
  const int64_t nbits = static_cast<int64_t>(soft0.size());
  const double ny = static_cast<double>(y.size());
  int64_t nb = 0;
  for (int64_t k = 0; k < nbits; ++k)
    if (start + k * sps + 7.5 * sps / 8 < ny - 3) ++nb;
  if (nb < 2) return soft0;
  std::vector<int> b(static_cast<size_t>(nb));
  for (int64_t k = 0; k < nb; ++k) b[k] = soft0[k] > 0;
  auto ctx = [&](std::vector<int>& c) {
    c.resize(static_cast<size_t>(nb));
    for (int64_t k = 0; k < nb; ++k) {
      const int bp = k > 0 ? b[k - 1] : b[0], bn = k + 1 < nb ? b[k + 1] : b[nb - 1];
      c[k] = 4 * bp + 2 * b[k] + bn;
    }
  };
  double f = cfo;
  auto mix = [&](double fr) {
    cdvec r(y.size());
    for (size_t i = 0; i < y.size(); ++i)
      r[i] = cd(y[i].real(), y[i].imag()) * std::polar(1.0, -2 * kPi * fr / ofs * static_cast<double>(i));
    return r;
  };
  auto interp = [&](const cdvec& r, double dt, std::vector<std::array<cd, 8>>& R) {
    R.resize(static_cast<size_t>(nb));
    for (int64_t k = 0; k < nb; ++k)
      for (int m = 0; m < 8; ++m) {
        const double p = std::clamp(start + k * sps + (m + 0.5) * sps / 8 + dt, 0.0, ny - 2);
        const int64_t i0 = static_cast<int64_t>(std::floor(p));
        const double fr = p - static_cast<double>(i0);
        R[k][m] = r[i0] * (1 - fr) + r[i0 + 1] * fr;
      }
  };
  std::vector<int> c;
  ctx(c);
  cdvec r = mix(f);
  std::vector<std::array<cd, 8>> R;
  double best_e = -1, best_dt = 0;
  for (int s = 0; s < 13; ++s) {
    const double dt = (-1.5 + 0.25 * s) * sps / 8;
    interp(r, dt, R);
    double e = 0;
    for (int64_t k = 0; k < nb; ++k) {
      cd acc(0, 0);
      for (int m = 0; m < 8; ++m) acc += R[k][m] * std::conj(T[c[k]][m]);
      e += std::abs(acc);
    }
    if (e > best_e) best_e = e, best_dt = dt;
  }
  std::vector<double> soft;
  for (int it = 0; it < iters; ++it) {
    r = mix(f);
    interp(r, best_dt, R);
    std::vector<std::array<cd, 8>> M(static_cast<size_t>(nb));
    for (int64_t k = 0; k < nb; ++k)
      for (int cc = 0; cc < 8; ++cc) {
        cd acc(0, 0);
        for (int m = 0; m < 8; ++m) acc += R[k][m] * std::conj(T[cc][m]);
        M[k][cc] = acc;
      }
    ctx(c);
    std::vector<double> walk(static_cast<size_t>(nb), 0.0);
    double cum = 0;
    for (int64_t k = 2; k < nb; ++k) cum += 2 * b[k - 2] - 1, walk[k] = kPi * (h - 2) * cum * sgn;
    cdvec w(static_cast<size_t>(nb));
    for (int64_t k = 0; k < nb; ++k) w[k] = M[k][c[k]] * std::polar(1.0, -walk[k]);
    if (it == 0) {
      const size_t L = size_t(1) << static_cast<int>(std::ceil(std::log2(8.0 * nb)));
      const cdvec F = fft::fft(w, L);
      size_t kk = 0;
      double mx = -1;
      for (size_t i = 0; i < L; ++i)
        if (std::abs(F[i]) > mx) mx = std::abs(F[i]), kk = i;
      const double a1 = std::abs(F[(kk + L - 1) % L]), a2 = std::abs(F[kk]), a3 = std::abs(F[(kk + 1) % L]);
      const double den = a1 - 2 * a2 + a3;
      const double d = den != 0 ? 0.5 * (a1 - a3) / den : 0.0;
      double nu = std::fmod(static_cast<double>(kk) + d + L / 2.0, static_cast<double>(L));
      if (nu < 0) nu += L;
      nu = (nu - L / 2.0) / static_cast<double>(L);
      f += nu * rate;
      continue;
    }
    cdvec cs(static_cast<size_t>(nb) + 1, cd(0, 0));
    for (int64_t k = 0; k < nb; ++k) cs[k + 1] = cs[k] + w[k];
    soft.assign(static_cast<size_t>(nb), 0.0);
    for (int64_t k = 0; k < nb; ++k) {
      const int64_t lo = std::clamp<int64_t>(k - W, 0, nb), hi = std::clamp<int64_t>(k + W + 1, 0, nb);
      const double ph = std::arg(cs[hi] - cs[lo]) + walk[k];
      const cd rot = std::polar(1.0, -ph);
      const int bp = k > 0 ? b[k - 1] : b[0], bn = k + 1 < nb ? b[k + 1] : b[nb - 1];
      soft[k] = std::real(M[k][4 * bp + 2 + bn] * rot) - std::real(M[k][4 * bp + bn] * rot);
    }
    for (int64_t k = 0; k < nb; ++k) b[k] = soft[k] > 0;
  }
  double scale = 0;
  for (double v : soft) scale += std::fabs(v);
  scale = scale / static_cast<double>(soft.size()) + 1e-30;
  std::vector<double> out(soft0.size(), 0.0);
  for (int64_t k = 0; k < nb; ++k) out[k] = soft[k] / scale;
  for (size_t k = static_cast<size_t>(nb); k < soft0.size(); ++k) out[k] = soft0[k];
  return out;
}

Json decode_soft(const std::vector<double>& soft) {
  std::vector<uint8_t> hard(soft.size());
  for (size_t i = 0; i < soft.size(); ++i) hard[i] = soft[i] > 0;
  Json r = sik::decode_packet(hard, false);
  if (r.is_object() && r.value("hw_crc_ok", false)) {
    r["ecc"] = false;
    r["bits_corrected"] = 0;
    return r;
  }
  for (const auto& [wname, w] : sik::whitenings()) {
    Json g = decode_golay(soft, wname, w);
    if (!g.is_null()) return g;
  }
  for (const auto& [wname, w] : sik::whitenings()) {
    Json c = chase_plain(soft, wname, w);
    if (!c.is_null()) return c;
  }
  if (r.is_object() && r.value("mavlink_crc_ok", 0) > 0) {
    r["ecc"] = false;
    r["frames_only"] = true;
    return r;
  }
  return frames_anywhere(soft);
}

int64_t packet_bits(const Json& d) {
  if (d.value("ecc", false)) return 8 * (1 + 2 * ((d["length"].get<int64_t>() + 2) / 3 * 3 + 6));
  return 8 * (5 + (d["length"].is_null() ? 0 : d["length"].get<int64_t>()));
}

std::vector<Burst> find_bursts(const cfvec& y, double ofs, double z_min, int max_n) {
  const size_t nfft = size_t(1) << static_cast<int>(std::ceil(std::log2(ofs / 8e3)));
  const size_t T = y.size() / nfft;
  if (T < 8) return {};
  // spectrogram (Hann), fftshifted, |.|^2
  std::vector<double> han(nfft);
  for (size_t i = 0; i < nfft; ++i)
    han[i] = nfft > 1 ? 0.5 - 0.5 * std::cos(2 * kPi * static_cast<double>(i) / static_cast<double>(nfft - 1)) : 1.0;
  cfvec buf(T * nfft);
  for (size_t t = 0; t < T; ++t)
    for (size_t i = 0; i < nfft; ++i) buf[t * nfft + i] = y[t * nfft + i] * static_cast<float>(han[i]);
  fft::c2c_rows(buf.data(), T, nfft, true);
  std::vector<double> S(T * nfft);
  const size_t h = nfft / 2;
  for (size_t t = 0; t < T; ++t)
    for (size_t i = 0; i < nfft; ++i) S[t * nfft + i] = std::norm(buf[t * nfft + (i + nfft - h) % nfft]);
  std::vector<double> fl(nfft), col(T);
  for (size_t j = 0; j < nfft; ++j) {
    for (size_t t = 0; t < T; ++t) col[t] = S[t * nfft + j];
    fl[j] = np::percentile(col, 20.0) / 0.2231;
  }
  const double flm = np::median(fl) * 0.5;
  for (auto& v : fl) v = std::max(v, flm);
  std::vector<double> Q(T * nfft);
  for (size_t t = 0; t < T; ++t)
    for (size_t j = 0; j < nfft; ++j) Q[t * nfft + j] = S[t * nfft + j] / fl[j];
  const double df = ofs / static_cast<double>(nfft), dt = static_cast<double>(nfft) / ofs;
  const size_t wt = std::max<size_t>(2, static_cast<size_t>(std::llround(1e-3 / dt)));
  const size_t C = nfft + 1;
  std::vector<double> cs((T + 1) * C, 0.0);
  for (size_t t = 0; t < T; ++t)
    for (size_t j = 0; j < nfft; ++j)
      cs[(t + 1) * C + j + 1] = Q[t * nfft + j] + cs[t * C + j + 1] + cs[(t + 1) * C + j] - cs[t * C + j];
  struct Map {
    double r;
    size_t wf, rows, cols;
    std::vector<double> z;
  };
  std::vector<Map> maps;
  for (double r : kWeakRates) {
    const size_t wf = std::max<size_t>(1, static_cast<size_t>(std::llround(kW90Ratio * (2 * dev_hz(r) + r) / df)));
    if (wf >= nfft / 2) continue;
    Map m{r, wf, T + 1 - wt, C - wf, {}};
    m.z.resize(m.rows * m.cols);
    const double sc = std::sqrt(static_cast<double>(wt * wf));
    for (size_t i = 0; i < m.rows; ++i)
      for (size_t j = 0; j < m.cols; ++j) {
        const double v = (cs[(i + wt) * C + j + wf] - cs[i * C + j + wf] - cs[(i + wt) * C + j] + cs[i * C + j]) /
                         static_cast<double>(wt * wf);
        m.z[i * m.cols + j] = (v - 1) * sc;
      }
    maps.push_back(std::move(m));
  }
  // found regions masked without copying the maps (python _Masked): per map the masked rectangles and the row
  // maxima, refreshed on masked rows only; a search step is an argmax over rows
  struct Rect {
    int64_t r0, r1, c0, c1;
  };
  constexpr double kNegInf = -std::numeric_limits<double>::infinity();
  std::vector<std::vector<Rect>> rects(maps.size());
  std::vector<std::vector<double>> rowmax(maps.size());
  std::vector<double> rowbuf;
  auto row = [&](size_t q, int64_t i) -> const double* {
    const Map& m = maps[q];
    const double* r = m.z.data() + i * static_cast<int64_t>(m.cols);
    bool any = false;
    for (const auto& rc : rects[q]) any |= rc.r0 <= i && i < rc.r1 && rc.c0 < rc.c1;
    if (!any) return r;
    rowbuf.assign(r, r + m.cols);
    for (const auto& rc : rects[q])
      if (rc.r0 <= i && i < rc.r1)
        for (int64_t j = rc.c0; j < std::min<int64_t>(rc.c1, m.cols); ++j) rowbuf[j] = kNegInf;
    return rowbuf.data();
  };
  for (size_t q = 0; q < maps.size(); ++q) {
    rowmax[q].resize(maps[q].rows);
    for (size_t i = 0; i < maps[q].rows; ++i) {
      const double* r = maps[q].z.data() + i * maps[q].cols;
      rowmax[q][i] = *std::max_element(r, r + maps[q].cols);
    }
  }
  auto mask = [&](int64_t ta, int64_t tb, int64_t fa, int64_t fb) {
    for (size_t q = 0; q < maps.size(); ++q) {
      const Map& m = maps[q];
      const int64_t r0 = std::max<int64_t>(0, ta - static_cast<int64_t>(wt));
      rects[q].push_back({r0, tb, std::max<int64_t>(0, fa - static_cast<int64_t>(m.wf)), std::max<int64_t>(0, fb)});
      for (int64_t i = r0; i < std::min<int64_t>(tb, m.rows); ++i) {
        const double* r = row(q, i);
        rowmax[q][i] = *std::max_element(r, r + m.cols);
      }
    }
  };
  const double rmax = kWeakRates.back();
  std::vector<Burst> out;
  for (int it = 0; it < max_n; ++it) {
    double bz = -std::numeric_limits<double>::infinity();
    size_t bq = 0, bi = 0;
    bool have = false;
    for (size_t q = 0; q < maps.size(); ++q) {
      if (maps[q].rows == 0) continue;
      const auto ti = static_cast<int64_t>(std::max_element(rowmax[q].begin(), rowmax[q].end()) - rowmax[q].begin());
      const double* r = row(q, ti);   // first row holding the max, then its first column (numpy flat argmax)
      const auto j = static_cast<size_t>(std::max_element(r, r + maps[q].cols) - r);
      if (!have || rowmax[q][ti] > bz)
        have = true, bz = rowmax[q][ti], bq = q, bi = static_cast<size_t>(ti) * maps[q].cols + j;
    }
    if (!have || bz < z_min) break;
    const Map& m = maps[bq];
    const int64_t ti = static_cast<int64_t>(bi / m.cols), fi = static_cast<int64_t>(bi % m.cols);
    int64_t a = ti, b = ti;
    while (a > 0 && m.z[(a - 1) * m.cols + fi] > 3.0) --a;
    while (b + 1 < static_cast<int64_t>(m.rows) && m.z[(b + 1) * m.cols + fi] > 3.0) ++b;
    const int64_t half = static_cast<int64_t>(1.5 * (2 * dev_hz(rmax) + rmax) / df);
    const int64_t wf = static_cast<int64_t>(m.wf);
    const int64_t j0 = std::max<int64_t>(0, fi + wf / 2 - half), j1 = std::min<int64_t>(nfft, fi + wf / 2 + half);
    const int64_t nfr = b + static_cast<int64_t>(wt) - a;
    const int64_t np_ = j1 - j0;
    std::vector<double> mean(static_cast<size_t>(np_), 0.0), p(static_cast<size_t>(np_), 0.0);
    for (int64_t t = a; t < b + static_cast<int64_t>(wt); ++t)
      for (int64_t j = 0; j < np_; ++j) mean[j] += Q[t * nfft + j0 + j];
    for (auto& v : mean) v /= static_cast<double>(nfr);
    double psum = 0;
    for (int64_t j = 0; j < np_; ++j) {
      const double s3 = ((j > 0 ? mean[j - 1] : 0.0) + mean[j] + (j + 1 < np_ ? mean[j + 1] : 0.0)) / 3.0;
      p[j] = std::max(0.0, s3 - 1 - 3 / std::sqrt(3.0 * nfr));
      psum += p[j];
    }
    if (psum <= 0) {
      mask(a, b + wt, fi, fi + wf);
      continue;
    }
    int64_t lo = np_, hi = np_;
    double acc = 0;
    for (int64_t j = 0; j < np_; ++j) {
      acc += p[j];
      const double c = acc / psum;
      if (lo == np_ && c >= 0.05) lo = j;
      if (hi == np_ && c >= 0.95) hi = j;
    }
    const double w90 = static_cast<double>(hi - lo) * df;
    const double cen = static_cast<double>(j0) + (lo + hi) / 2.0;
    std::vector<double> ranked = kWeakRates;
    std::stable_sort(ranked.begin(), ranked.end(), [&](double q1, double q2) {
      auto key = [&](double q) { return std::fabs(std::log(kW90Ratio * (2 * dev_hz(q) + q) / std::max(w90, df))); };
      return key(q1) < key(q2);
    });
    ranked.resize(std::min<size_t>(3, ranked.size()));
    const double fo = (cen - nfft / 2.0) * df, t0 = a * dt, t1 = (b + static_cast<double>(wt)) * dt;
    bool dup = false;
    for (const auto& o : out)
      if (std::fabs(fo - o.f_off) < 0.5 * wf * df && t0 < o.t1 && t1 > o.t0) dup = true;
    if (!dup) out.push_back({bz, fo, t0, t1, ranked});
    mask(a, b + wt, static_cast<int64_t>(j0 + lo - wf / 2.0), static_cast<int64_t>(j0 + hi + wf / 2.0));
  }
  return out;
}

std::optional<Weak> try_weak(const cfvec& y, double ofs, double rate, int64_t sync_end) {
  const double dev = dev_hz(rate), er = exact_rate(rate), sps = ofs / er;
  // python try_weak(sync_end): the tone filter over the sync search span only; over the whole slice for a candidate
  // that is decoded (a sample's value does not depend on the span)
  const size_t span = sync_end < 0 ? y.size()
                                   : std::min(y.size(), static_cast<size_t>(static_cast<int64_t>(
                                                            static_cast<double>(sync_end) + 34 * sps) + 2));
  const cfvec ys(y.begin(), y.begin() + static_cast<ptrdiff_t>(span));
  struct Cand {
    double sc;
    int64_t i;
    bool inv;
    double cfo;
    size_t si;
  };
  std::vector<std::vector<float>> softs;
  std::vector<Cand> cands;
  for (int g = 0; g < 5; ++g) {
    const double cfo = (-0.25 + 0.125 * g) * rate;
    const std::vector<float> ss = tone_soft(ys, ofs, er, dev, cfo);
    softs.emplace_back();
    for (const auto& s : sync_search(ss, sps)) cands.push_back({s.score, s.index, s.inv, cfo, softs.size() - 1});
  }
  std::stable_sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.sc > b.sc; });
  std::vector<int64_t> tried;
  for (size_t ci = 0; ci < cands.size() && ci < 6; ++ci) {
    const Cand& c = cands[ci];
    bool near = false;
    for (int64_t j : tried) near |= std::fabs(static_cast<double>(c.i - j)) < 4 * sps;
    if (near) continue;
    tried.push_back(c.i);
    if (softs[c.si].empty()) softs[c.si] = tone_soft(y, ofs, er, dev, c.cfo);
    const std::vector<float>& soft = softs[c.si];
    const double start = static_cast<double>(c.i) + 32 * sps;
    const int64_t nbits = static_cast<int64_t>((static_cast<double>(soft.size()) - start) / sps) - 1;
    if (nbits < 48) continue;
    std::vector<double> sb = soft_bits(soft, start, sps, std::min<int64_t>(nbits, 8 * 260));
    if (c.inv)
      for (auto& v : sb) v = -v;
    const std::vector<double> sc_ = coherent_soft(y, ofs, er, dev, c.cfo, start, c.inv, sb);
    Json d = decode_soft(sc_);
    if (d.is_null() || d.value("frames_only", false)) {
      Json d2 = decode_soft(sb);
      if (d2.is_object() && (d.is_null() || !d2.value("frames_only", false) ||
                             d2["mavlink_crc_ok"].get<int>() > d["mavlink_crc_ok"].get<int>()))
        d = d2;
    }
    if (d.is_object() && d.value("hw_crc_ok", false) && d.value("mavlink_crc_ok", 0) == 0 && c.sc < kHwOnlySyncMin)
      d = nullptr;
    if (d.is_object()) {
      d["sync"] = "0x2DD4";
      d["polarity_inverted"] = c.inv;
      d["air_rate_bps"] = rate;
      d["sync_score"] = std::round(c.sc * 1000) / 1000;
      d["cfo_hz"] = c.cfo;
      d["lowsnr"] = true;
      return Weak{d, start, c.cfo};
    }
  }
  return std::nullopt;
}

}  // namespace si::rx::rc_link::sik_lowsnr
