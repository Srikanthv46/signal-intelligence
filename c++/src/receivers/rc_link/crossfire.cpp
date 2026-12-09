// python receivers/rc_link/crossfire.py (see there for the sources and the packet).
#include "receivers/rc_link/crossfire.hpp"

#include <cmath>
#include <complex>
#include <cstdio>

#include "core/npcompat.hpp"
#include "core/types.hpp"
#include "receivers/rc_link/sik.hpp"

namespace si::rx::rc_link::crossfire {
namespace {
constexpr uint32_t kSync = 0x3E6B3E;
struct Grid { const char* band; double f0, step; int nmax; };
constexpr Grid kGrids[] = {{"868", 860.165e6, 260e3, 100}, {"915", 902.165e6, 260e3, 100}, {"868 CE", 863.093e6, 112e3, 50}};

std::vector<std::pair<int64_t, bool>> find_sync(const std::vector<uint8_t>& bits, int max_err = 2) {
  std::vector<std::pair<int64_t, bool>> hits;
  const int64_t n = static_cast<int64_t>(bits.size());
  if (n < 48) return hits;
  int pat[24];
  for (int i = 0; i < 24; ++i) pat[i] = ((kSync >> (23 - i)) & 1) ? 1 : -1;
  std::vector<int> c(static_cast<size_t>(n - 23));
  for (int64_t p = 0; p + 24 <= n; ++p) {
    int v = 0;
    for (int i = 0; i < 24; ++i) v += (bits[p + i] ? 1 : -1) * pat[i];
    c[static_cast<size_t>(p)] = v;
  }
  for (bool inv : {false, true})
    for (int64_t p = 0; p < static_cast<int64_t>(c.size()); ++p) {
      const int cc = inv ? -c[static_cast<size_t>(p)] : c[static_cast<size_t>(p)];
      if (cc < 24 - 2 * max_err || p < 8) continue;
      int tr = 0;
      for (int64_t j = p - 8; j + 1 < p; ++j) tr += bits[j] != bits[j + 1];
      if (tr >= 6) hits.emplace_back(p + 24, inv);
    }
  return hits;
}

std::string hexs(const std::vector<uint8_t>& v) {
  std::string s;
  char b[3];
  for (uint8_t x : v) std::snprintf(b, sizeof b, "%02x", x), s += b;
  return s;
}
}  // namespace

Json grid_channel(double f_hz, double tol_hz) {
  double best = -1;
  Json out = nullptr;
  for (const auto& g : kGrids) {
    const int64_t n = py_round_int((f_hz - g.f0) / g.step);
    if (n < 0 || n >= g.nmax) continue;
    const double err = std::fabs(f_hz - (g.f0 + static_cast<double>(n) * g.step));
    if (err > tol_hz || (best >= 0 && err >= best)) continue;
    best = err;
    const bool ce = std::string(g.band) == "868 CE", au = std::string(g.band) == "915" && n >= 50;
    const std::string link = (ce || au) ? "unknown" : (n < 50 ? "uplink" : "downlink");
    out = {{"band", g.band}, {"channel", (n < 50 || ce) ? n : n - 50}, {"link", link}};
    if (au) out["au_overlap"] = true;
  }
  return out;
}

Json length_cue(const cfvec& y, double ofs, double ph, int64_t pos) {
  const double sps = ofs / kRate;
  auto mean = [&](int b0, int b1) -> double {
    const int64_t a = static_cast<int64_t>(ph + static_cast<double>(pos + 8 * b0) * sps),
                  b = static_cast<int64_t>(ph + static_cast<double>(pos + 8 * b1) * sps);
    if (b > static_cast<int64_t>(y.size()) || b <= a) return -1.0;
    double s = 0;
    for (int64_t i = a; i < b; ++i) s += std::norm(std::complex<double>(y[static_cast<size_t>(i)]));
    return s / static_cast<double>(b - a);
  };
  const double head = mean(1, 12), tail = mean(15, 22);
  if (head <= 0 || tail < 0) return nullptr;
  const double r = tail / head;
  Json o = Json::object();
  o["bytes"] = r >= 0.5 ? Json(23) : (r <= 0.1 ? Json(13) : Json(nullptr));
  o["tail_to_head_power"] = np::round(r, 3);
  return o;
}

std::tuple<std::string, std::string, std::string> packet_role(const Json& ch, const Json& lc) {
  std::string by_ch;
  if (ch.is_object()) {
    const std::string l = ch["link"].get<std::string>();
    by_ch = l == "uplink" ? "control" : (l == "downlink" ? "telemetry" : "");
  }
  if (!lc.is_object() || lc["bytes"].is_null())
    return {"unknown", "unknown",
            "packet length not measurable (weak or cut burst); the channel alone cannot rule out RACE mode (one channel "
            "both ways)"};
  const int n = lc["bytes"].get<int>();
  const std::string ro = n == 23 ? "control" : "telemetry";
  std::string basis = std::to_string(n) + "-byte packet (" + (n == 23 ? "handset module uplink" : "receiver downlink") +
                      "), length from the burst's power after the sync (g3gg0's reverse engineering, one source)";
  if (by_ch == ro) basis += "; the channel agrees (normal mode: uplink 0-49, downlink +50)";
  else if (!by_ch.empty()) basis += "; the channel says otherwise (RACE mode keeps one channel both ways)";
  return {ro, "high", basis};
}

Json try_decode(const cfvec& y, double ofs, double f_hz) {
  const Json ch = grid_channel(f_hz);
  for (const auto& [ph, bits] : sik::demod_bits(y, ofs, kRate))
    for (const auto& [pos, inv] : find_sync(bits)) {
      const Json lc = length_cue(y, ofs, ph, pos);
      size_t nbytes = (ch.is_object() && (ch["link"] == "downlink" || ch.contains("au_overlap"))) ? 13 : 23;
      if (lc.is_object() && !lc["bytes"].is_null()) nbytes = lc["bytes"].get<size_t>();
      if (static_cast<size_t>(pos) + 8 * nbytes > bits.size()) continue;
      std::vector<uint8_t> raw(nbytes), dw(nbytes);
      for (size_t b = 0; b < nbytes; ++b) {
        unsigned v = 0;
        for (int i = 0; i < 8; ++i) v = (v << 1) | static_cast<unsigned>(bits[static_cast<size_t>(pos) + 8 * b + i] ^ (inv ? 1 : 0));
        raw[b] = static_cast<uint8_t>(v);
        dw[b] = raw[b] ^ sik::whiten_pn9_msb()[b];
      }
      Json out = Json::object();
      out["sync"] = "0x3E6B3E";
      out["polarity_inverted"] = inv;
      out["packet_bytes"] = nbytes;
      out["packet_hex"] = hexs(raw);
      out["dewhitened_hex"] = hexs(dw);
      out["crc_ok"] = nullptr;
      out["crc_note"] = "per-hop CRC init unknown: packet not verifiable (research)";
      if (ch.is_object()) out["grid"] = ch;
      const auto [ro, cert, basis] = packet_role(ch, lc);
      out["length_cue"] = lc;
      out["role"] = ro;
      out["role_certainty"] = cert;
      out["role_basis"] = basis;
      return out;
    }
  return nullptr;
}

}  // namespace si::rx::rc_link::crossfire
