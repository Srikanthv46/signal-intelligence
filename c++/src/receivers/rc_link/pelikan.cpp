// python receivers/rc_link/pelikan.py (see there for the PHY and the packet formats).
#include "receivers/rc_link/pelikan.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <tuple>

#include "receivers/rc_link/sik.hpp"

namespace si::rx::rc_link::pelikan {
namespace {
constexpr int kChMid = 512, kChMax = 871;

unsigned sum8(const std::vector<uint8_t>& b, size_t n) {
  unsigned s = 0;
  for (size_t i = 0; i < n; ++i) s += b[i];
  return s & 0xFF;
}
std::string hexs(const uint8_t* p, size_t n) {
  std::string s;
  char b[3];
  for (size_t i = 0; i < n; ++i) std::snprintf(b, sizeof b, "%02x", p[i]), s += b;
  return s;
}
double pct(int v) { return py_round(static_cast<double>(v - kChMid) / (kChMax - kChMid) * 100.0, 1); }

// python _find_id(bits): [(pos after the ID code, inverted, bit errors)]
std::vector<std::tuple<size_t, bool, int>> find_id(const std::vector<uint8_t>& bits) {
  std::vector<std::tuple<size_t, bool, int>> hits;
  if (bits.size() < 40) return hits;
  const size_t n = bits.size() - 32 + 1;
  std::vector<int> c(n);
  for (size_t p = 0; p < n; ++p) {
    int v = 0;
    for (int i = 0; i < 32; ++i) {
      const int pat = ((kIdCode >> (31 - i)) & 1) ? 1 : -1;
      v += (bits[p + i] ? 1 : -1) * pat;
    }
    c[p] = v;
  }
  for (bool inv : {false, true})
    for (size_t p = 0; p < n; ++p) {
      const int cc = inv ? -c[p] : c[p];
      if (cc < 32 - 2 * kIdMaxErr || p < 8) continue;
      int tr = 0;
      for (size_t i = p - 8; i + 1 < p; ++i) tr += bits[i] != bits[i + 1];
      if (tr >= 6) hits.emplace_back(p + 32, inv, (32 - cc) / 2);
    }
  return hits;
}
}  // namespace

Json parse(const std::vector<uint8_t>& raw) {
  const auto& p = raw;
  if (p.size() >= 15 && p[0] == 0x15 && p[8] == sum8(p, 8) && p[14] == sum8(p, 14) && (p[9] == 0x00 || p[9] == 0xAA)) {
    const int first = p[9] == 0xAA ? 5 : 1;
    Json ch = Json::object(), pc = Json::object();
    for (int i = 0; i < 4; ++i) {
      const int v = p[2 + i] | ((p[6] >> (6 - 2 * i)) & 3) << 8;
      ch["ch" + std::to_string(first + i)] = v;
      pc["ch" + std::to_string(first + i)] = pct(v);
    }
    const uint8_t id[4] = {p[1], p[7], p[12], p[13]};
    Json o = Json::object();
    o["protocol"] = "Pelikan RC (A7105)";
    o["variant"] = "Pro / Lite";
    o["packet_name"] = "channels";
    o["tx_id"] = hexs(id, 4);
    o["channel_group"] = std::to_string(first) + "-" + std::to_string(first + 3);
    o["channels"] = ch;
    o["channels_pct"] = pc;
    o["hop_index"] = p[10];
    o["packet_counter"] = p[11];
    o["packet_hex"] = hexs(p.data(), 15);
    o["checksum"] = "sum(bytes 0-7) and sum(bytes 0-13) ok";
    return o;
  }
  if (p.size() >= 14 && p[0] == 0x11 && p[13] == sum8(p, 13)) {
    Json ch = Json::object();
    const int v[3] = {p[2] << 9 | p[3] << 1, p[5] << 9 | p[6] << 1, p[7] << 9 | p[8] << 1};
    for (int i = 0; i < 3; ++i) ch["ch" + std::to_string(i + 1)] = v[i] & 0xFFFF;
    const uint8_t id[4] = {p[1], p[4], p[11], p[12]};
    Json o = Json::object();
    o["protocol"] = "Pelikan RC (A7105)";
    o["variant"] = "SCX24";
    o["packet_name"] = "channels";
    o["tx_id"] = hexs(id, 4);
    o["channels"] = ch;
    o["hop_index"] = p[9];
    o["packet_counter"] = p[10];
    o["packet_hex"] = hexs(p.data(), 14);
    o["checksum"] = "sum(bytes 0-12) ok";
    return o;
  }
  if (p.size() >= 10 && p[0] == 0x15 && (p[1] == 0x04 || p[1] == 0x65) && p[8] == 0x55 && p[9] == sum8(p, 9)) {
    Json o = Json::object();
    o["protocol"] = "Pelikan RC (A7105)";
    o["variant"] = p[1] == 0x65 ? "SCX24" : p[6] == 0x05 ? "Pro" : p[6] == 0x03 ? "Lite" : "Pro / Lite";
    o["packet_name"] = "bind";
    o["tx_id"] = hexs(p.data() + 2, 4);
    o["packet_hex"] = hexs(p.data(), 10);
    o["checksum"] = "sum(bytes 0-8) ok";
    return o;
  }
  return nullptr;
}

Json try_decode(const cfvec& y, double ofs, std::optional<double> f_hz) {
  for (const auto& [ph, bits] : sik::demod_bits_mid(y, ofs, kRate)) {
    auto hits = find_id(bits);
    std::stable_sort(hits.begin(), hits.end(),
                     [](const auto& a, const auto& b) { return std::get<2>(a) < std::get<2>(b); });
    for (const auto& [pos, inv, err] : hits) {
      const size_t m = std::min(bits.size() - std::min(bits.size(), pos), static_cast<size_t>(8 * kMaxLen));
      if (m < 80) continue;
      std::vector<uint8_t> raw(m / 8);
      for (size_t k = 0; k < raw.size(); ++k) {
        unsigned v = 0;
        for (int i = 0; i < 8; ++i) v = (v << 1) | (inv ? 1 - bits[pos + 8 * k + i] : bits[pos + 8 * k + i]);
        raw[k] = static_cast<uint8_t>(v);
      }
      Json d = parse(raw);
      if (!d.is_object()) continue;
      char id[16];
      std::snprintf(id, sizeof id, "0x%08X", kIdCode);
      d["id_code"] = id;
      d["id_bit_errors"] = err;
      d["polarity_inverted"] = inv;
      d["crc_ok"] = true;
      d["role"] = "control";
      d["role_certainty"] = "high";
      d["role_basis"] = "channel / bind packet: only the transmitter sends it (the Pelikan link is one-way)";
      if (f_hz) d["a7105_channel"] = static_cast<int64_t>(std::nearbyint((*f_hz - kF0) / kStep));
      return d;
    }
  }
  return nullptr;
}

}  // namespace si::rx::rc_link::pelikan
