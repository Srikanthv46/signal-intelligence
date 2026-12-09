// python receivers/rc_link/elrs.py (see there for the packet layouts and sources).
#include "receivers/rc_link/elrs.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <map>
#include <mutex>
#include <set>
#include <string>

#include "core/npcompat.hpp"
#include "receivers/rc_link/sik.hpp"

namespace si::rx::rc_link::elrs {
namespace {

std::array<int, 256> table(int bits, int poly) {
  std::array<int, 256> t{};
  for (int i = 0; i < 256; ++i) {
    int64_t c = static_cast<int64_t>(i) << (bits - 8);
    for (int k = 0; k < 8; ++k) c = (c & (int64_t(1) << (bits - 1))) ? ((c << 1) ^ poly) : (c << 1);
    t[i] = static_cast<int>(c & ((int64_t(1) << bits) - 1));
  }
  return t;
}
const std::array<int, 256>& t14() { static const auto t = table(14, 0x2E57); return t; }
const std::array<int, 256>& t16() { static const auto t = table(16, 0x3D65); return t; }

Json sync_fields(const uint8_t* b, int ver) {
  Json f = Json::object();
  f["fhss_index"] = b[0];
  f["nonce"] = b[1];
  if (ver >= 4) {
    const int v = b[3];
    f["rate_enum"] = b[2];
    f["switch_enc_mode"] = v & 1;
    f["tlm_ratio_code"] = (v >> 1) & 7;
    f["gemini_mode"] = (v >> 4) & 1;
    f["ota_protocol"] = (v >> 5) & 3;
    f["uid4"] = b[4];
    f["uid5"] = b[5];
  } else {
    const int v = b[2];
    f["switch_enc_mode"] = v & 1;
    f["tlm_ratio_code"] = (v >> 1) & 7;
    f["rate_index"] = v >> 4;
    f["uid3"] = b[3];
    f["uid4"] = b[4];
    f["uid5"] = b[5];
  }
  return f;
}

std::string hexs(const std::vector<uint8_t>& v) {
  std::string s;
  char b[3];
  for (uint8_t x : v) std::snprintf(b, sizeof b, "%02x", x), s += b;
  return s;
}
}  // namespace

int crc(const std::vector<uint8_t>& data, int init, int bits) {
  const auto& t = bits == 14 ? t14() : t16();
  int64_t c = init;
  for (uint8_t b : data) c = (c << 8) ^ t[static_cast<size_t>(((c >> (bits - 8)) ^ b) & 0xFF)];
  return static_cast<int>(c & ((int64_t(1) << bits) - 1));
}

Json parse(const std::vector<uint8_t>& p) {
  if (p.size() != 8 && p.size() != 13) return nullptr;
  static const char* kTypes[4] = {"RCDATA / LINKSTATS", "DATA", "SYNC", "?"};
  const int typ = p[0] & 3;
  Json out = Json::object();
  out["protocol"] = "ExpressLRS";
  out["ota"] = p.size() == 8 ? "OTA4" : "OTA8";
  out["packet_type"] = kTypes[typ];
  out["payload_hex"] = hexs(p);
  out["crc_ok"] = nullptr;
  if (typ != 2) return out;
  int rx, bits;
  std::vector<uint8_t> data;
  if (p.size() == 8) {
    rx = ((p[0] >> 2) << 8) | p[7];
    data.push_back(static_cast<uint8_t>(p[0] & 3));
    data.insert(data.end(), p.begin() + 1, p.begin() + 7);
    bits = 14;
  } else {
    rx = p[11] | (p[12] << 8);
    data.assign(p.begin(), p.begin() + 11);
    bits = 16;
  }
  for (int ver : {4, 3}) {
    const Json f = sync_fields(p.data() + 1, ver);
    const int u = (f["uid4"].get<int>() << 8) | f["uid5"].get<int>();
    const std::pair<int, bool> inits[2] = {{u ^ (ver << 8), false}, {ver >= 4 ? ver : 0, true}};
    for (const auto& [init, binding] : inits)
      if (crc(data, init, bits) == rx) {
        out["crc_ok"] = true;
        out["ota_version"] = ver;
        out["binding"] = binding;
        out["sync"] = f;
        return out;
      }
  }
  out["crc_ok"] = false;
  out["note"] = "SYNC CRC not verified with its own UID bytes (model match on, other OTA version, or bit errors)";
  return out;
}

uint32_t fhss_seed(int uid2, int uid3, int uid4, int uid5, int ver) {
  return (static_cast<uint32_t>(uid2) << 24) | (static_cast<uint32_t>(uid3) << 16) | (static_cast<uint32_t>(uid4) << 8) |
         static_cast<uint32_t>(uid5 ^ ver);
}

std::vector<int> fhss_sequence(uint32_t seed, int count) {
  const int sync = count / 2, n = (256 / count) * count;
  std::vector<int> seq(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) seq[static_cast<size_t>(i)] = i % count == 0 ? sync : i % count == sync ? 0 : i % count;
  uint64_t st = seed;
  for (int i = 0; i < n; ++i) {
    if (i % count == 0) continue;
    st = (214013ULL * st + 2531011ULL) % (1ULL << 31);
    const int r = static_cast<int>((st >> 16) % static_cast<uint64_t>(count - 1)) + 1;
    std::swap(seq[static_cast<size_t>(i)], seq[static_cast<size_t>((i / count) * count + r)]);
  }
  return seq;
}

std::vector<std::pair<int, int>> uid23_candidates(int uid4, int uid5, int count,
                                                  const std::vector<std::pair<int64_t, int>>& observations, int ver,
                                                  int uid3) {
  const int n_seq = (256 / count) * count, sync = count / 2;
  std::map<int, std::vector<std::pair<int, int>>> blocks;
  for (const auto& [i, ch] : observations) {
    const int ii = static_cast<int>(((i % n_seq) + n_seq) % n_seq);
    blocks[ii / count].push_back({ii % count, ch});
  }
  // LCG jump to each block start: st_k = a st + c (mod 2^31)
  auto jump = [](uint64_t k) {
    uint64_t a = 1, c = 0, A = 214013, C = 2531011;
    const uint64_t M = 1ULL << 31;
    while (k) {
      if (k & 1) a = (A * a) % M, c = (A * c + C) % M;
      C = (A * C + C) % M;
      A = (A * A) % M;
      k >>= 1;
    }
    return std::make_pair(a, c);
  };
  std::vector<std::pair<int, int>> out;
  std::vector<int> blk(static_cast<size_t>(count));
  for (int u3 = uid3 < 0 ? 0 : uid3; u3 <= (uid3 < 0 ? 255 : uid3); ++u3)
    for (int u2 = 0; u2 < 128; ++u2) {   // the LCG drops seed bit 31: UID2 bit 7 never changes the sequence
      const uint64_t seed = fhss_seed(u2, u3, uid4, uid5, ver) % (1ULL << 31);
      bool ok = true;
      for (const auto& [b, obs] : blocks) {
        const auto [a, c] = jump(static_cast<uint64_t>(b) * static_cast<uint64_t>(count - 1));
        uint64_t st = (a * seed + c) % (1ULL << 31);
        for (int j = 0; j < count; ++j) blk[static_cast<size_t>(j)] = j == 0 ? sync : j == sync ? 0 : j;
        for (int j = 1; j < count; ++j) {
          st = (214013ULL * st + 2531011ULL) % (1ULL << 31);
          const int r = static_cast<int>((st >> 16) % static_cast<uint64_t>(count - 1)) + 1;
          std::swap(blk[static_cast<size_t>(j)], blk[static_cast<size_t>(r)]);
        }
        for (const auto& [j, ch] : obs) ok = ok && blk[static_cast<size_t>(j)] == ch;
        if (!ok) break;
      }
      if (ok) out.push_back({u2, u3}), out.push_back({u2 | 0x80, u3});
    }
  std::sort(out.begin(), out.end());
  return out;
}

Json recover_hops(const Json& sync, double t_sync_us, int sync_ch, double interval_us, int hop_every, int count,
                  const std::vector<std::pair<double, int>>& packets) {
  const Json& f = sync.contains("sync") && sync["sync"].is_object() ? sync["sync"] : sync;
  const int ver = sync.contains("ota_version") ? sync["ota_version"].get<int>() : 4;
  const int64_t n0 = f["nonce"].get<int64_t>(), i0 = f["fhss_index"].get<int64_t>();
  const int64_t seq_len = (256 / count) * count;
  auto index_at = [&](int64_t dn) {
    int64_t hops = 0;
    if (dn >= 0) {
      for (int64_t n = n0; n < n0 + dn; ++n) hops += ((n + 1) % hop_every == 0);
    } else {
      for (int64_t n = n0 + dn; n < n0; ++n) hops -= (((n + 1) % hop_every + hop_every) % hop_every == 0);
    }
    return (((i0 + hops) % seq_len) + seq_len) % seq_len;
  };
  std::vector<std::pair<int64_t, int>> obs = {{i0, sync_ch}};
  for (const auto& [t, ch] : packets) {
    const int64_t dn = py_round_int((t - t_sync_us) / interval_us);
    if (dn != 0) obs.push_back({index_at(dn), ch});
  }
  if (obs.size() < 2) return nullptr;
  const int uid3 = f.contains("uid3") && f["uid3"].is_number_integer() ? f["uid3"].get<int>() : -1;
  const auto c = uid23_candidates(f["uid4"].get<int>(), f["uid5"].get<int>(), count, obs, ver, uid3);
  Json out = Json::object();
  out["observations"] = obs.size();
  out["uid23_candidates"] = c.size();
  Json ids = Json::array();
  char b[8];
  for (size_t k = 0; k < c.size() && k < 8; ++k) std::snprintf(b, sizeof b, "%02X%02X", c[k].first, c[k].second), ids.push_back(b);
  out["uid2_uid3"] = ids;
  std::set<std::vector<int>> seqs;
  for (const auto& [a, u3] : c) seqs.insert(fhss_sequence(fhss_seed(a, u3, f["uid4"].get<int>(), f["uid5"].get<int>(), ver), count));
  if (seqs.size() == 1) {
    const auto& s = *seqs.begin();
    Json nx = Json::array();
    for (int k = 1; k <= 8; ++k) nx.push_back(s[static_cast<size_t>((i0 + k) % seq_len)]);
    out["next_channels"] = nx;
  }
  return out;
}

// ---------------------------------------------------------------- LR1121 GFSK modes (python gfsk_*; PLAN G3)
std::vector<uint8_t> gfsk_whiten(const std::vector<uint8_t>& b, const char* variant) {
  const std::string v = variant;
  if (v == "none") return b;
  static const std::vector<uint8_t> pn = [] {
    std::vector<uint8_t> out;
    unsigned st = 0x1FF;
    for (int i = 0; i < 16; ++i) {
      out.push_back(static_cast<uint8_t>(st & 0xFF));
      for (int k = 0; k < 8; ++k) st = (st >> 1) | (((st ^ (st >> 5)) & 1u) << 8);
    }
    return out;
  }();
  std::vector<uint8_t> out(b.size());
  for (size_t i = 0; i < b.size(); ++i) {
    uint8_t w = pn[i];
    if (v == "pn9_lsb") {
      uint8_t r = 0;
      for (int k = 0; k < 8; ++k) r = static_cast<uint8_t>((r << 1) | ((w >> k) & 1));
      w = r;
    }
    out[i] = b[i] ^ w;
  }
  return out;
}

Json gfsk_try_decode(const cfvec& y, double ofs, double rate) {
  static const char* kVariants[] = {"pn9_msb", "pn9_lsb", "none"};
  for (const auto& [ph, bits] : sik::demod_bits(y, ofs, rate))
    for (bool inv : {false, true}) {
      std::vector<uint8_t> b(bits.size());
      for (size_t i = 0; i < b.size(); ++i) b[i] = inv ? 1 - bits[i] : bits[i];
      std::vector<int64_t> edges = {-1};
      for (size_t i = 0; i + 1 < b.size(); ++i)
        if (b[i] == b[i + 1]) edges.push_back(static_cast<int64_t>(i));
      edges.push_back(static_cast<int64_t>(b.size()) - 1);
      for (size_t e = 0; e + 1 < edges.size(); ++e) {
        const int64_t a1 = edges[e + 1];
        if (a1 - edges[e] < 12) continue;
        for (int64_t s0 = a1 - 1; s0 < a1 + 3; ++s0)
          for (int L : {8, 13}) {
            if (s0 < 0 || static_cast<size_t>(s0) + 16 + 8 * L > b.size()) continue;
            std::vector<uint8_t> raw(static_cast<size_t>(2 + L));
            for (size_t k = 0; k < raw.size(); ++k) {
              unsigned v = 0;
              for (int i = 0; i < 8; ++i) v = (v << 1) | b[static_cast<size_t>(s0) + 8 * k + i];
              raw[k] = static_cast<uint8_t>(v);
            }
            const std::vector<uint8_t> pay(raw.begin() + 2, raw.end());
            for (const char* wv : kVariants) {
              Json p = parse(gfsk_whiten(pay, wv));
              if (p.is_null() || p["packet_type"] != "SYNC" || !(p["crc_ok"].is_boolean() && p["crc_ok"].get<bool>()))
                continue;
              const Json& f = p["sync"];
              if (raw[0] != f["uid5"].get<int>() || raw[1] != f["uid4"].get<int>()) continue;
              char sw[8];
              std::snprintf(sw, sizeof sw, "0x%02X%02X", raw[0], raw[1]);
              Json out = Json::object();
              out["protocol"] = "ExpressLRS GFSK (LR1121)";
              out["sync_word"] = sw;
              out["uid4"] = f["uid4"];
              out["uid5"] = f["uid5"];
              out["whitening"] = wv;
              out["ota"] = p["ota"];
              out["ota_version"] = p["ota_version"];
              out["binding"] = p["binding"];
              out["sync"] = f;
              out["polarity_inverted"] = inv;
              out["crc_ok"] = true;
              return out;
            }
          }
      }
    }
  return nullptr;
}

// ---------------------------------------------------------------- non-SYNC packets: link-level CRC check
// (bench 2026-12-08, python elrs.py): the CRC is affine in its init, so the init that makes a received packet pass is
// unique (GF(2) inverse); >= 3 packets sharing the UID byte whose nonces walk with the slot count verify one another.
namespace {
// rows of the inverse of init -> CRC(zeros(n_bytes), init), or empty if singular
const std::vector<uint32_t>& inverse(size_t n_bytes, int bits) {
  static std::map<std::pair<size_t, int>, std::vector<uint32_t>> cache;
  static std::mutex mu;
  std::lock_guard<std::mutex> lk(mu);
  const auto key = std::make_pair(n_bytes, bits);
  auto it = cache.find(key);
  if (it != cache.end()) return it->second;
  const std::vector<uint8_t> z(n_bytes, 0);
  std::vector<uint64_t> cols(static_cast<size_t>(bits)), rows(static_cast<size_t>(bits));
  for (int i = 0; i < bits; ++i) cols[static_cast<size_t>(i)] = static_cast<uint64_t>(crc(z, 1 << i, bits));
  for (int r = 0; r < bits; ++r) {
    uint64_t row = uint64_t(1) << (bits + r);
    for (int i = 0; i < bits; ++i) row |= ((cols[static_cast<size_t>(i)] >> r) & 1) << i;
    rows[static_cast<size_t>(r)] = row;
  }
  bool ok = true;
  for (int c = 0; c < bits && ok; ++c) {
    int p = -1;
    for (int r = c; r < bits; ++r)
      if ((rows[static_cast<size_t>(r)] >> c) & 1) {
        p = r;
        break;
      }
    if (p < 0) {
      ok = false;
      break;
    }
    std::swap(rows[static_cast<size_t>(c)], rows[static_cast<size_t>(p)]);
    for (int r = 0; r < bits; ++r)
      if (r != c && ((rows[static_cast<size_t>(r)] >> c) & 1)) rows[static_cast<size_t>(r)] ^= rows[static_cast<size_t>(c)];
  }
  std::vector<uint32_t> out;
  if (ok)
    for (auto row : rows) out.push_back(static_cast<uint32_t>(row >> bits));
  return cache.emplace(key, std::move(out)).first->second;
}
}  // namespace

std::optional<std::pair<int, int>> crc_init(const std::vector<uint8_t>& p) {
  std::vector<uint8_t> data;
  int rx, bits;
  if (p.size() == 8) {
    data.push_back(static_cast<uint8_t>(p[0] & 3));
    data.insert(data.end(), p.begin() + 1, p.begin() + 7);
    rx = ((p[0] >> 2) << 8) | p[7];
    bits = 14;
  } else if (p.size() == 13) {
    data.assign(p.begin(), p.begin() + 11);
    rx = p[11] | (p[12] << 8);
    bits = 16;
  } else {
    return std::nullopt;
  }
  const auto& inv = inverse(data.size(), bits);
  if (inv.empty()) return std::nullopt;
  const uint32_t t = static_cast<uint32_t>(rx ^ crc(data, 0, bits));
  int init = 0;
  for (size_t i = 0; i < inv.size(); ++i) init |= (__builtin_popcount(inv[i] & t) & 1) << i;
  return std::make_pair(init, bits);
}

std::optional<LinkResult> link_check(const std::vector<LinkPacket>& packets, double interval_us) {
  // members must fill >= kLinkMinPackets distinct slots: copies of one packet in one slot count once
  std::optional<LinkResult> best;
  int best_n = 0;
  std::vector<std::pair<std::pair<int, int>, std::vector<int>>> by_high;   // insertion order, as the python dict
  for (size_t i = 0; i < packets.size(); ++i) {
    const std::pair<int, int> k{packets[i].bits, packets[i].init >> 8};
    auto it = std::find_if(by_high.begin(), by_high.end(), [&](const auto& g) { return g.first == k; });
    if (it == by_high.end()) by_high.push_back({k, {static_cast<int>(i)}});
    else it->second.push_back(static_cast<int>(i));
  }
  for (const auto& [key, idx] : by_high) {
    if (static_cast<int>(idx.size()) < kLinkMinPackets) continue;
    double t0 = packets[static_cast<size_t>(idx[0])].t_us;
    for (int i : idx) t0 = std::min(t0, packets[static_cast<size_t>(i)].t_us);
    std::vector<int> d, lo;
    for (int i : idx) {
      d.push_back(static_cast<int>(py_round_int((packets[static_cast<size_t>(i)].t_us - t0) / interval_us)));
      lo.push_back(packets[static_cast<size_t>(i)].init & 0xFF);
    }
    for (int u5 = 0; u5 < 256; ++u5) {
      std::array<std::set<int>, 256> slots{};      // distinct slot offsets per implied first nonce
      std::vector<int> n0(idx.size());
      for (size_t j = 0; j < idx.size(); ++j) {
        n0[j] = (((lo[j] ^ u5) - d[j]) % 256 + 256) % 256;
        slots[static_cast<size_t>(n0[j])].insert(d[j]);
      }
      int v = 0;
      for (int k = 1; k < 256; ++k)
        if (slots[static_cast<size_t>(k)].size() > slots[static_cast<size_t>(v)].size()) v = k;
      const int c = static_cast<int>(slots[static_cast<size_t>(v)].size());
      if (c >= kLinkMinPackets && c > best_n) {
        best_n = c;
        LinkResult r;
        r.high = key.second;
        r.bits = key.first;
        for (size_t j = 0; j < idx.size(); ++j)
          if (n0[j] == v) {
            r.members.push_back(idx[j]);
            r.nonce_offsets.push_back(d[j]);
          }
        best = r;
      }
    }
  }
  return best;
}

Json ota4_fields(const std::vector<uint8_t>& p, bool uplink) {
  static const char* kTypes[4] = {"RCDATA / LINKSTATS", "DATA", "SYNC", "?"};
  const int typ = p[0] & 3;
  Json o = Json::object();
  if (typ == 0 && uplink) {
    uint64_t v = 0;
    for (int i = 5; i >= 1; --i) v = (v << 8) | p[static_cast<size_t>(i)];
    Json ch = Json::array(), us = Json::array();
    for (int i = 0; i < 4; ++i) {
      const int c = static_cast<int>((v >> (10 * i)) & 0x3FF);
      ch.push_back(c);
      us.push_back(py_round_int((172 + c * (1811.0 - 172.0) / 1023.0 - 992) * 5 / 8 + 1500));
    }
    o["kind"] = "RC data";
    o["channels_10bit"] = ch;
    o["channels_us"] = us;
    o["switches"] = p[6] & 0x7F;
    o["armed"] = static_cast<bool>(p[6] >> 7);
    return o;
  }
  if (typ == 0) {
    o["kind"] = "link statistics";
    o["package_index"] = p[1] & 0x7F;
    o["stubborn_ack"] = p[1] >> 7;
    o["uplink_rssi1_dbm"] = -(p[2] & 0x7F);
    o["antenna"] = p[2] >> 7;
    o["uplink_rssi2_dbm"] = -(p[3] & 0x7F);
    o["model_match"] = static_cast<bool>(p[3] >> 7);
    o["uplink_lq"] = p[4] & 0x7F;
    o["true_diversity"] = static_cast<bool>(p[4] >> 7);
    o["snr_raw"] = p[5] > 127 ? p[5] - 256 : p[5];
    o["payload_hex"] = hexs(std::vector<uint8_t>(p.begin() + 6, p.begin() + 7));
    return o;
  }
  if (typ == 1) {
    o["kind"] = "data";
    o["package_index"] = p[1] & 0x7F;
    o["stubborn_ack"] = p[1] >> 7;
    o["payload_hex"] = hexs(std::vector<uint8_t>(p.begin() + 2, p.begin() + 7));
    return o;
  }
  o["kind"] = kTypes[typ];
  return o;
}

std::vector<uint8_t> build_packet(const std::vector<uint8_t>& body6, int typ, const std::vector<uint8_t>& uid, int nonce,
                                  int ver) {
  const int init = ((uid[4] << 8) | uid[5]) ^ (ver << 8) ^ (nonce & 0xFF);
  std::vector<uint8_t> data{static_cast<uint8_t>(typ & 3)};
  data.insert(data.end(), body6.begin(), body6.end());
  const int c = crc(data, init, 14);
  std::vector<uint8_t> out{static_cast<uint8_t>((typ & 3) | ((c >> 8) << 2))};
  out.insert(out.end(), body6.begin(), body6.end());
  out.push_back(static_cast<uint8_t>(c & 0xFF));
  return out;
}

int tlm_denom(int code) { return code <= 0 ? 1 : 1 << (8 - code); }

// UID5 bit 0 when IQ is inverted, per air mode whose sign is measured (bench 2026-12-08: LR1121 2.4 GHz side)
int uid5_bit0(const std::string& mode, std::optional<bool> iq_inverted) {
  if (mode != "dual_150hz_2g4" || !iq_inverted) return -1;
  return *iq_inverted ? 0 : 1;
}

bool link_stats_shaped(const std::vector<uint8_t>& p) {
  const int snr = p[5] > 127 ? p[5] - 256 : p[5];
  return (p[4] & 0x7F) <= 100 && snr >= -80 && snr <= 60;
}

std::optional<std::pair<std::string, std::string>> single_role(const std::vector<uint8_t>& p, int init, int bit0) {
  const int typ = p[0] & 3;
  if (typ == 2 || typ == 3) return std::nullopt;
  if ((init ^ bit0) & 1)
    return std::make_pair(std::string("control"),
                          std::string("odd slot (CRC seed ^ UID5 bit 0 from the IQ polarity): the receiver never "
                                      "transmits in an odd slot"));
  if (typ == 1)
    return std::make_pair(std::string("telemetry"),
                          std::string("data chunk in an even slot: the receiver's telemetry slot (a handset data "
                                      "burst would also fit; none seen on the bench)"));
  if (link_stats_shaped(p))
    return std::make_pair(std::string("telemetry"),
                          std::string("link statistics (LQ <= 100 %, SNR in range) in an even slot: only the "
                                      "receiver sends them"));
  return std::make_pair(std::string("control"),
                        std::string("RC data in an even slot: the handset (telemetry ratio sparser than 1:2)"));
}

std::pair<std::vector<std::string>, std::vector<int>> slot_roles(const std::vector<int>& lo, const std::vector<int>& offsets,
                                                                 const std::vector<int>& groups, int bit0) {
  static const int kDenoms[] = {1, 2, 4, 8, 16, 32, 64, 128};
  const size_t n = lo.size();
  const bool use_groups = std::all_of(groups.begin(), groups.end(), [](int g) { return g >= 0; });
  std::map<std::vector<bool>, std::set<int>> sols;
  for (int u5 = 0; u5 < 256; ++u5) {
    if (bit0 >= 0 && (u5 & 1) != bit0) continue;
    std::vector<int> nn(n);
    bool ok = true;
    for (size_t i = 0; i < n; ++i) {
      nn[i] = lo[i] ^ u5;
      ok = ok && (((nn[i] - nn[0]) % 256 + 256) % 256) == (((offsets[i] - offsets[0]) % 256 + 256) % 256);
    }
    if (!ok) continue;
    for (int den : kDenoms) {
      std::vector<bool> r(n);
      for (size_t i = 0; i < n; ++i) r[i] = den != 1 && nn[i] % den == 0;
      if (use_groups) {
        std::map<int, std::set<bool>> by;
        for (size_t i = 0; i < n; ++i) by[groups[i]].insert(r[i]);
        bool bad = false;
        std::set<bool> all;
        for (const auto& [g, v] : by) {
          bad = bad || v.size() > 1;
          all.insert(v.begin(), v.end());
        }
        if (bad || (by.size() == 2 && all.size() < 2)) continue;
      }
      sols[r].insert(den);
    }
  }
  std::vector<std::string> roles(n, "unknown");
  std::set<int> dens;
  if (sols.empty()) return {roles, {}};
  for (size_t i = 0; i < n; ++i) {
    std::set<bool> v;
    for (const auto& [r, d] : sols) v.insert(r[i]);
    if (v.size() == 1) roles[i] = *v.begin() ? "telemetry" : "control";
  }
  for (const auto& [r, d] : sols) dens.insert(d.begin(), d.end());
  return {roles, std::vector<int>(dens.begin(), dens.end())};
}

bool sync_match(int init, int bits, const Json& sync, int ver, int slot) {
  const int want = (((sync["uid4"].get<int>() << 8) | sync["uid5"].get<int>()) ^ (ver << 8) ^ (slot & 0xFF)) &
                   ((1 << bits) - 1);
  return init == want;
}

std::optional<std::pair<int, std::vector<uint8_t>>> ota4_chunk(const std::vector<uint8_t>& p, const std::string& role) {
  const int typ = p[0] & 3;
  if (typ == 1) return std::make_pair(p[1] & 0x7F, std::vector<uint8_t>(p.begin() + 2, p.begin() + 7));
  if (typ == 0 && role == "telemetry") return std::make_pair(p[1] & 0x7F, std::vector<uint8_t>(p.begin() + 6, p.begin() + 7));
  return std::nullopt;
}

std::vector<Message> reassemble(const std::vector<Chunk>& chunks, int max_index) {
  std::vector<Message> out;
  std::optional<Message> cur;
  std::optional<std::pair<int, std::vector<uint8_t>>> last;
  auto close = [&](bool complete) {
    if (cur) {
      cur->complete = complete;
      out.push_back(*cur);
    }
    cur.reset();
  };
  for (const auto& c : chunks) {
    if (last && last->first == c.idx && last->second == c.data) continue;
    last = std::make_pair(c.idx, c.data);
    if (c.idx == max_index) {
      close(false);
    } else if (c.idx == 1) {
      close(false);
      cur = Message{{c.off}, {1}, c.data, false};
    } else if (!cur) {
      continue;
    } else if (c.idx == 0 || c.idx == cur->indices.back() + 1) {
      cur->slot_offsets.push_back(c.off);
      cur->indices.push_back(c.idx);
      cur->data.insert(cur->data.end(), c.data.begin(), c.data.end());
      if (c.idx == 0) close(true);
    } else {
      close(false);
    }
  }
  close(false);
  return out;
}

int crc8_d5(const uint8_t* b, size_t n) {
  int c = 0;
  for (size_t i = 0; i < n; ++i) {
    c ^= b[i];
    for (int k = 0; k < 8; ++k) c = (c & 0x80) ? ((c << 1) ^ 0xD5) & 0xFF : (c << 1) & 0xFF;
  }
  return c;
}

namespace {
const std::map<int, const char*>& crsf_addresses() {
  static const std::map<int, const char*> m = {{0x00, "broadcast"}, {0xC8, "flight controller"}, {0xEA, "handset"},
                                               {0xEC, "receiver"},  {0xEE, "transmitter module"}, {0xC0, "current sensor"},
                                               {0xC2, "GPS"},       {0xCE, "VTX"}, {0x80, "OSD"}, {0xEF, "ELRS Lua"}};
  return m;
}
const char* crsf_type_name(int t) {
  static const std::map<int, const char*> m = {
      {0x02, "GPS"}, {0x03, "GPS time"}, {0x06, "GPS extended"}, {0x07, "vario"}, {0x08, "battery"},
      {0x09, "baro altitude"}, {0x0A, "airspeed"}, {0x0B, "heartbeat"}, {0x0C, "RPM"}, {0x0D, "temperature"},
      {0x0E, "cells"}, {0x14, "link statistics"}, {0x16, "RC channels packed"}, {0x1C, "link statistics RX"},
      {0x1D, "link statistics TX"}, {0x1E, "attitude"}, {0x21, "flight mode"}, {0x23, "GPS home"},
      {0x28, "device ping"}, {0x29, "device info"}, {0x2B, "parameter entry"}, {0x2C, "parameter read"},
      {0x2D, "parameter write"}, {0x32, "direct command"}, {0x7A, "MSP request"}, {0x7B, "MSP response"},
      {0x7C, "MSP write"}};
  const auto it = m.find(t);
  return it == m.end() ? "unknown" : it->second;
}
std::string hx2(int v) {
  char b[8];
  std::snprintf(b, sizeof b, "0x%02X", v & 0xFF);
  return b;
}
int64_t be(const uint8_t* b, int n, bool sign) {
  uint64_t v = 0;
  for (int i = 0; i < n; ++i) v = (v << 8) | b[i];
  if (sign && (b[0] & 0x80)) return static_cast<int64_t>(v) - (int64_t{1} << (8 * n));
  return static_cast<int64_t>(v);
}
// python crsf_fields(typ, pl, plen)
Json crsf_fields(int typ, const std::vector<uint8_t>& pl, int plen) {
  Json f = Json::object();
  const size_t n = pl.size();
  const uint8_t* b = pl.data();
  if (typ == 0x02) {
    if (n >= 4) f["latitude_deg"] = static_cast<double>(be(b, 4, true)) / 1e7;
    if (n >= 8) f["longitude_deg"] = static_cast<double>(be(b + 4, 4, true)) / 1e7;
    if (n >= 10) f["groundspeed_kmh"] = static_cast<double>(be(b + 8, 2, false)) / 10;
    if (n >= 12) f["heading_deg"] = static_cast<double>(be(b + 10, 2, false)) / 100;
    if (n >= 14) f["altitude_m"] = be(b + 12, 2, false) - 1000;
    if (n >= 15) f["satellites"] = b[14];
  } else if (typ == 0x09) {
    if (n >= 2) {
      const int64_t v = be(b, 2, false);
      if (v & 0x8000) f["altitude_m"] = v & 0x7FFF;
      else f["altitude_m"] = np::round(static_cast<double>(v - 10000) / 10, 1);
    }
    if (plen == 3 && n >= 3) f["vertical_speed_packed"] = be(b + 2, 1, true);
    else if (plen == 4 && n >= 4) f["vertical_speed_cm_s"] = be(b + 2, 2, true);
  }
  return f;
}
}  // namespace

std::tuple<std::string, std::string, std::string> crsf_role(int typ, int dest) {
  if (typ >= 0x28 && dest >= 0) {
    if (dest == 0xEC || dest == 0xC8)
      return {"control", "certain", "extended frame to " + hx2(dest) + ": ELRS routes it only over the uplink"};
    if (dest == 0xEA || dest == 0xEE)
      return {"telemetry", "certain", "extended frame to " + hx2(dest) + ": ELRS routes it only over the downlink"};
    return {"unknown", "unknown", "extended frame to " + hx2(dest) + ": either direction"};
  }
  if (typ == 0x02 || typ == 0x0C || typ == 0x23)
    return {"telemetry", "certain", "the CRSF spec says this type goes from the craft to the ground"};
  for (int t : {0x03, 0x06, 0x07, 0x08, 0x09, 0x0A, 0x0E, 0x1E, 0x21})
    if (typ == t)
      return {"telemetry", "high", "aircraft sensor data (direction from what it measures; not stated in the spec)"};
  return {"unknown", "unknown", "this frame type goes either way or is not sent over the air"};
}

Json crsf_frames(const std::vector<uint8_t>& buf) {
  Json out = Json::array();
  size_t i = 0;
  while (i + 2 <= buf.size() && crsf_addresses().count(buf[i]) && buf[i + 1] >= 2 && buf[i + 1] <= 62) {
    const int ln = buf[i + 1];
    const size_t end = std::min(buf.size(), i + static_cast<size_t>(ln) + 2);
    const std::vector<uint8_t> fr(buf.begin() + static_cast<long>(i), buf.begin() + static_cast<long>(end));
    const bool whole = static_cast<int>(fr.size()) == ln + 2;
    Json d = Json::object();
    d["sync"] = hx2(buf[i]);
    d["length"] = ln;
    d["bytes_present"] = fr.size();
    d["bytes_total"] = ln + 2;
    const bool crc_ok = whole && crc8_d5(fr.data() + 2, fr.size() - 3) == fr.back();
    d["crc_ok"] = whole ? Json(crc_ok) : Json(nullptr);
    std::string h;
    for (uint8_t x : fr) {
      char b[3];
      std::snprintf(b, sizeof b, "%02x", x);
      h += b;
    }
    d["frame_hex"] = h;
    if (fr.size() >= 3) {
      const int typ = fr[2];
      const bool ext = typ >= 0x28;
      const int dest = ext && fr.size() >= 4 ? fr[3] : -1;
      d["type"] = hx2(typ);
      d["type_name"] = crsf_type_name(typ);
      if (ext) {
        d["dest"] = dest < 0 ? Json(nullptr) : Json(hx2(dest));
        d["origin"] = fr.size() >= 5 ? Json(hx2(fr[4])) : Json(nullptr);
      }
      if (!whole || crc_ok) {
        const auto [ro, cert, basis] = crsf_role(typ, dest);
        d["role"] = ro;
        d["role_certainty"] = cert;
        d["role_basis"] = basis;
        const size_t p0 = ext ? 5 : 3, p1 = whole ? fr.size() - 1 : fr.size();
        const std::vector<uint8_t> pl(p0 < p1 ? fr.begin() + static_cast<long>(p0) : fr.end(),
                                      p0 < p1 ? fr.begin() + static_cast<long>(p1) : fr.end());
        const Json f = crsf_fields(typ, pl, ln - static_cast<int>(p0 - 1));
        if (!f.empty()) d["fields"] = f;
      }
    }
    out.push_back(d);
    if (!whole || !crc_ok) break;
    i += static_cast<size_t>(ln) + 2;
  }
  return out;
}

}  // namespace si::rx::rc_link::elrs
