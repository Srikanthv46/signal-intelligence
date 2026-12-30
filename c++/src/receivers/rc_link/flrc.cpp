#include "receivers/rc_link/flrc.hpp"

#include <algorithm>
#include <bitset>
#include <cmath>
#include <map>
#include <set>
#include <string>

#include "core/npcompat.hpp"
#include "core/pyfmt.hpp"

namespace si::rx::rc_link::flrc {
namespace {

// python _crc0_prefix(bits): out[k] = CRC-32 register (init 0) after bits[:k]
std::vector<uint32_t> crc0_prefix(const std::vector<uint8_t>& bits) {
  std::vector<uint32_t> out(bits.size() + 1, 0);
  uint32_t c = 0;
  for (size_t k = 0; k < bits.size(); ++k) {
    const uint32_t fb = ((c >> 31) & 1u) ^ bits[k];
    c = (c << 1) ^ (fb ? kCrcPoly : 0u);
    out[k + 1] = c;
  }
  return out;
}

// python _field32(bits): out[k] = the 32 bits starting at k, MSB first
std::vector<uint32_t> field32(const std::vector<uint8_t>& bits) {
  const size_t n = bits.size() >= 32 ? bits.size() - 31 : 0;
  std::vector<uint32_t> out(n, 0);
  for (size_t k = 0; k < n; ++k)
    for (size_t j = 0; j < 32; ++j) out[k] |= static_cast<uint32_t>(bits[k + j]) << (31 - j);
  return out;
}

// python _unstep(c, n)
uint32_t unstep(uint32_t c, int n) {
  for (int i = 0; i < n; ++i) c = (c & 1u) ? (((c ^ kCrcPoly) >> 1) | 0x80000000u) : c >> 1;
  return c;
}

// python esb._hex(bits)
std::string hexbits(const uint8_t* b, size_t n) {
  std::string s;
  for (size_t i = 0; i < n; i += 8) {
    int v = 0;
    for (size_t j = 0; j < 8; ++j) v = (v << 1) | (i + j < n ? b[i + j] : 0);
    s += fmt("%02X", v);
  }
  return s;
}

using Classes = std::map<uint32_t, std::set<std::string>>;

struct Ctx {
  const std::vector<std::vector<uint8_t>>& frames;
  const std::vector<size_t>& idx;
  std::map<size_t, std::vector<uint32_t>> pre, fld;
};

// python _classes(frames, idx, pre, fld, E)
Classes classes(const Ctx& c, int E) {
  Classes seen;
  for (size_t i : c.idx) {
    const auto& f = c.frames[i];
    if (f.size() < static_cast<size_t>(E) + 32) continue;
    seen[c.pre.at(i)[E] ^ c.fld.at(i)[E]].insert(std::string(f.begin(), f.begin() + E + 32));
  }
  return seen;
}

size_t score(const Classes& seen) {
  size_t s = 0;
  for (const auto& [k, v] : seen)
    if (v.size() >= static_cast<size_t>(kMinVerified)) s += v.size();
  return s;
}

std::set<uint32_t> inits(const Classes& seen, int E) {
  std::set<uint32_t> out;
  for (const auto& [k, v] : seen)
    if (v.size() >= static_cast<size_t>(kMinVerified)) out.insert(unstep(k, E));
  return out;
}

int hamming32(const std::string& a, const std::string& b) {
  return static_cast<int>(
      std::bitset<32>(std::stoul(a, nullptr, 16) ^ std::stoul(b, nullptr, 16)).count());
}

}  // namespace

std::optional<esb::Packet> slice_packet(const cf* y, size_t n, double ofs) {
  auto d = esb::slice_packet(y, n, ofs, kRate, kMinPreamble, kPreambleStart, kMinAfter);
  if (!d) return d;
  d->bits.erase(d->bits.begin());
  d->preamble_bits += 1;
  return d;
}

std::vector<Json> verify_links(const std::vector<std::vector<uint8_t>>& frames, const std::vector<double>& starts_us,
                               const std::vector<double>& f_carriers) {
  const size_t nf = frames.size();
  std::vector<Json> out(nf);
  std::vector<std::string> order0;                       // python dict insertion order of `groups`
  std::map<std::string, std::vector<size_t>> groups;
  for (size_t i = 0; i < nf; ++i) {
    out[i] = Json::object();
    out[i]["protocol"] = kProtocol;
    out[i]["crc_ok"] = false;
    const std::string sh = hexbits(frames[i].data(), std::min<size_t>(kSyncBits, frames[i].size()));
    out[i]["sync_hex"] = sh;
    if (!groups.count(sh)) order0.push_back(sh);
    groups[sh].push_back(i);
  }
  std::map<std::string, Json> nodes;
  for (const auto& sh : order0) {
    const auto& idx = groups[sh];
    Json node = Json::object();
    node["sync_hex"] = sh;
    node["packets"] = idx.size();
    node["packets_crc_ok"] = 0;
    std::vector<double> st;
    for (size_t i : idx) st.push_back(starts_us[i]);
    const auto T = esb::frame_period_us(st);
    node["packet_period_us"] = T ? Json(*T) : Json(nullptr);
    if (idx.size() >= static_cast<size_t>(kMinVerified)) {
      Ctx c{frames, idx, {}, {}};
      size_t n_max = 0;
      for (size_t i : idx) {
        c.pre[i] = crc0_prefix(frames[i]);
        c.fld[i] = field32(frames[i]);
        n_max = std::max(n_max, frames[i].size());
      }
      std::map<int, std::pair<size_t, Classes>> scores;   // python _span
      for (int E = kMinSpan; E < static_cast<int>(n_max) - 31; ++E) {
        Classes seen = classes(c, E);
        scores[E] = {score(seen), std::move(seen)};
      }
      size_t top = 0;
      for (const auto& [E, sc] : scores) top = std::max(top, sc.first);
      if (!scores.empty() && top >= static_cast<size_t>(kMinVerified)) {
        int bestE = -1, firstE = -1;
        for (const auto& [E, sc] : scores) {
          if (sc.first != top) continue;
          if (firstE < 0) firstE = E;
          auto nx = scores.find(E + 1);   // seeds unchanged one bit further: not one bit short
          if (nx != scores.end() && nx->second.first == top && inits(nx->second.second, E + 1) == inits(sc.second, E)) {
            bestE = E;
            break;
          }
        }
        const int E = bestE >= 0 ? bestE : firstE;
        const Classes& seen = scores[E].second;
        std::set<uint32_t> good;
        for (const auto& [k, v] : seen)
          if (v.size() >= static_cast<size_t>(kMinVerified)) good.insert(k);
        int n_ok = 0;
        for (size_t i : idx)
          if (frames[i].size() >= static_cast<size_t>(E) + 32 && good.count(c.pre[i][E] ^ c.fld[i][E])) ++n_ok;
        std::vector<std::string> ini;
        for (uint32_t k : good) ini.push_back(fmt("%08X", unstep(k, E)));
        std::sort(ini.begin(), ini.end());
        node["packets_crc_ok"] = n_ok;
        node["crc"] = kCrcName;
        node["crc_span_bits"] = E;
        node["crc_inits"] = ini;
        for (size_t i : idx) {
          const auto& f = frames[i];
          const bool has = f.size() >= static_cast<size_t>(E) + 32;
          const uint32_t K = has ? (c.pre[i][E] ^ c.fld[i][E]) : 0u;
          const bool ok = has && good.count(K);
          Json& o = out[i];
          o["crc_ok"] = ok;
          o["crc"] = kCrcName;
          o["crc_span_bits"] = E;
          o["link_packets_crc_ok"] = n_ok;
          if (ok) {
            o["crc_init_hex"] = fmt("%08X", unstep(K, E));
            o["frame_hex"] = hexbits(f.data(), static_cast<size_t>(E));
            o["crc_hex"] = fmt("%08X", c.fld[i][E]);
          }
        }
      }
    }
    for (size_t i : idx)
      if (T) out[i]["node_packet_period_us"] = *T;
    nodes[sh] = std::move(node);
  }
  // links: nodes within kLinkSyncBits of each other (union by first member), in order of their first packet
  std::vector<std::string> order = order0;
  auto first = [&](const std::string& sh) {
    double m = starts_us[groups[sh][0]];
    for (size_t i : groups[sh]) m = std::min(m, starts_us[i]);
    return m;
  };
  std::stable_sort(order.begin(), order.end(), [&](const std::string& a, const std::string& b) { return first(a) < first(b); });
  std::vector<std::pair<std::string, std::string>> link_of;   // python dict sh -> host, insertion order
  for (const auto& sh : order) {
    std::string host;
    for (const auto& [k, h] : link_of)
      if (hamming32(h, sh) <= kLinkSyncBits) {
        host = h;
        break;
      }
    link_of.emplace_back(sh, host.empty() ? sh : host);
  }
  std::vector<std::string> hosts;
  std::map<std::string, std::vector<std::string>> links;
  for (const auto& [sh, host] : link_of) {
    if (!links.count(host)) hosts.push_back(host);
    links[host].push_back(sh);
  }
  for (const auto& host : hosts) {
    const auto& members = links[host];
    std::vector<size_t> idx;
    for (const auto& sh : members)
      for (size_t i : groups[sh]) idx.push_back(i);
    std::stable_sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return starts_us[a] < starts_us[b]; });
    std::vector<double> chans;
    for (size_t i : idx) {   // carriers within 0.3 MHz are one channel
      const double f = f_carriers[i] / 1e6;
      if (std::none_of(chans.begin(), chans.end(), [&](double ch) { return std::fabs(f - ch) < 0.3; })) chans.push_back(f);
    }
    std::vector<double> hops{starts_us[idx[0]]};   // dwell starts: the first packet on a new channel
    std::map<size_t, int> dwell{{idx[0], 0}};
    for (size_t j = 1; j < idx.size(); ++j) {
      if (std::fabs(f_carriers[idx[j - 1]] - f_carriers[idx[j]]) >= 0.3e6) hops.push_back(starts_us[idx[j]]);
      dwell[idx[j]] = static_cast<int>(hops.size()) - 1;
    }
    for (const auto& sh : members) {   // packets per dwell: the node's median count per dwell
      std::map<int, int> per;
      for (size_t i : groups[sh]) ++per[dwell[i]];
      dvec v;
      for (const auto& [d, n] : per) v.push_back(static_cast<double>(n));
      nodes[sh]["packets_per_dwell"] = static_cast<int64_t>(np::median(v));
    }
    Json link = Json::object();
    link["protocol"] = kProtocol;
    link["packets"] = idx.size();
    int n_ok = 0;
    for (size_t i : idx) n_ok += out[i]["crc_ok"].get<bool>() ? 1 : 0;
    link["packets_crc_ok"] = n_ok;
    Json ch = Json::array();
    for (double f : chans) ch.push_back(py_round(f, 3));
    link["channels_mhz"] = ch;
    const auto dp = esb::frame_period_us(hops);
    link["dwell_period_us"] = dp ? Json(*dp) : Json(nullptr);
    Json nl = Json::array();
    for (const auto& sh : members) nl.push_back(nodes[sh]);
    link["nodes"] = nl;
    for (size_t i : idx) out[i]["link"] = link;
  }
  return out;
}

}  // namespace si::rx::rc_link::flrc
