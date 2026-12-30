// Bluetooth LE connection packets (python: receivers/rc_link/ble_conn.py; bench 2026-12-17, OLEE2 2440 MHz captures).
#include "receivers/rc_link/ble_conn.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <tuple>

#include "core/fft.hpp"
#include "core/npcompat.hpp"
#include "core/pyfmt.hpp"

namespace si::rx::rc_link::ble_conn {

namespace {

constexpr double kFilterHz = 0.6e6;
constexpr uint32_t kAdvAa = 0x8E89BED6;
constexpr int kPreBits = 7;   // alternating bits before the access address (the first of 8 can fall in the ramp-up)
constexpr int kMaxLeadBits = 40;
constexpr int kTailLo = 0, kTailHi = 24;
constexpr size_t kMinVerified = 2;

bool aa_ok(uint32_t aa) {
  if (aa == kAdvAa || aa == 0x55555555u || aa == 0xAAAAAAAAu) return false;
  int run = 0, prev = -1;
  for (int i = 0; i < 32; ++i) {
    const int b = static_cast<int>((aa >> i) & 1u);
    run = b == prev ? run + 1 : 1;
    prev = b;
    if (run > 6) return false;
  }
  return true;
}

const char* llid_name(int llid) {
  return llid == 1 ? "LL data continuation / empty" : llid == 2 ? "LL data start / complete" : "LL control";
}

// python _bits(y, ofs): (phase, hard bits) in order of eye opening
std::vector<std::pair<int, std::vector<uint8_t>>> phase_bits(const cfvec& y, double ofs) {
  std::vector<std::pair<int, std::vector<uint8_t>>> res;
  const double sps = ofs / kRate;
  const size_t n0 = y.size();
  if (n0 < 2) return res;
  cdvec z(n0);
  for (size_t i = 0; i < n0; ++i) z[i] = cd(y[i].real(), y[i].imag());
  const dvec f = fft::fftfreq(n0, 1 / ofs);
  cdvec Z = fft::fft(z);
  for (size_t i = 0; i < n0; ++i)
    if (!(std::fabs(f[i]) <= kFilterHz)) Z[i] = cd(0.0, 0.0);
  z = fft::ifft(Z);
  const bool elide = (n0 - 1) * sizeof(cd) >= 256 * 1024;   // numpy temporary elision (see bredr)
  dvec d(n0 - 1), a(n0 - 1);
  double amax = 0.0;
  for (size_t i = 1; i < n0; ++i) {
    const cd q = elide ? np::cmul(std::conj(z[i - 1]), z[i]) : np::cmul(z[i], std::conj(z[i - 1]));
    d[i - 1] = std::atan2(q.imag(), q.real());
    a[i - 1] = np::cabs(z[i]);
    amax = std::max(amax, a[i - 1]);
  }
  const size_t k = static_cast<size_t>(std::max<int64_t>(1, py_round_int(sps)));
  dvec c(d.size() + 1, 0.0);
  for (size_t i = 0; i < d.size(); ++i) c[i + 1] = c[i] + d[i];
  if (c.size() <= k) return res;
  dvec v(c.size() - k);
  std::vector<uint8_t> on(v.size());
  size_t n_on = 0;
  for (size_t i = 0; i < v.size(); ++i) {
    v[i] = (c[i + k] - c[i]) / static_cast<double>(k);
    on[i] = a[i + k - 1] >= 0.3 * amax;
    n_on += on[i];
  }
  dvec srt;
  if (n_on >= 8 * k) {
    for (size_t i = 0; i < v.size(); ++i)
      if (on[i]) srt.push_back(v[i]);
  } else {
    srt = v;
  }
  std::sort(srt.begin(), srt.end());
  const double thr = 0.5 * (srt[static_cast<size_t>(0.1 * static_cast<double>(srt.size()))] +
                            srt[static_cast<size_t>(0.9 * static_cast<double>(srt.size()))]);
  const int64_t n = static_cast<int64_t>((static_cast<double>(v.size()) - sps) / sps);
  std::vector<std::tuple<double, int, std::vector<uint8_t>>> ph;
  for (int p = 0; p < static_cast<int>(sps); ++p) {
    std::vector<uint8_t> b(static_cast<size_t>(std::max<int64_t>(n, 0)));
    dvec ey;
    for (int64_t i = 0; i < n; ++i) {
      const size_t j = static_cast<size_t>(static_cast<int64_t>(p + static_cast<double>(i) * sps));
      b[static_cast<size_t>(i)] = v[j] > thr;
      if (on[j]) ey.push_back(std::fabs(v[j] - thr));
    }
    ph.emplace_back(ey.empty() ? 0.0 : -np::mean(ey), p, std::move(b));
  }
  std::stable_sort(ph.begin(), ph.end(), [](const auto& l, const auto& r) {
    return std::get<0>(l) < std::get<0>(r) || (std::get<0>(l) == std::get<0>(r) && std::get<1>(l) < std::get<1>(r));
  });
  for (auto& t : ph) res.emplace_back(std::get<1>(t), std::move(std::get<2>(t)));
  return res;
}

}  // namespace

std::vector<uint8_t> dewhiten(const std::vector<uint8_t>& bits, size_t from, int ch) {
  uint8_t reg[7];
  reg[0] = 1;
  for (int i = 0; i < 6; ++i) reg[i + 1] = static_cast<uint8_t>((ch >> (5 - i)) & 1);
  std::vector<uint8_t> out(from < bits.size() ? bits.size() - from : 0);
  for (size_t i = 0; i < out.size(); ++i) {
    const uint8_t o = reg[6];
    out[i] = bits[from + i] ^ o;
    for (int q = 6; q > 0; --q) reg[q] = reg[q - 1];
    reg[0] = o;
    reg[4] ^= o;
  }
  return out;
}

uint32_t crc_init(const std::vector<uint8_t>& pdu, size_t m, const std::vector<uint8_t>& crc_bits, size_t c0) {
  int reg[24];
  for (int i = 0; i < 24; ++i) reg[i] = crc_bits[c0 + 23 - i];
  for (size_t q = m; q-- > 0;) {
    const int fb = reg[0];
    int old[24];
    for (int p = 1; p < 24; ++p) {
      const bool tap = p == 1 || p == 3 || p == 4 || p == 6 || p == 9 || p == 10;
      old[p - 1] = reg[p] ^ (tap ? fb : 0);
    }
    old[23] = fb ^ pdu[q];
    std::copy(old, old + 24, reg);
  }
  uint32_t v = 0;
  for (int i = 0; i < 24; ++i) v |= static_cast<uint32_t>(reg[i]) << i;
  return v;
}

Json try_decode(const cfvec& y, double ofs, int ch) {
  const double sps = ofs / kRate;
  if (static_cast<double>(y.size()) < 80 * sps || !(0 <= ch && ch <= 36)) return nullptr;
  for (const auto& [ph, b] : phase_bits(y, ofs)) {
    const int64_t n = static_cast<int64_t>(b.size());
    const int64_t hi = std::min<int64_t>(kMaxLeadBits, n - 72);
    for (int64_t p = kPreBits; p < hi; ++p) {
      bool alt = true;
      for (int64_t q = p - kPreBits + 1; q < p; ++q)
        if (b[q] == b[q - 1]) alt = false;
      if (!alt || b[p - 1] == b[p]) continue;
      uint32_t aa = 0;
      for (int i = 0; i < 32; ++i) aa |= static_cast<uint32_t>(b[p + i]) << i;
      if (!aa_ok(aa)) continue;
      const std::vector<uint8_t> rest = dewhiten(b, static_cast<size_t>(p + 32), ch);
      const int llid = rest[0] | (rest[1] << 1);
      int ln = 0;
      for (int i = 0; i < 8; ++i) ln |= rest[8 + i] << i;
      const int64_t m = 16 + 8 * ln;
      const int64_t tail = static_cast<int64_t>(rest.size()) - (m + 24);
      if (llid == 0 || (ln == 0 && llid != 1) || !(kTailLo <= tail && tail <= kTailHi)) continue;
      std::string hex;
      for (int64_t j = 0; j < m / 8; ++j) {
        int v = 0;
        for (int i = 0; i < 8; ++i) v |= rest[8 * j + i] << i;
        hex += fmt("%02x", v);
      }
      Json o = Json::object();
      o["protocol"] = "Bluetooth LE connection";
      o["aa"] = fmt("%08X", aa);
      o["channel_index"] = static_cast<int64_t>(ch);
      std::vector<uint8_t> flip(rest.begin() + m, rest.begin() + m + 24);
      flip[23] ^= 1;                              // the last bit sits in the ramp-down
      o["crc_init_hex"] = fmt("%06X", crc_init(rest, static_cast<size_t>(m), rest, static_cast<size_t>(m)));
      o["crc_init_alt_hex"] = fmt("%06X", crc_init(rest, static_cast<size_t>(m), flip, 0));
      o["crc_ok"] = false;
      o["data_channel"] = true;
      o["llid"] = static_cast<int64_t>(llid);
      o["llid_name"] = llid_name(llid);
      o["nesn"] = static_cast<int64_t>(rest[2]);
      o["sn"] = static_cast<int64_t>(rest[3]);
      o["md"] = static_cast<int64_t>(rest[4]);
      o["pdu_len"] = static_cast<int64_t>(ln);
      o["pdu_hex"] = hex;
      o["t_offset_us"] = py_round((ph + static_cast<double>(p - kPreBits) * sps) / ofs * 1e6, 2);
      return o;
    }
  }
  return nullptr;
}

std::vector<Json> verify_links(const std::vector<Json>& decs) {
  // python: per access address, the CRCInit shared by the most packets of distinct content; each packet offers its
  // init as read and with the last CRC bit flipped (inits as read first: they win ties)
  std::vector<std::pair<std::string, std::vector<size_t>>> by_aa;   // insertion order
  std::map<std::string, size_t> where;
  for (size_t i = 0; i < decs.size(); ++i) {
    if (!decs[i].is_object()) continue;
    const std::string aa = decs[i]["aa"].get<std::string>();
    auto it = where.find(aa);
    if (it == where.end()) {
      where[aa] = by_aa.size();
      by_aa.push_back({aa, {i}});
    } else {
      by_aa[it->second].second.push_back(i);
    }
  }
  std::vector<Json> out = decs;
  for (const auto& [aa, idx] : by_aa) {
    std::vector<std::pair<std::string, std::set<std::string>>> cand;   // insertion order
    auto add = [&](const std::string& v, const std::string& pdu) {
      for (auto& c : cand)
        if (c.first == v) {
          c.second.insert(pdu);
          return;
        }
      cand.push_back({v, {pdu}});
    };
    for (const char* key : {"crc_init_hex", "crc_init_alt_hex"})
      for (size_t i : idx) add(decs[i][key].get<std::string>(), decs[i]["pdu_hex"].get<std::string>());
    size_t best = 0;
    for (size_t c = 1; c < cand.size(); ++c)
      if (cand[c].second.size() > cand[best].second.size()) best = c;   // first value reached on ties
    if (cand[best].second.size() < kMinVerified) continue;
    const std::string v = cand[best].first;
    std::vector<size_t> hit;
    for (size_t i : idx)
      if (decs[i]["crc_init_hex"].get<std::string>() == v || decs[i]["crc_init_alt_hex"].get<std::string>() == v)
        hit.push_back(i);
    for (size_t i : hit) {
      out[i]["crc_ok"] = true;
      out[i]["crc"] = "CRC-24 (0x00065B), CRCInit recovered";
      out[i]["crc_init_hex"] = v;
      out[i]["crc_last_bit_fixed"] = decs[i]["crc_init_hex"].get<std::string>() != v;
      out[i]["link_packets"] = static_cast<int64_t>(hit.size());
    }
  }
  for (auto& o : out)
    if (o.is_object()) o.erase("crc_init_alt_hex");
  return out;
}

}  // namespace si::rx::rc_link::ble_conn
