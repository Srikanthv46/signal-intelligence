// ExpressLRS over-the-air packets: OTA4 / OTA8, self-verifying SYNC (python receivers/rc_link/elrs.py; research,
// synthetic validation only, PLAN R2c).
#pragma once

#include <cstdint>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "core/types.hpp"

namespace si::rx::rc_link::elrs {

int crc(const std::vector<uint8_t>& data, int init, int bits);
// python parse(payload): the dict or null
Json parse(const std::vector<uint8_t>& payload);

// LR1121 GFSK modes (research, PLAN G3): python gfsk_try_decode(y, ofs) -> verified SYNC packet dict or null
constexpr double kGfskRate = 300e3, kGfskDev = 100e3;
std::vector<uint8_t> gfsk_whiten(const std::vector<uint8_t>& b, const char* variant);
Json gfsk_try_decode(const cfvec& y, double ofs, double rate = kGfskRate);

// FHSS hop sequence (research, PLAN R2d; python fhss_seed / fhss_sequence / uid23_candidates / recover_hops)
uint32_t fhss_seed(int uid2, int uid3, int uid4, int uid5, int ver = 4);
std::vector<int> fhss_sequence(uint32_t seed, int count);
std::vector<std::pair<int, int>> uid23_candidates(int uid4, int uid5, int count,
                                                  const std::vector<std::pair<int64_t, int>>& observations, int ver = 4,
                                                  int uid3 = -1);
// packets: (t_us, channel index); the dict or null
Json recover_hops(const Json& sync, double t_sync_us, int sync_ch, double interval_us, int hop_every, int count,
                  const std::vector<std::pair<double, int>>& packets);

// non-SYNC packets: link-level CRC check (bench 2026-12-08; python crc_init / link_check / ota4_fields / build_packet)
constexpr int kLinkMinPackets = 3;
// (init, bits) that makes this OTA4 (8 B, CRC-14) / OTA8 (13 B, CRC-16) packet's CRC pass
std::optional<std::pair<int, int>> crc_init(const std::vector<uint8_t>& packet);
struct LinkPacket {
  double t_us;
  int init, bits;
};
struct LinkResult {
  std::vector<int> members, nonce_offsets;
  int high = 0, bits = 0;
};
std::optional<LinkResult> link_check(const std::vector<LinkPacket>& packets, double interval_us);
Json ota4_fields(const std::vector<uint8_t>& p, bool uplink);
std::vector<uint8_t> build_packet(const std::vector<uint8_t>& body6, int typ, const std::vector<uint8_t>& uid, int nonce,
                                  int ver = 4);

// control vs telemetry from the slot schedule (research/drone_transmitters/23_control_vs_telemetry.md Part A;
// python tlm_denom / slot_roles / sync_match): the receiver transmits only in slots N % TlmDenom == 0
int tlm_denom(int code);
// single packets (research file 24; python uid5_bit0 / link_stats_shaped / single_role): UID5 bit 0 from the IQ
// polarity where its sign is measured (-1 otherwise), then the slot parity and the content give the role
int uid5_bit0(const std::string& mode, std::optional<bool> iq_inverted);
bool link_stats_shaped(const std::vector<uint8_t>& p);
std::optional<std::pair<std::string, std::string>> single_role(const std::vector<uint8_t>& p, int init, int bit0);
// lo: CRC-seed low bytes, offsets: slot offsets, groups: oscillator group per packet (-1 = unknown for all).
// roles "telemetry" / "control" / "unknown"; denoms of the surviving hypotheses
std::pair<std::vector<std::string>, std::vector<int>> slot_roles(const std::vector<int>& lo, const std::vector<int>& offsets,
                                                                 const std::vector<int>& groups, int bit0 = -1);
bool sync_match(int init, int bits, const Json& sync, int ver, int slot);

// data streams and the CRSF frames they carry (research Part B §2-3.c; python ota4_chunk / reassemble /
// crsf_frames): stubborn-sender chunks rejoined per direction, frames read with their own direction
constexpr int kMaxIndexTelemetry = 127, kMaxIndexControl = 14;
std::optional<std::pair<int, std::vector<uint8_t>>> ota4_chunk(const std::vector<uint8_t>& p, const std::string& role);
struct Chunk {
  int off, idx;
  std::vector<uint8_t> data;
};
struct Message {
  std::vector<int> slot_offsets, indices;
  std::vector<uint8_t> data;
  bool complete = false;
};
std::vector<Message> reassemble(const std::vector<Chunk>& chunks, int max_index);
int crc8_d5(const uint8_t* b, size_t n);
// (role, certainty, basis) of a frame from its type / destination (dest < 0: none)
std::tuple<std::string, std::string, std::string> crsf_role(int typ, int dest);
Json crsf_frames(const std::vector<uint8_t>& buf);

}  // namespace si::rx::rc_link::elrs
