// Bluetooth LE connection packets on the data channels, checked without the connection's parameters (python:
// receivers/rc_link/ble_conn.py): any valid access address, header length ending the packet with the burst, CRCInit
// recovered per packet by running the CRC-24 backwards; verified when >= 2 packets of distinct content share access
// address and CRCInit.
#pragma once

#include <cstdint>
#include <vector>

#include "core/types.hpp"

namespace si::rx::rc_link::ble_conn {

constexpr double kRate = 1e6;

// python dewhiten(bits, ch)
std::vector<uint8_t> dewhiten(const std::vector<uint8_t>& bits, size_t from, int ch);
// python crc_init(pdu, crc): pdu = bits[p0, p0 + m), crc = the next 24 bits
uint32_t crc_init(const std::vector<uint8_t>& pdu, size_t m, const std::vector<uint8_t>& crc_bits, size_t c0);
// python try_decode(y, ofs, ch): null when no candidate
Json try_decode(const cfvec& y, double ofs, int ch);
// python verify_links(decs): same length, nulls kept
std::vector<Json> verify_links(const std::vector<Json>& decs);

}  // namespace si::rx::rc_link::ble_conn
