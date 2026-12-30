// SiK telemetry packets (MAVLink) at low SNR (python receivers/rc_link/sik_lowsnr.py; research, synthetic):
// weak-packet search, two-tone matched filter, coherent h ~ 2 detection, per-frame Chase checked by the radio CRC,
// Golay (23,12) ECC=1 soft decoding. SiK source is BSD-2; Golay implemented from the standard (g = 0xC75).
#pragma once

#include <cstdint>
#include <optional>
#include <vector>

#include "core/types.hpp"

namespace si::rx::rc_link::sik_lowsnr {

extern const std::vector<double> kWeakRates;            // python WEAK_RATES
extern const std::vector<std::pair<double, double>> kBands;  // python BANDS (Hz)
double dev_hz(double rate);                              // python DEV[rate]
double exact_rate(double rate);                          // python EXACT_RATE[rate]

int crc16_sik(const std::vector<uint8_t>& d);
std::vector<uint8_t> golay_encode(const uint8_t* g3);    // 3 bytes -> 6
// soft values (> 0 = 1) of 6 x n coded bytes -> (3 x n bytes, bits corrected, words changed)
struct GolayOut {
  std::vector<uint8_t> data;
  int nfix = 0, changed = 0;
};
GolayOut golay_soft_decode(const double* soft, size_t n);
int golay_enc_table(int v);

// python tone_soft (soft only)
std::vector<float> tone_soft(const cfvec& y, double ofs, double rate, double dev, double cfo);
struct Sync {
  double score;
  int64_t index;
  bool inv;
};
std::vector<Sync> sync_search(const std::vector<float>& soft, double sps, int top = 3);
std::vector<double> soft_bits(const std::vector<float>& soft, double start, double sps, int64_t nbits, int track = 64);
std::vector<double> coherent_soft(const cfvec& y, double ofs, double rate, double dev, double cfo, double start,
                                  bool inv, const std::vector<double>& soft0, int iters = 3, int W = 16);
Json decode_soft(const std::vector<double>& soft);
int64_t packet_bits(const Json& d);

struct Burst {
  double z, f_off, t0, t1;
  std::vector<double> rates;
};
std::vector<Burst> find_bursts(const cfvec& y, double ofs, double z_min = 7.0, int max_n = 12);
struct Weak {
  Json d;
  double start;
  double cfo;
};
// sync_end >= 0: the sync word starts before this sample (python try_weak sync_end)
std::optional<Weak> try_weak(const cfvec& y, double ofs, double rate, int64_t sync_end = -1);

}  // namespace si::rx::rc_link::sik_lowsnr
