// 802.11 OFDM at a non-standard clock, at any frequency, in either spectrum orientation
// (python receivers/wifi/ofdm_scaled.py): bursty wideband bands are found on a ~60 kHz
// spectrogram, their OFDM numerology (useful-symbol time from the cyclic-prefix correlation,
// symbol period from its periodicity) gives the 802.11 clock, and the capture is decoded by
// ofdm::WifiDetector as if sampled at fs * 20 MHz / clock, plain and mirrored.
#pragma once

#include <optional>
#include <string>
#include <vector>

#include "core/types.hpp"
#include "receivers/wifi/ofdm_rx.hpp"

namespace si::rx::wifi::scaled {

// python find_bands() band dict
struct Band {
  double f_lo = 0, f_hi = 0;
  int64_t n_frames = 0;
  std::vector<uint8_t> frames;
  size_t frame_len = 0;
  bool merged = false;
};
// python find_bands(x, fs, fc) -> (bands, unions)
std::pair<std::vector<Band>, std::vector<Band>> find_bands(const cfvec& x, double fs, double fc, double thresh_db = 10.0);

// python numerology() dict; `json` holds it in Python's key order
struct Numerology {
  double center_hz = 0, occupied_hz = 0, tu_s = 0, ts_s = 0, guard = 0, cp_corr = 0, cp_corr_over_median = 0,
         symbol_line_over_median = 0;
  std::optional<double> clock_hz, clock_measured_hz, occupied_over_clock;
  std::optional<std::string> reject;
  std::optional<std::string> clock_from;  // python "clock_from": "T_u" (box mode, symbol period unresolved)
  Json json() const;
};
// box (python box): the occupied width is the box's span, and an unresolved symbol period gives the clock from T_u
std::optional<Numerology> numerology(const cfvec& x, double fs, double fc, const Band& band, bool box = false);

// python Link
struct Link {
  double center_hz = 0, clock_hz = 0;
  bool inverted = false;
  Numerology numerology;
  std::vector<ofdm::Packet> packets;  // real units
  size_t n_rejects = 0;
};
// python scan(x, fs, fc)
std::vector<Link> scan(const cfvec& x, double fs, double fc, size_t max_bands = 12, size_t max_unions = 4);

// python scan_bands(x, fs, fc, bands, gate_power, valid_end, half_hz, box): numerology, then the time-scaled decode
// of each band. Box mode: gate_power false, valid_end = where the box's samples end, half_hz = the box's passband
// half-width about fc (subcarriers beyond it erased), box true.
struct ScanOpts {
  bool gate_power = true;
  int64_t valid_end = -1;
  std::optional<double> half_hz;
  bool box = false;
};
std::vector<Link> scan_bands(const cfvec& x, double fs, double fc, const std::vector<Band>& bands,
                             const ScanOpts& opts = {});
// python _spectrogram_len(fs) / box_band(n, fs, f_lo, f_hi): a band for one box, every frame active
size_t spectrogram_len(double fs);
Band box_band(size_t n, double fs, double f_lo, double f_hi);

}  // namespace si::rx::wifi::scaled
