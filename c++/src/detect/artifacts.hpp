// Receiver artifacts that look like signals (python: detect/artifacts.py): LO leakage at
// DC, IQ-imbalance images, ADC clipping.
#pragma once

#include <optional>
#include <vector>

#include "core/model.hpp"

namespace si::detect {

extern const double kAdcFullScale;  // AD936x 12-bit, as written by signal-vault (raw counts)

Json clipping(const cfvec& x, double full_scale = kAdcFullScale);
void flag_lo_leakage(std::vector<Signal>& sigs, double fc, double df_fine);
// python flag_receiver_spurs(sigs, lines, fs, ppm): a narrow detection on a receiver line (core::spurs) is flagged
// receiver_spur; a wider one that contains a line only records it
void flag_receiver_spurs(std::vector<Signal>& sigs, const Json& lines, double fs, std::optional<double> ppm,
                         double max_bw = 25e3);
void flag_iq_images(std::vector<Signal>& sigs, double fc, double min_rej_db = 15.0);
std::vector<Signal> group_images(std::vector<Signal> sigs);
// python flag_mirrors_and_products(sigs, fc, half_band): final pass over every reported signal (bench 2026-12-16):
// IQ images (only on undecoded energy signals; 8 dB rejection in the outer 10 % of the band, else 15 dB) and
// 2nd-order products at fc +- 2 x a >= 25 dB stronger signal's LO offset (any signal), same burst timing.
// Returns the indices of the signals whose label must be redone.
std::vector<size_t> flag_mirrors_and_products(std::vector<Signal>& sigs, double fc, double half_band);

}  // namespace si::detect
