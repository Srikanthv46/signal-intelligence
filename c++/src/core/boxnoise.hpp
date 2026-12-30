// Noise padding for box mode (python core/boxnoise.py): a detection box surrounded by noise at the box's own level.
// Receivers that measure a burst against the noise just before and after it (rc_link) need that noise; zeros give a
// floor of 0. The floor comes from the box's own periodogram (the quiet bins inside its passband), the padding is
// counter-based pseudo-noise (splitmix64 + Box-Muller, the same samples as Python), band-limited to the passband.
#pragma once

#include <cstdint>
#include <utility>

#include "core/types.hpp"

namespace si::boxnoise {

inline constexpr double kP20Exp = 0.223;     // 20th percentile of an exponential(1) variable
inline constexpr double kMinSnrDb = 10.0;    // a box its signal fills: the floor this far below its mean
inline constexpr uint64_t kSeed = 0x5EEDB0C5ULL;

cdvec pseudo_normal(size_t n, uint64_t seed = kSeed);
double box_floor(const cfvec& x, double fs, double fc, double lo, double hi);
// (the box with n_pad samples of band-limited noise at its floor before and after it; the floor)
std::pair<cfvec, double> noise_padded(const cfvec& x, double fs, double fc, double lo, double hi, size_t n_pad,
                                      uint64_t seed = kSeed);

}  // namespace si::boxnoise
