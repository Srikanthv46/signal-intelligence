// Microwave-oven detector (python: receivers/microwave_oven/detector.py).
//
//   detect(spec, fs, fc) -> Emission family / label "microwave_oven", one per burst
//   detect(x, fs, fc)    -> the same on a locally computed coarse STFT (tests)
//   measure(spec, fs, fc) -> the bursts
//
// A half-wave magnetron emits during one half of every mains cycle and its frequency follows the anode voltage:
// per burst one strong carrier rising a few MHz and falling back (an arch). The detector tracks every narrow peak
// (contrast over the mean of 0.5-1.5 MHz either side) of the energy detector's coarse STFT in 2400-2500 MHz, several
// tracks at once, so a weak oven beside a strong Wi-Fi channel is still seen. Depends on core/ only.
#pragma once

#include <string>
#include <vector>

#include "core/model.hpp"
#include "core/spectrogram.hpp"
#include "core/types.hpp"

namespace si::rx::microwave_oven {

constexpr double kBandLo = 2400e6, kBandHi = 2500e6;
constexpr double kInner = 0.45;            // fraction of fs each side of the centre that is used
constexpr double kRidgeDb = 12.0;          // peak: smoothed excess over the bin's median
constexpr double kContrastDb = 8.0;        // peak: excess over the mean of its sides (kPeakInHz..kPeakSepHz)
constexpr double kPeakInHz = 0.5e6;        // the sides start this far from the peak (the carrier's own width)
constexpr double kPeakSepHz = 1.5e6;       // ... and end this far; peaks of one frame at least this far apart
constexpr size_t kMaxPeaks = 8;            // peaks kept per frame (strongest contrast first)
constexpr double kStepHz = 1.0e6;          // max peak move between frames of one track
constexpr double kGapS = 0.4e-3;           // max gap inside a track
constexpr double kMergeGapS = 1.0e-3;      // pieces of one burst split by a dropout
constexpr double kRunMinS = 2.5e-3, kRunMaxS = 12e-3;
constexpr double kRunFill = 0.8;
constexpr double kSpanMinHz = 1.0e6, kSpanMaxHz = 15e6;
constexpr size_t kTrackHalf = 7;           // running median of the track over 15 ridge frames
constexpr double kExtDb = 9.0;             // extension over the noisy start / end of the half-cycle
constexpr double kExtHz = 4e6;            // around where the track starts / ends; merge distance
constexpr int kExtMiss = 3;
constexpr double kExtMaxS = 2.5e-3;
constexpr double kOnMinS = 3.5e-3, kOnMaxS = 11e-3;
constexpr double kEdgeMinS = 2.5e-3;       // a burst cut by the block edge
constexpr double kMainsTolS = 3e-3;
constexpr size_t kMinBins = 64;
constexpr double kConfPeriodic = 0.8, kConfSingle = 0.6;

struct Burst {
  long a = 0, b = 0;                       // smoothed-frame indices
  double t0 = 0, t1 = 0;                   // s, with the noisy edges
  double c0 = 0, c1 = 0;                   // s, the carrier track (burst spacings)
  bool cut_start = false, cut_end = false;
  double f_lo = 0, f_hi = 0, span = 0;     // Hz (track)
  double level_db = 0;
  std::string shape;
  double peak_pos = 0;
  dvec track;                              // Hz per track frame
};

// python stft_power: the pipeline's coarse STFT (1024-pt Hann, no overlap)
Spectrogram stft_power(const cfvec& x, double fs, double fc, size_t nfft = 1024);
std::vector<Burst> measure(const Spectrogram& spec, double fs, double fc);
std::vector<Emission> detect(const Spectrogram& spec, double fs, double fc);
std::vector<Emission> detect(const cfvec& x, double fs, double fc);

}  // namespace si::rx::microwave_oven
