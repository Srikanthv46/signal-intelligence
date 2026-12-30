// GSM BCCH carrier receiver (python: receivers/gsm/sch.py): FCCH tone search, SCH
// differential-GMSK demodulation, Viterbi, CRC-10, BSIC / frame number fields.
// Signals are at kOfs (4 samples per symbol). Depends on core/ only.
#pragma once

#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "core/spectrogram.hpp"
#include "core/types.hpp"

namespace si::rx::gsm {

constexpr double kRsym = 1625e3 / 6;  // 270.833 ksym/s
constexpr int kSps = 4;
constexpr double kOfs = kRsym * kSps;
constexpr double kFFcch = kRsym / 4;  // +67.708 kHz

const std::vector<std::string>& gsm_bands();  // python GSM_BANDS
// python _arfcn_freq(f): (ARFCN, downlink carrier Hz) or nullopt
std::optional<std::pair<int, double>> arfcn_freq(double f);

// python weak_carriers(det, lo, hi) (bench 2026-12-23): bands whose 34 ms mean power stays >= kWeakExcessDb over
// the coarse floor across >= 180 kHz; a trigger only (ARFCNs from it are reported with a confirmed FCCH)
constexpr double kWeakExcessDb = 1.0;  // python WEAK_EXCESS_DB
constexpr int kWeakMaxArfcns = 40;     // python WEAK_MAX_ARFCNS
struct WeakCarrier {
  double f0, f1, excess_db;
};
std::vector<WeakCarrier> weak_carriers(const DetectResult& det, double lo, double hi);
// python carrier_snr_db(det, f): one 200 kHz channel's SNR from the coarse spectrogram (triggered ARFCNs)
double carrier_snr_db(const DetectResult& det, double f, double half = 100e3);

struct Fcch {
  int64_t start;
  double cfo, purity;
};
constexpr int64_t kFcchWin = static_cast<int64_t>(0.4e-3 * kOfs);  // python FCCH_WIN
constexpr size_t kFcchNfft = 2048;                                   // python FCCH_NFFT
constexpr double kFcchPurStrong = 0.5;  // python FCCH_PUR_STRONG: accepted on the tone alone
constexpr double kFcchPurWeak = 0.2;    // python FCCH_PUR_WEAK: needs the SCH training sequence / CRC too
constexpr double kFcchScreen = 0.3;     // python FCCH_SCREEN
// python find_fcch(y, win, min_pur): complex64 (slice) or complex128 (CFO-corrected) input
std::optional<Fcch> find_fcch(const cfvec& y, int64_t win = kFcchWin, double min_pur = kFcchPurStrong);
std::optional<Fcch> find_fcch(const cdvec& y, int64_t win = kFcchWin, double min_pur = kFcchPurStrong);
// python find_fcch_cfo(y, max_cfo, min_pur): FCCH with an unknown carrier offset (|cfo| <= max_cfo)
std::optional<Fcch> find_fcch_cfo(const cfvec& y, double max_cfo, double min_pur = kFcchPurStrong);
// python fcch_cfo_refine(y, s0, cfo): CFO from 560 samples of the burst, 16384-point spectrum, +-600 Hz
double fcch_cfo_refine(const cfvec& y, int64_t s0, double cfo);

struct Sch {
  dvec soft;   // 78 coded-bit soft values, positive = 0
  int ts_match = 0;
  int64_t sample = 0;
};
// python demod_sch(y, start) on the CFO-corrected (complex128) signal
std::optional<Sch> demod_sch(const cdvec& y, int64_t start);
// coherent SCH receiver (python demod_sch_mlse, bench 2026-12-23): TS sync, least-squares channel, max-log BCJR
constexpr double kSchCorrMin = 0.40;  // python SCH_CORR_MIN
struct SchSync {
  int64_t sample;
  double corr;
};
std::optional<SchSync> sch_sync(const cdvec& y, int64_t start, int search = 20);  // python sch_sync
struct SchMlse {
  dvec soft;  // 78 coded-bit LLRs, positive = 0
  double ts_corr = 0;
  int64_t sample = 0;
};
std::optional<SchMlse> demod_sch_mlse(const cdvec& y, int64_t start, int search = 20);
std::vector<int> viterbi(const dvec& soft);       // 39 bits
bool crc10_ok(const std::vector<int>& bits25, const std::vector<int>& par10);
Json sch_fields(const std::vector<int>& b);       // python sch_fields (dict order)

}  // namespace si::rx::gsm
