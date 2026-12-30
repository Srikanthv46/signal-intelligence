// HDZero bench (live decoder, C++): equalised cells -> frame copies with soft information.
// Port of bench/hdzero_video/live.py frame_copies (2026-12-18). Our own code (no GPL).
#pragma once
#include <complex>
#include <cstdint>
#include <vector>

namespace hdz {

constexpr int NCAR = 889;          // used carriers -444..444
constexpr int HALFC = 444;
constexpr int FRAME = 426;         // symbols per frame
constexpr int NC = 334180;         // picture cells per frame
constexpr int UC = 62;             // cells per 16 x 8 unit
constexpr int NU = NC / UC;        // 5390 units (60 per row, 90 rows with the last 10 unused)

// low-SNR fixes (bench 2026-12-18), the same environment switches and defaults as live.py:
// HDZ_TRAINW channel-weighted training-copy test + fixed preamble end, HDZ_SIGNREP sign-bit soft information,
// HDZ_ALIGNREL relative copy-alignment acceptance, HDZ_FINEPEN rank penalty of fine-bit flips (< 0: none)
struct LowSnr {
  bool trainw = true, signrep = true, alignrel = true;
  double finepen = 1.5;
  double pemax = 0.21;             // HDZ_PEMAX: no picture above this mean sign-bit error per cell (<= 0: no gate)
};
const LowSnr& lowsnr();

struct Copy {
  int rel = 0;                     // frame index relative to the whole frame
  bool whole = false;              // every symbol inside the block
  bool complete = false;           // every picture symbol inside the block (only preamble symbols may be cut)
  std::vector<uint8_t> w;          // 4-bit word per cell (before descrambling)
  std::vector<int32_t> keys;       // XOR key per cell: (symbol phase) * 1024 + carrier + 512
  std::vector<float> pe;           // error probability (1 = not seen)
  std::vector<double> zi, zq;      // distance to the nearest decision boundary / sigma, I and Q
  std::vector<double> pi, pq;      // their error probabilities qf(zi), qf(zq) (computed once)
  std::vector<uint8_t> mi, mq;     // bit mask of the likeliest alternative, I and Q
  std::vector<double> zfi, zfq;    // distance to the fine-bit boundary / sigma, I and Q
  std::vector<double> pfi, pfq;    // qf(zfi), qf(zfq)
  // filled by the decoder
  std::vector<uint8_t> cells;      // descrambled
  std::vector<uint8_t> have;       // per unit: all 62 cells seen (aligned copies)
  std::vector<double> R;           // per unit: sum of pe
};

// pilot mask: true where (symbol, carrier) is a pilot (frontend.pilot_mask)
std::vector<uint8_t> pilot_mask(int nsym, int p0);

// Z, H: nsym x 889 row-major. Returns the copies (whole frame among them, if found).
std::vector<Copy> frame_copies(const std::vector<std::complex<float>>& Z, const std::vector<std::complex<float>>& H,
                               int nsym, const std::vector<int>& starts, int p0);

}  // namespace hdz
