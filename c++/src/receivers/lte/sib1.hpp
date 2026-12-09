// LTE SIB1 decoder (python: receivers/lte/sib1.py): PCFICH -> PHICH/PDCCH REGs -> DCI 1A/1C (SI-RNTI) -> PDSCH
// -> turbo -> SIB1.
//
// Implemented from 3GPP TS 36.211 (6.7 PCFICH, 6.9 PHICH mapping, 6.8 PDCCH, 6.2.3 VRB->PRB, 6.3/6.4 PDSCH),
// TS 36.212 (5.3.4 CFI, 5.3.3 DCI formats 1A/1C, 5.1.3.2 turbo code + QPP interleaver, 5.1.4.1 rate matching),
// TS 36.213 (7.1.6.3 resource allocation type 2, 7.1.7 TBS tables, 9.1.1 common search space),
// TS 36.321 5.3.1 (SIB1 redundancy version) and TS 36.331 (SystemInformationBlockType1, UPER). Depends on core/
// and receivers/lte only.
#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "core/dsp.hpp"
#include "core/types.hpp"
#include "receivers/lte/cellsearch.hpp"
#include "receivers/lte/pbch.hpp"

namespace si::rx::lte::sib1 {

using pbch::Bits;

constexpr uint32_t kSiRnti = 0xFFFF;

// 36.211 Table 6.2.3.2-1: N_gap,1 (gap2 false) / N_gap,2 (gap2 true; -1 = None)
int n_gap(int n_rb, bool gap2 = false);
int rbg_size(int n_rb);

// ---------------------------------------------------------------- control region geometry
int reg_size(int l, int n_ports, const std::string& cp);
std::vector<int> reg_res(int k0, int l, int n_ports, const std::string& cp, int pci);
std::vector<int> pcfich_regs(int n_rb, int pci);
// python phich_regs: (l, k0) of every PHICH REG in mapping-unit order
std::vector<std::pair<int, int>> phich_regs(int n_rb, int pci, const std::string& ng, const std::string& duration,
                                            const std::string& cp, int n_ports, int m_i = 1);
std::vector<std::pair<int, int>> pdcch_regs(int n_rb, int pci, int n_sym, int n_ports, const std::string& cp,
                                            const std::vector<std::pair<int, int>>& phich);

// ---------------------------------------------------------------- DCI
int ceil_log2(double n);
std::pair<int, int> dci_sizes(int n_rb, const std::string& duplex);  // nominal (1A, 1C) payload sizes
std::pair<int64_t, int64_t> riv_decode(int64_t riv, int64_t n);
int vrb_count(int n_rb, int distributed, bool gap2);
// python parse_1a / parse_1c: the dict as ordered Json (keys in Python's order)
Json parse_1a(const Bits& a, int n_rb, const std::string& duplex);
Json parse_1c(const Bits& a, int n_rb);
// python vrb_to_prb: PRB of each VRB in (even slot, odd slot)
std::pair<std::vector<int64_t>, std::vector<int64_t>> vrb_to_prb(const std::vector<int64_t>& vrbs, int n_rb,
                                                                  int distributed, bool gap2);

// ---------------------------------------------------------------- turbo code
std::vector<int64_t> qpp(int K);
bool qpp_has(int K);
// python _maxlog_map (window-parallel max-log-MAP, W = max(16, ceil(T/32)), 24 steps of overlap)
dvec maxlog_map(const dvec& ls, const dvec& lp, const dvec& la, const double tail_s[3], const double tail_p[3]);
struct TurboOut {
  Bits bits;
  int iterations = 0;
  bool crc_ok = false;
};
// python turbo_decode(d_llr (3, K+4), K, F, n_iter, crc_check)
TurboOut turbo_decode(const dmat& d_llr, int K, int F = 0, int n_iter = 8,
                      const std::function<bool(const Bits&)>& crc_check = nullptr);
// python turbo_rm_index(K, E, rv, F): flat indices into d (3*(K+4))
std::vector<int64_t> turbo_rm_index(int K, int64_t E, int rv, int F = 0);
// python code_block_params(tbs): (K, F), single code block
std::pair<int, int> code_block_params(int tbs);

// ---------------------------------------------------------------- SIB1 (UPER)
// python parse_sib1: ordered Json; throws std::runtime_error("SIB1 truncated") / std::out_of_range
Json parse_sib1(const Bits& bits);

// ---------------------------------------------------------------- receiver
struct CfiOut {
  int cfi = 0;
  double scores[3] = {0, 0, 0};
  double margin = 0;
};
CfiOut cfi(pbch::Grid& g, int fi, int sf, const std::vector<cfmat>& Hs, int n_ports);
// python _pdcch_llr: (descrambled LLRs, number of CCEs)
std::pair<dvec, int> pdcch_llr(pbch::Grid& g, int fi, int sf, const std::vector<cfmat>& Hs, int n_ports, int n_sym,
                               const std::vector<std::pair<int, int>>& phich);
struct DciCand {
  std::string fmt;
  int size = 0, cce = 0, L = 0;
  Bits bits;
  double agree = 0;
};
// python _search_dci (common search space, SI-RNTI)
std::optional<DciCand> search_dci(const dvec& llr, int n_cce, int n_rb, const std::string& duplex,
                                  uint32_t rnti = kSiRnti);
// python _pdsch_res: (l, k) in mapping order
std::vector<std::pair<int, int>> pdsch_res(const pbch::Grid& g, int sf, int n_sym_ctrl,
                                           const std::vector<int64_t>& prb0, const std::vector<int64_t>& prb1,
                                           int n_ports, int sync_excl = 72);
int sib1_rv(int sfn);

struct Occasion {
  Json f = Json::object();  // python occasion dict without the timings (keys in Python's order)
  std::vector<dmat> soft;   // soft codeword per estimator variant (popped before return in Python)
};
struct Sib1Result {
  int n_rb = 0, n_ports = 0;
  std::vector<Occasion> occasions;
  std::optional<Json> combined;  // {"n", "crc24a_ok", "iterations"[, "sib1"]}
  std::optional<Json> sib1;
  std::vector<std::string> notes;
  // run time (ms) per stage, not reported: fe (grid + CFO), chest, pcfich, pdcch, pdsch, total
  double t_fe_ms = 0, t_chest_ms = 0, t_pcfich_ms = 0, t_pdcch_ms = 0, t_pdsch_ms = 0, t_total_ms = 0;
};
struct RawIq {
  std::shared_ptr<const cfvec> x;
  double fs = 0, fc = 0;
};
// python decode_sib1(ch, cell, mib, grid6, timing, iq)
Sib1Result decode_sib1(const Channelizer& ch, const Cell& cell, const pbch::Mib& mib, const pbch::Grid* grid6,
                       const pbch::CellTiming* timing = nullptr, const RawIq* iq = nullptr);

}  // namespace si::rx::lte::sib1
