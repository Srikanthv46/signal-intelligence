// Sync / reference sequences of a blind CP-OFDM link (python: receivers/digital_vtx/sync.py): per-symbol
// Zadoff-Chu test (constant second difference) on the contiguous / even / odd subcarriers of the link's symbol
// grid (plus an off-grid burst-start symbol), clusters by u/L, exact length and root, cadence in the frame.
#pragma once

#include <optional>
#include <vector>

#include "core/types.hpp"
#include "receivers/digital_vtx/blind.hpp"

namespace si::rx::digital_vtx::sync {

// y: the link's slice (centred, `ofs` samples/s, Tu ~ an integer number of samples); runs: the link's bursts.
// -> {"sequences": [...], "n_symbols": n} (python fingerprint)
Json fingerprint(const cdvec& y, double ofs, double tu, double ts, double bw, const std::vector<blind::Run>& runs,
                 std::optional<double> frame_s);

}  // namespace si::rx::digital_vtx::sync
