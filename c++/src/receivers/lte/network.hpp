// LTE cell system information -> operator and network-integrity checks for one block (python:
// receivers/lte/network.py). Operator names: public MCC-MNC listings for India (ITU-T E.212 allocations to MCC
// 404 / 405); a code not in the table is reported as such, never guessed.
#pragma once

#include <optional>
#include <string>

#include "core/types.hpp"

namespace si::rx::lte::network {

// python operator(mcc, mnc): the operator name, or nullopt (codes not in the table, or not integers)
std::optional<std::string> operator_of(const Json& mcc, const Json& mnc);
// python checks(sib1, band): [{check, result: ok | anomaly | info, detail}, ...]
Json checks(const Json& sib1, const std::optional<std::string>& band);

}  // namespace si::rx::lte::network
