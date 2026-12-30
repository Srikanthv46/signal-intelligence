// ISO-8601 UTC times of the response (python datetime.fromisoformat, "Z" read as +00:00).
#pragma once

#include <optional>

#include "core/types.hpp"

namespace si::utc {

// -> seconds since the epoch, UTC; nullopt for a missing / unparsable time
std::optional<double> parse_utc(const Json& v);

}  // namespace si::utc
