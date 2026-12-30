// Scoped identity values from one signal's decode fields (python: api/identity.py derive).
#pragma once

#include <string>

#include "core/types.hpp"

namespace si::api {

// decode.fields -> {"unit_ids": [...], "link_ids": [...], "partial_ids": [...], "configured_ids": [...]} (non-empty only)
Json derive_identity(const Json& fields, const std::string& decoder);

}  // namespace si::api
