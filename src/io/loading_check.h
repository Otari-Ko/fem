#pragma once
#include "io/json/config.h"
#include "bc/boundary_spec.h"

// Inspect active loads only. Return shortest rise time for the wave-passage test.
std::optional<double> checkLoadingHistory(const RunConfig& cfg, const BoundarySpec& spec);
