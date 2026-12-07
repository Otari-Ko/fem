#pragma once

#include <string>

#include "bc/boundary_spec.h"

// Parse a BoundarySpec from a nlohmann::json document. Schema:
//
//   {
//     "amplitudes": {                              // optional
//       "<name>": { "type": "constant", "value": 1.0 }
//             | { "type": "ramp", "t0": 0, "t1": 1e-3, "v0": 0, "v1": 1 }
//             | { "type": "table", "points": [[t0, v0], [t1, v1], ...] }
//             | { "type": "sine", "omega": 6.28e3, "phase": 0, "amp": 1 }
//             | { "type": "one_minus_cos", "T": 1e-3 }
//             | { "type": "sum", "curves": ["<name1>", "<name2>", ...] }
//             | { "type": "user", "params": { "<key>": <number>, ... } }
//     },
// "sum" adds two or more distinct named curves at each time. Forward
// references and nested sums are allowed, but cyclic references are rejected.
//
// "user" is the hook for hand-written amplitudes: the formula itself lives
// in UserAmplitude::evaluate (src/bc/amplitude_curve.cpp) and may reference
// any numeric parameters supplied under "params" via params_.at("<key>").
// The "params" object is optional — omit it if the formula needs no
// JSON-side knobs.
//     "boundary": [                                // required
//       { "kind": "dirichlet",
//         "group": "<name>",                       // resolved at compile time
//         "fix": ["x", "y"],                       // any subset of {x,y,z}
//         "value": [0.01, 0, 0],                   // 3-vector or scalar
//         "amplitude": "<name>",                   // optional
//         "coordinate_scale": {"axis": "y", "origin": 0, "length": 1} // optional
//       },
//       { "kind": "pressure",
//         "group": "<name>",
//         "value": 1e6,
//         "amplitude": "<name>"                    // optional
//       },
//       { "kind": "nodalForce",
//         "group": "<name>",
//         "value": [0, -1e3, 0],                   // 3-vector
//         "amplitude": "<name>"                    // optional
//       }
//     ]
//   }
//
// "value" for Dirichlet may be a scalar (broadcast across all fixed
// components) or a 3-element array. Components NOT listed in "fix" are
// ignored regardless of what is in "value".
// "coordinate_scale" multiplies the displacement by (X0[axis] - origin) /
// length using the initial node coordinate. Origin defaults to zero.
//
// Group names are NOT resolved here; they are stored verbatim and looked up
// by compileBoundarySpec() when the mesh is available. This decouples spec
// parsing from mesh construction so a spec can be loaded before the mesh
// reader runs.
//
// Throws std::invalid_argument with a human-readable message on any
// schema violation.
BoundarySpec parseBoundarySpecFromJsonString(const std::string& jsonText);
BoundarySpec parseBoundarySpecFromFile(const std::string& path);
