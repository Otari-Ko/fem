# Building without MCT and adding your own material

## Building without the MCT library

The MCT material library (`models-constructor`) is optional. The CMake option
`FEM_WITH_MCT` controls it:

| value | behavior |
|---|---|
| `AUTO` (default) | use MCT if found at `MCT_REPO_PATH`, otherwise build without it |
| `ON` | require MCT; configure fails if it is missing |
| `OFF` | never use MCT |

Without MCT the solver, all tests and `fem_run` work as usual with the
built-in `neo_hookean` material. Only the `"type": "mct"` material in the JSON
config is unavailable (it reports an error at startup).

```bash
cmake -S . -B build                      # AUTO: no MCT on this machine -> built-in materials only
cmake --build build -j
cd build && ctest -E beam                # beam-bending tests take hours, skip them
./fem_run ../examples/cook_membrane.json
```

Dependencies: CMake ≥ 3.16, a C++20 compiler, Eigen 3.4 and nlohmann/json.
If Eigen or nlohmann/json are not installed, CMake downloads them automatically.

## Adding your own material

A material is a subclass of `MaterialModel` (`src/material/material_model.h`)
that maps the deformation gradient `F` to the 2nd Piola-Kirchhoff stress
`Pk2nd`. The elements do everything else (Pk1st, internal force, Cauchy
stress for output). `src/material/neo_hookean.{h,cpp}` is a complete example.

Stress naming used throughout the code: `Pk2nd` = 2nd Piola-Kirchhoff,
`Pk1st` = 1st Piola-Kirchhoff, `S` = Kirchhoff, `T` = Cauchy.

### 1. Write the class

`src/material/my_material.h`:
```cpp
#pragma once

#include <memory>

#include "core/types.h"
#include "material/material_model.h"

class MyMaterial : public MaterialModel {
public:
	MyMaterial(double param1, double param2);

	// Main call, once per Gauss point per time step. May update history in
	// `state`; `dt` is the time step (ignore it for hyperelastic laws).
	Matrix3d computeStressPk2nd(
		const Matrix3d& F,
		MaterialState& state,
		double dt) override;

	// Same stress, but must NOT change `state` (used for the plane-stress
	// F33 iteration). For a hyperelastic law just call computeStressPk2nd.
	Matrix3d computeStressPk2ndProbe(
		const Matrix3d& F,
		const MaterialState& state) override;

	// Creates the per-Gauss-point history object.
	std::unique_ptr<MaterialState> createState() const override;

private:
	double param1_;
	double param2_;
};
```

Rules:

- `F` is always 3×3, also in 2D (the element fills in `F33`).
- Return a **symmetric** `Pk2nd`.
- Density is not a material parameter — it is set once in `mesh.density`.
- No tangent (CTO) is needed: the solver is explicit.
- `dt == 0.0` means "evaluate the stress, do not advance history". The solver
  passes it once before the first step (to compute the initial
  acceleration). A history-dependent law must return the stress at the
  current internal variables without changing them and must not divide by
  `dt` in that case.

**History variables** (plasticity, damage, viscosity): derive a state class
from `MaterialState`, put the internal variables in it, return it from
`createState()` and `static_cast` the `state` argument to it inside
`computeStressPk2nd`. Optionally set `state.odqvist` (accumulated plastic
strain) — it is written to the VTU output.

### 2. Add the source file to the build

In `CMakeLists.txt`, add the `.cpp` to the `fem_core` library:
```cmake
add_library(fem_core STATIC
	src/material/neo_hookean.cpp
	src/material/my_material.cpp
	...
```

### 3. Register the JSON type

In `src/io/json/config.cpp`, function `buildMaterial`, add a branch next to
`neo_hookean`:
```cpp
#include "material/my_material.h"
...
	if (type == "my_material") {
		const auto& p = j.at("params");
		return std::make_shared<MyMaterial>(
			p.at("param1").get<double>(),
			p.at("param2").get<double>());
	}
```

### 4. Use it in a config

```json
"materials": {
	"body": {
		"type":   "my_material",
		"params": { "param1": 1.0, "param2": 2.0 }
	}
}
```

An optional `"orientation": {"type": "cylindrical", "axis": "Z", "origin": [0,0,0]}`
inside the material entry rotates `F` into a local material frame
(1 = radial, 2 = axial, 3 = circumferential) before your law is called — useful
for anisotropic materials. Per-region orientations are supported with one
or several material entries. Bunge angles and per-grain CSV files are described
in [crystal_plasticity.md](crystal_plasticity.md).

### Checking a new material

The cheapest check is a single-element uniaxial test (see
`tests/test_uniaxial_3d.cpp`): for small strain (ε < 0.01) the stress should
match linear elasticity with the same small-strain moduli within ~1%.
