# CLAUDE.md — FEM Solver Project Instructions

## Project Overview

You are building an explicit nonlinear FEM (Finite Element Method) solver in C++ for solid mechanics problems with large deformations. The project is developed iteratively — one iteration at a time, each ending with a compilable, testable deliverable.

**Theoretical foundation:** P. Wriggers, "Nonlinear Finite Element Methods", Springer, 2008. The book PDF is NOT stored in this repository (copyright). Its location on disk will be provided by the user at the start of the session. All formulas referenced below use the numbering from this book.

**The solver must support:**
- Total Lagrangian formulation
- Large deformations (geometric nonlinearity)
- Physical nonlinearity (pluggable material models via an existing C++ material library)
- Multiple problem dimensions: plane strain, plane stress, axisymmetric, full 3D
- Explicit central difference time integration (architecture must allow easy addition of implicit Newmark and quasi-static Newton-Raphson later)
- 4-node quad (2D) and 8-node hex (3D) elements with single Gauss point + hourglass stabilization as primary elements (architecture must allow other elements later, but Quad4 and Hex8 are the priority)
- Pressure boundary conditions (follower loads — load direction depends on deformation)
- Nonlocal damage delocalization (Gauss points exchange damage information)
- VTK output for ParaView visualization (.vtu + .pvd time series)

---

## Stress Tensor Naming Convention

**CRITICAL — use these names consistently in all code, variables, comments, and output:**

| This project's name | Variable name | Wriggers notation | Wriggers formula |
|---|---|---|---|
| 2nd Piola-Kirchhoff | `Pk2nd` | S | (3.104) |
| 1st Piola-Kirchhoff | `Pk1st` | P | (3.83) |
| Kirchhoff stress | `S` | τ (tau) | (3.84) |
| Cauchy stress | `T` | σ (sigma) | (3.83) |

Relations (Wriggers 3.83–3.84):
```
Pk1st = F * Pk2nd              // P = F S  (book notation)
T = (1/J) * Pk1st * F^T        // σ = J⁻¹ P F^T
S = J * T = Pk1st * F^T         // τ = J σ = P F^T
```

When reading the Wriggers book, mentally substitute:
- Book's "S" → our `Pk2nd`
- Book's "P" → our `Pk1st`
- Book's "τ" → our `S` (Kirchhoff)
- Book's "σ" → our `T` (Cauchy)

---

## Build System and Dependencies

- **Build system:** CMake (minimum version 3.16)
- **C++ standard:** C++17 (or C++20 if it simplifies code — your choice, but be consistent)
- **Linear algebra:** Eigen 3.4+. Use `find_package(Eigen3)` in CMake. If not found, fetch via `FetchContent` from GitLab mirror.
- **JSON config:** nlohmann/json (header-only, fetch via `FetchContent` if not found)
- **Testing:** Simple `main()` test executables (no GoogleTest). Each test is a separate CMake target.
- **Comments:** English only

---

## Code Style

Follow the style of the MCT material library (see `external/mct-models/`). Key rules:

- **Indentation:** Tabs (not spaces)
- **Braces:** Opening brace on the same line as the statement
- **Naming:**
  - Classes/types: `PascalCase` (`MaterialModel`, `Quad4Element`, `GaussPoint`)
  - Member functions: `camelCase` (`computePk2nd`, `computeInternalForce`, `numNodes`)
  - Local variables: `camelCase` (`deformGrad`, `stressVoigt`, `elemVolume`)
  - Member variables: `camelCase` with no prefix (`density`, `waveSpeed`) or trailing underscore for private (`density_`)
  - Constants/enums: `PascalCase` (`PlaneStrain`, `ThreeDimensional`)
- **Loop indices:** Use `int64_t` with `std::ssize()` for signed-size iteration:
  ```cpp
  for (int64_t i = 0; i < std::ssize(nodes); ++i) {
  ```
- **Includes:** Group as: standard library, then third-party (Eigen, nlohmann), then project headers. Blank line between groups.
- **Header guards:** `#pragma once`
- **Auto:** Use `auto` for iterators and complex template types, not for simple types like `double` or `int`.

Example (matches MCT library style):
```cpp
#pragma once

#include <vector>
#include <memory>

#include <Eigen/Dense>

#include "material/material_state.h"

class StVenantKirchhoff : public MaterialModel {
public:
	StVenantKirchhoff(double youngModulus, double poissonRatio, double rho);

	Eigen::Matrix3d computeStressPk2nd(
		const Eigen::Matrix3d& F,
		MaterialState& state) const override;

	std::unique_ptr<MaterialState> createState() const override;
	double density() const override { return rho; }
	double waveSpeed() const override;

private:
	double lambda;
	double mu;
	double rho;
};
```

---

## MCT Material Library Setup

The MCT material models live in a **separate repository** (`models-constructor`) and are linked as a **pre-compiled shared library** with headers pulled directly from the MCT repo on disk. They are NOT part of this project's source code, and NOTHING is copied into FEM — MCT lives at exactly one location.

### CMake integration:
```cmake
set(MCT_REPO_PATH "$ENV{HOME}/my_programs/nsu_matmodel_repo/models-constructor"
	CACHE PATH "Path to the MCT (models-constructor) source repo")

add_library(mct_models SHARED IMPORTED)
set_target_properties(mct_models PROPERTIES
	IMPORTED_LOCATION ${MCT_REPO_PATH}/build/libmaterialModels.so
	INTERFACE_INCLUDE_DIRECTORIES ${MCT_REPO_PATH}/src
)
target_link_libraries(fem_core PUBLIC mct_models)
```

Override with `-DMCT_REPO_PATH=/path/to/models-constructor` on CI or other machines.

### Workflow when MCT changes:
1. Edit any MCT source.
2. Rebuild MCT: `cmake --build ${MCT_REPO_PATH}/build`.
3. Rebuild FEM normally. CMake include-dependency tracking picks up MCT header timestamps and recompiles affected FEM TUs automatically. No manual sync, no `cp` step.

### Departure from previous setup (2026-05-13)

There used to be a `external/mct-models/{include,lib}/` snapshot of MCT, kept in sync by hand. That was abandoned because (a) ~150 .h files duplicated, (b) the snapshot drifted whenever someone forgot to re-copy, (c) the `.so` and headers risked falling out of sync version-wise. Direct path is simpler and the only physical copy is the one in the MCT repo itself.

### Editing MCT from FEM side

Adding new methods to MCT (e.g. the `feaInterfaceExplicit`/`feaInterfaceProbe` we landed during FEM integration) is fine when they are **purely additive** — symmetric counterparts of existing methods, no semantic changes to anything that already exists. Don't modify existing MCT contracts (signature changes, semantics swaps); those belong in a coordinated MCT version bump.

---

## Key Formulas Quick Reference

When implementing, refer to these Wriggers formulas. Remember: **Wriggers' S = our Pk2nd, Wriggers' τ = our S, Wriggers' σ = our T**.

| What | Formula (our notation) | Wriggers | Page |
|------|------------------------|----------|------|
| Deformation gradient | F = ∂x/∂X | (3.6) | p.21 |
| F from shape functions | F = j_e J_e^{-1} | (4.5) | p.107 |
| Shape func deriv in X | ∇X N_I = J_e^{-T} ∇ξ N_I | (4.10) | p.108 |
| Green-Lagrange strain | E = ½(F^T F - I) | (3.15) | p.24 |
| Pk2nd from potential | Pk2nd = 2ρ₀ ∂ψ/∂C | (3.104) | p.41 |
| Pk1st from Pk2nd | Pk1st = F Pk2nd | (3.83) | p.37 |
| Cauchy stress T | T = J⁻¹ F Pk2nd F^T | (3.83) | p.37 |
| Kirchhoff stress S | S = J T = Pk1st F^T | (3.84) | p.37 |
| StVK constitutive | Pk2nd = Λ tr(E) I + 2μ E | (3.121) | p.51 |
| NeoHookean Cauchy | T = Λ/(2J)(J²-1)I + μ/J(b-I) | (3.120) | p.46 |
| Internal force (Total Lagrangian) | r_I = ∫ B_Lᵀ Pk2nd_voigt det(Je) dΩ₀ | (4.97) | p.135 |
| B_L matrix 2D/3D | Dense, entries F_{iI}·∂N/∂X_J | (4.93)+(4.94) | p.133–134 |
| B_L matrix axisym | With hoop term | (4.116) | p.139 |
| Quad4 shape functions | N_I = ¼(1+ξ_Iξ)(1+η_Iη) | (4.28) | p.114 |
| Hex8 shape functions | N_I = ⅛(1+ξ_Iξ)(1+η_Iη)(1+ζ_Iζ) | (4.40) | p.119 |
| Jacobian 2D | J_e 2×2 | (4.35) | p.115 |
| Jacobian 3D | J_e 3×3 | (4.45) | p.120 |
| 2D Gauss points | 1-pt and 2×2 | Table 4.2 | p.117 |
| 3D Gauss points | 1-pt and 2×2×2 | Table 4.4 | p.122 |
| Lumped mass (scaling) | M_II = θ_e M_II, θ_e = M_e/ΣM_II | (4.61) | p.127 |
| Explicit CD algorithm | u,a,v update | (6.14)–(6.15) | p.210 |
| CFL criterion | Δt ≤ δ h/cL, δ=0.2–0.9 | (6.17)–(6.18) | p.211 |
| Axisym F33 | F33 = x1/(x1-u1) | (4.114) | p.139 |
| Axisym integration | multiply by 2πr | (4.117) | p.139 |
| Pressure normal (2D) | n̂ = [-x₂,ξ ; x₁,ξ] | (4.142) | p.145 |
| Pressure normal (3D) | n̂ = φ,ξ × φ,η | (4.136) | p.144 |
| Pressure force | r_A = ∫ p̂ N_A n̂ dξ | (4.144) | p.145 |
| Nonlocal averaging | d̄(X) = (1/Vr)∫ d ψ dV | (3.182) | p.59 |
| Tangent stiffness | K_T = K_geom + K_mat | (4.76) | p.130 |

---

## MCT Material Library Interface

The MCT library is pre-compiled and linked as a static library (see "MCT Material Library Setup" above). **DO NOT modify these header files.**

```cpp
// base_model.h — key methods:
class BaseFEAModel {
	virtual Matrix computePk2nd(const Matrix& C) = 0;           // returns Pk2nd(C)
	virtual Matrix6 computeCTO(const Matrix& C, ...) = 0;       // dPk2nd/dC — EXPENSIVE!
	virtual void computeNewIntVariables(const Matrix& C, double dt) = 0;
	virtual void refreshIvars() = 0;
	virtual void setIntVariables(const double* ivars) = 0;
	virtual void getIntVariables(double* ivars) const = 0;
	virtual int getNumIntVariables() const = 0;
};
```

**CRITICAL RULES for MCT integration:**
1. **DO NOT call `computeCTO()` in the explicit solver.** It computes the full consistent tangent — very expensive and unnecessary for explicit time integration.
2. **DO NOT use `feaInterface()`** from `model_wrapper.h` for explicit — it always calls `computeCTO()` internally. Write a free function or adapter that calls model methods directly without CTO.
3. **DO NOT use `mct_mat_model()`** from `mct_mat_model_interface.cpp` — it subtracts ivars for MSC.MARC.
4. **DO NOT modify MCT header files.** New functionality goes in the FEM solver code.
5. **One `FeaModelWrapper` per thread** — `setIntVariables` mutates model state.

**Correct explicit flow (implement as a free function in the FEM solver):**
```cpp
// src/material/mct_explicit_interface.h — OUR code, not MCT's
Matrix computePk2ndExplicit(FeaModelWrapper& wrapper, const Matrix& C1,
	const double dt, const double* ivarsIn, double* ivarsOut)
{
	Matrix Pk2nd = Matrix::Zero();
	int64_t offset = 0;
	for (auto& model : wrapper.models) {
		model->setIntVariables(ivarsIn + offset);
		model->computeNewIntVariables(C1, dt);
		model->getIntVariables(ivarsOut + offset);
		Pk2nd += model->computePk2nd(C1);    // NO computeCTO() here!
		offset += model->getNumIntVariables();
	}
	return Pk2nd;
}
```

---

## Iteration Plan

### ITERATION 1: Minimal Working Prototype (Quad4 + Hex8, Explicit)

**Goal:** Compilable solver running single-element uniaxial tension for Quad4 (2D plane strain) and Hex8 (3D) with explicit time integration, single Gauss point, and VTK output.

**Material interface:** `computeStressPk2nd(F, state)` returns Pk2nd. **No CTO/tangent computation.**

**Elements:** Quad4 and Hex8 only. Both use 1 Gauss point.

**Internal force computation per Gauss point** (same structure for Quad4 and Hex8, pure Total Lagrangian form, **Pk1st-based** since 2026-04-29):
1. Pull `dN/dX` and `det(J_e)` from the per-GP **reference cache** (filled once by `ElementBase::initializeReferenceCache` from `J_e = X_ref^T · dN/dξ` and `dN/dX = dN/dξ · J_e^{-1}`, Wriggers (4.10) / (4.35) / (4.45) — constant under the Total Lagrangian invariant, never recomputed in the time loop).
2. Read the per-element nodal displacement matrix `udisp` directly from the global `u` vector (no roundtrip through `xcur = X + u`).
3. Compute `F = I + udisp^T · dN/dX` — i.e. `F = I + Grad u`, Wriggers (3.6). Fixed-size matrices, fully vectorized.
4. For 2D: expand F to 3×3 via ProblemType (PlaneStrain F_33 = 1; PlaneStress Newton on F_33 to drive Pk2nd_33 → 0; Axisymmetric F_33 = x_1 / X_1).
5. Call `material.computeStressPk2nd(F, state)` → `Pk2nd` (symmetric).
6. Compute `Pk1st = F · Pk2nd` — Wriggers (3.83). One 3×3 matrix product, replaces the entire B_L assembly.
7. Internal force: `f^A_i = ∫ Pk1st_{iJ} · ∂N_A/∂X_J · dV_0` — single matrix product `dNdX · Pk1st_inplane^T` produces the (NumNodes × Dim) local force matrix in one go. **No B_L matrix, no Voigt unpacking.** dV_0 includes ProblemType-specific factors (1 for PlaneStrain/PlaneStress, 2π·X_1 for Axisymmetric, Wriggers 4.117).
8. Axisymmetric only — add hoop contribution from `δF_33 = N_A/X_1 · δu_1^A` (Wriggers 4.114): `f^A_1 += ∫ Pk1st_{33} · N_A · 2π · det(J_e) · w` (the X_1 cancels exactly with dV_0 = 2π·X_1·dA_0).

**Why Pk1st instead of B_L · Pk2nd_voigt:** The Pk1st form is the natural discretization of `δW_int = ∫ P : δF dV_0` (Wriggers 3.99). It collapses the per-GP postlude to a single tensor contraction (~30–50% fewer FLOPs than B_L · Pk2nd_voigt), unifies PlaneStrain / PlaneStress / Axisymmetric / 3D into one code path, and generalizes trivially to any new element shape (Tri3, Tet4, Q8…). The **material interface stays Pk2nd-based** — Pk1st = F · Pk2nd is computed locally in the element, preserving MCT compatibility (Iter 3+) and the Iter 5 implicit tangent path (where K_mat = ∫ B_L^T · ∂Pk2nd/∂E · B_L will reintroduce B_L, but only inside the K_T assembly, not in the explicit residual). The previous Pk2nd · B_L implementation is archived in `experiments/pk2nd_BL_reference/` for reference and as a verification oracle.

**Tests:** test_uniaxial_2d (Quad4) and test_uniaxial_3d (Hex8).

**Verification:** For small ε < 0.01, stress ≈ analytical within 1%.

---

### ITERATION 2: Hourglass Control + Problem Dimensions + NeoHookean

**Adds:**
- Ganzenmüller hourglass control for Quad4 and Hex8
- PlaneStress (iterative F33), Axisymmetric — Wriggers (4.114)
- NeoHookean material — Wriggers (3.120)
- Multi-element grids
- Patch test + beam bending test

---

### ITERATION 3: MCT Library Integration + Pressure BC

**Adds:**
- MctAdapter with `feaInterfaceExplicit()` (no CTO)
- Pressure boundary conditions — Wriggers (4.142)–(4.144)
- Gmsh reader
- Cylinder inflation test

---

### ITERATION 4: Nonlocal Damage Delocalization

**Adds:**
- NonlocalAverager — Wriggers (3.182), staggered approach
- Three additive virtuals on `BaseFEAModel` for damage access:
  `getNumDamageScalars()`, `getDamageScalars(out)`, `setDamageScalars(in)`,
  all with `no-op` defaults so non-damage models stay valid without edits.
  Aggregated through `FeaModelWrapper::{count,read,write}DamageScalars`,
  surfaced on the FEM side via parallel virtuals on `MaterialModel`.
  Delocalizer works per-channel on a flat damage vector — no knowledge of
  CRD direction structure leaks out of MCT. **Supersedes the earlier
  "No changes to BaseFEAModel interface" plan** — see
  `memory/project_mct_damage_delocalization_plan.md`.
- Mesh-independence test

---

### ITERATION 5: Implicit Solver (Future)

**Adds:**
- Newmark implicit, Newton-Raphson quasi-static
- NOW CTO is computed — computeCTO() called, feaInterface() with CTO used
- Tangent stiffness K_T — Wriggers (4.76)
- Sparse matrix assembly and solve

---

## Material Ownership

Materials are **element-owned** (since 2026-04-29). Each `Element` keeps a `std::shared_ptr<MaterialModel>` set via `Element::setMaterial(material)` and exposed via `Element::material()`. Compute methods do NOT take a material parameter — the element looks up its own material in the inner loop.

`Mesh` holds a `std::vector<std::shared_ptr<MaterialModel>>` registry. The single-material constructor pushes one entry and propagates it to every element via `setMaterial`. Multi-material support is reached by extending the gmsh reader to expose per-element physical-group tags and calling `setMaterial` per group — no API changes required.

This keeps a single Mesh capable of holding heterogeneous materials (rubber + steel, bulk + inclusion) in the same way it already holds heterogeneous element shapes (Quad4 + Tri3 + Hex8 in the future).

**Density is NOT a material parameter.** It is a kinematic body property (used only by the lumped-mass assembly), so it lives once on the `Mesh` (`Mesh::density()`, set via the `Mesh` constructor / `readGmshMesh(... double density, ...)`) and is threaded into `Element::computeLumpedMass(X0, density, mLocal)` as an explicit parameter. `MaterialModel` has no `density()` method. `NeoHookean(mu, k)` — two args, not three. Per-region density would require an `Element::setDensity` parallel to `setMaterial`; the present design is the simpler "uniform-density body" choice.

---

## CLI Driver: fem_run

The single-file CLI driver lives in `apps/fem_run.cpp`. Usage:
```bash
./fem_run examples/cook_membrane.json
```

Reads one JSON config (mesh path, materials, BCs, time stepping, output spec, optional probes), runs the explicit-CD solver, writes VTK time series and optional CSV probes. Single linear file — every step is a numbered block with an echo line so the runtime log doubles as a roadmap of the pipeline.

Schema lives at the top of the file; example: `examples/cook_membrane.json`.

**Output system** — VTU snapshots and scalar time-series CSV are emitted via the StepObserver / TimeProbe extension points (see `src/solver/step_observer.h`, `src/io/time_probe.h`, `src/io/time_series_recorder.h`). Full guide for users and extenders: **`docs/output_system.md`** (architecture diagrams, JSON config, recipes for adding new probes and observers, co-simulation patterns).

**Material-binding policy:** the key of every entry in `materials` is interpreted as the name of a gmsh volume physical group. There is no separate assignment block — name match IS the binding. Cardinality drives behavior:

| `materials` entries | behavior |
|---|---|
| 1 | bind to every element regardless of group names (single-material debugging) |
| ≥ 2 | strict name match; every gmsh volume group must find a JSON key with the same name, and every JSON key must match some gmsh group (both directions validated by `readGmshMesh`) |
| 0 | error |

The "1 entry → bind to all" branch makes multi-region meshes usable for single-material debugging without renaming gmsh groups.

---

## Element Class Hierarchy

The element family is split into three layers to keep heterogeneous-mesh polymorphism while letting the kinematic hot loop run on fully-typed Eigen matrices:

```
Element                      ← thin polymorphic interface (no templates)
  │                            Used by Mesh, Assembler, Solver, OutputField,
  │                            BC, future NonlocalAverager. Knows nothing
  │                            about NumNodes / Dim.
  │
ElementBase<NumNodes, Dim>    ← templated layer with the shape-typed storage
  │                            and shared implementations. Owns:
  │                              std::vector<GaussPoint<NumNodes, Dim>>
  │                              std::vector<int> nodeIds_
  │                              Eigen::Matrix<double, NumNodes, Dim> Xref_
  │                            Implements every Element-interface method
  │                            that doesn't depend on element-specific
  │                            kinematics (numNodes, dim, numGaussPoints,
  │                            nodeIds, gaussPointReferencePosition,
  │                            gaussPointState, attachMaterial,
  │                            initializeReferenceCache).
  │
Quad4 : ElementBase<4, 2>
Hex8  : ElementBase<8, 3>
(future: Tri3 : ElementBase<3, 2>, Tet4 : ElementBase<4, 3>)
```

`GaussPoint<NumNodes, Dim>` (header-only template) holds shape data (`N` size NumNodes×1, `dN/dxi` size NumNodes×Dim) and the reference cache (`dN/dX` size NumNodes×Dim, `det(J_e)` scalar) as **fixed-size Eigen matrices, inline storage** — no heap allocation, no dynamic-size dispatch, full SIMD-friendly. Material state is held by `unique_ptr<MaterialState>` and remains polymorphic.

**Adding a new element kind** (e.g. Tri3, Tet4) is one inheritance line plus four concrete methods: `computeShape` (fixed-size `NMat` / `DnMat` signature), `computeInternalForce`, `computeLumpedMass`, `computeAverageCauchyStress`. Everything else (GP storage, ref-cache init, polymorphic accessors) is inherited from `ElementBase`.

**Per-Gauss-point access from outside the element family** (VTU per-GP output, nonlocal damage delocalization in Iter 4) goes through three `Element` virtual accessors: `numGaussPoints()`, `gaussPointReferencePosition(i)`, `gaussPointState(i)`. External code never touches the templated `GaussPoint<N,D>` type directly.

---

## Critical Implementation Notes

1. **Internal force:** Pure Total Lagrangian formulation with Pk2nd and the nonlinear B_L matrix — Wriggers (4.97). Chosen over the spatial (Kirchhoff + B₀) form to align with the MCT material library's native output (Pk2nd, ∂Pk2nd/∂E) and to avoid push-forward of the tangent operator in Iter 5. The spatial-form reference implementation is archived in `experiments/spatial_reference/` with `README.md` documenting the trade-offs; background discussion is in `memory/project_formulation_benchmark_plan.md`.
2. **F is always 3×3 internally.** ProblemType determines F33, F3i, Fi3.
3. **Voigt notation:** {11, 22, 33, 12, 23, 13}. Engineering shear (factor 2 absorbed into B_L shear rows).
4. **VTK cell types:** Quad4 = 9, Hex8 = 12.
5. **Hourglass energy:** Track ratio to total energy. Must stay < 5–10%.
6. **No CTO in explicit solver.** Only computeStressPk2nd() is called. This applies to both built-in materials and MCT adapter.
7. **Priority elements:** Quad4 and Hex8 only. No Tri3/Tet4 needed.

---

## How to Work

1. **At the start of a session**, the user will tell you the path to the Wriggers book PDF. Read it when you need to look up a formula. Do not assume you know the formulas from memory — verify against the book.
2. **Start with the iteration the user requests.** Do not jump ahead.
3. **Write complete files** — every file must compile. No stubs or `// TODO` in the current iteration.
4. **After writing code, create/update the CMakeLists.txt** that builds everything.
5. **Build and test.** Fix compilation errors before presenting the result.
6. **When presenting work, show:** files created, build commands, how to run tests, expected output.
7. **If unsure about a formula**, look it up in the Wriggers book. Cite the formula number in code comments.
8. **Use our naming convention** (Pk2nd, Pk1st, S=Kirchhoff, T=Cauchy). In comments: `// Wriggers (3.121): S = Λ tr(E) I + 2μ E  →  our Pk2nd`
9. **Use the code style** described above (tabs, camelCase functions, PascalCase classes). Match the MCT library style.