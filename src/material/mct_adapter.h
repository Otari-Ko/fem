#pragma once

#include <filesystem>
#include <memory>
#include <vector>

#include "core/types.h"
#include "material/material_model.h"
#include "material/material_state.h"

// Forward-declare the MCT wrapper so callers including this header don't
// transitively drag in every MCT model header. The .cpp owns the only
// inclusion of <fea_models/model_wrapper.h>.
class FeaModelWrapper;

class MctMaterialState : public MaterialState {
public:
	std::vector<double> ivars;
};

// MaterialModel adapter that delegates stress computation to a pre-built
// MCT FeaModelWrapper. One MctAdapter owns the wrapper; the wrapper holds
// the constitutive sub-models (one or several, combined additively in
// Pk2nd by MCT's wrapper). Per-GP history is kept on the GP side in
// MctMaterialState — the adapter is otherwise stateless aside from the
// wrapper.
//
// THREAD SAFETY: NOT thread-safe — the wrapper mutates its sub-models'
// embedded ivars on every call. When OpenMP-parallel element assembly is
// added (Iter 4+), each thread must own its own wrapper instance (one
// adapter per (thread × material) combination, or a thread-local pool).
// For the current single-threaded SerialAssembler this is moot.
//
// DENSITY: lives on the Mesh, not in the material — same convention as
// the built-in NeoHookean. See src/material/material_model.h.
class MctAdapter : public MaterialModel {
public:
	// Build an adapter from a pre-loaded MCT wrapper. The wrapper is
	// produced by loadModelsFromPath / loadParametersFromJson and may
	// contain any number of MCT sub-models.
	explicit MctAdapter(std::unique_ptr<FeaModelWrapper> wrapper);

	// Convenience constructor: read an MCT JSON config file and build the
	// wrapper from it. Throws std::runtime_error on file / parse / model-
	// registration errors. The JSON format is the same one the MCT CLI
	// tools use: { "models": [ { "model_type": "...", "parameters": {} },
	// ... ] }.
	explicit MctAdapter(const std::filesystem::path& mctConfigPath);

	~MctAdapter() override;

	// Restore the per-GP ivars from `state`, advance the MCT wrapper by
	// `dt` at the supplied right-Cauchy-Green tensor C = F^T F (MCT
	// natively works in C, not F), snapshot the updated ivars back into
	// `state`, and return the resulting Pk2nd. Uses the CTO-free
	// FeaModelWrapper::feaInterfaceExplicit entry point — no consistent
	// tangent is computed.
	Matrix3d computeStressPk2nd(
		const Matrix3d& F,
		MaterialState& state,
		double dt) override;

	// Read-only stress query: route to FeaModelWrapper::feaInterfaceProbe
	// so per-GP ivars in `state` are NOT advanced. The wrapper-side
	// scratchpad in the embedded sub-models is still mutated via
	// setIntVariables — that's the usual (material, thread)-locality
	// caveat, identical to computeStressPk2nd.
	Matrix3d computeStressPk2ndProbe(
		const Matrix3d& F,
		const MaterialState& state) override;

	// Build a fresh MctMaterialState sized to wrapper.ivarsCount() and
	// initialised via wrapper.initIvars(). Each GP keeps its own copy of
	// the initial ivars vector for the lifetime of the simulation.
	std::unique_ptr<MaterialState> createState() const override;

private:
	std::unique_ptr<FeaModelWrapper> wrapper_;

	// Cached ivar count from the wrapper — used to size MctMaterialState
	// on createState() and to detect mismatched state buffers at the
	// computeStressPk2nd entry point.
	int64_t ivarsCount_ = 0;
};
