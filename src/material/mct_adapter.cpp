#include "material/mct_adapter.h"

#include <cassert>
#include <stdexcept>

#include "fea_models/model_wrapper.h"
#include "io_json/read_json.h"

MctAdapter::MctAdapter(std::unique_ptr<FeaModelWrapper> wrapper)
	: wrapper_(std::move(wrapper))
{
	assert(wrapper_ && "MctAdapter: null FeaModelWrapper");
	ivarsCount_ = wrapper_->ivarsCount();
}

MctAdapter::MctAdapter(const std::filesystem::path& mctConfigPath)
{
	// loadModelsFromPath throws std::runtime_error on missing / invalid
	// files; we let it propagate verbatim so the JSON-config layer in
	// fem_run prints the MCT-level error message as-is.
	wrapper_ = std::make_unique<FeaModelWrapper>(
		loadModelsFromPath(mctConfigPath));
	ivarsCount_ = wrapper_->ivarsCount();
}

// Out-of-line destructor: FeaModelWrapper is forward-declared in the
// header (pImpl-style) so the implicit destructor cannot see its layout.
MctAdapter::~MctAdapter() = default;

Matrix3d MctAdapter::computeStressPk2nd(
	const Matrix3d& F,
	MaterialState& state,
	double dt)
{
	auto& st = static_cast<MctMaterialState&>(state);
	assert(static_cast<int64_t>(st.ivars.size()) == ivarsCount_
		&& "MctAdapter::computeStressPk2nd: ivar buffer size mismatch — "
		   "state was not created by this adapter's createState()");

	// MCT's interface takes the right Cauchy-Green tensor C = F^T F, not F
	// (see src/fea_models/base_model.h::computePk2nd). The push-forward to
	// F-space happens later, in the element (Pk1st = F · Pk2nd).
	const Matrix3d C = F.transpose() * F;

	Matrix3d Pk2nd;

	// dt = 0 means "evaluate, do not advance" (MaterialModel contract) —
	// used e.g. for the solver's initial-acceleration evaluation. Route it
	// to the read-only probe: MCT's computeNewIntVariables is not safe at
	// dt = 0 (viscous submodels divide by dt, eta / dt -> inf / inf = NaN).
	if (dt == 0.0) {
		wrapper_->feaInterfaceProbe(C, Pk2nd, st.ivars.data());
		st.odqvist = wrapper_->getMaxOdqvist();
		return Pk2nd;
	}

	// feaInterfaceExplicit (added to MCT in our session) is the symmetric
	// counterpart of feaInterface without the computeCTO call — exactly
	// the entry point an explicit central-difference solver needs. The
	// same buffer is used for ivarsIn and ivarsOut (MCT documents this is
	// supported in model_wrapper.h).
	wrapper_->feaInterfaceExplicit(
		C, dt, Pk2nd, st.ivars.data(), st.ivars.data());

	// Snapshot the per-GP Odquist max into the state cache. The wrapper's
	// submodels are still at this step's ivars (computeNewIntVariables just
	// ran), so querying here gives the value committed to this GP. Output
	// fields (MaxOdqvistField) read from the cache — no second material
	// invocation at snapshot time.
	st.odqvist = wrapper_->getMaxOdqvist();

	return Pk2nd;
}

Matrix3d MctAdapter::computeStressPk2ndProbe(
	const Matrix3d& F,
	const MaterialState& state)
{
	const auto& st = static_cast<const MctMaterialState&>(state);
	assert(static_cast<int64_t>(st.ivars.size()) == ivarsCount_
		&& "MctAdapter::computeStressPk2ndProbe: ivar buffer size mismatch");

	const Matrix3d C = F.transpose() * F;

	Matrix3d Pk2nd;

	// Probe path: setIntVariables → computePk2nd, NO computeNewIntVariables.
	// The state's ivars vector is read-only.
	wrapper_->feaInterfaceProbe(C, Pk2nd, st.ivars.data());

	return Pk2nd;
}

std::unique_ptr<MaterialState> MctAdapter::createState() const
{
	auto state = std::make_unique<MctMaterialState>();
	state->ivars.resize(ivarsCount_);
	wrapper_->initIvars(state->ivars.data());
	return state;
}
