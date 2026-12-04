#include "assembler/serial_assembler.h"

#include <cmath>
#include <stdexcept>

#include "element/element.h"
#include "mesh/mesh.h"

SerialAssembler::SerialAssembler(std::optional<double> nodeMass) : nodeMass_(nodeMass)
{
	if (nodeMass_ && (!std::isfinite(*nodeMass_) || *nodeMass_ <= 0.0)) {
		throw std::invalid_argument("mesh.node_mass must be positive and finite");
	}
}

void SerialAssembler::assembleInternalForce(Mesh& mesh, double dt, VectorXd& fInt)
{
	fInt = VectorXd::Zero(mesh.numDofs());
	VectorXd fLocal;

	// Each element pulls its own MaterialModel via the setMaterial-installed
	// shared_ptr — supports homogeneous (single-material) and future
	// per-physical-group (multi-material) meshes with no signature change.
	for (int64_t e = 0; e < std::ssize(mesh.elements()); ++e) {
		Element& elem = *mesh.elements()[e];
		elem.computeInternalForce(mesh.X0(), mesh.u(), dt, fLocal);

		const auto& nIds = elem.nodeIds();
		int d = elem.dim();
		for (int64_t I = 0; I < std::ssize(nIds); ++I) {
			int nId = nIds[I];
			for (int k = 0; k < d; ++k) {
				fInt(d * nId + k) += fLocal(d * I + k);
			}
		}
	}
}

void SerialAssembler::assembleLumpedMass(const Mesh& mesh, VectorXd& mDiag)
{
	if (nodeMass_) {
		mDiag.setConstant(mesh.numDofs(), *nodeMass_);
		return;
	}

	mDiag = VectorXd::Zero(mesh.numDofs());
	VectorXd mLocal;

	// Density is a single body-level scalar held by the Mesh — every
	// element gets the same value. (When per-region density becomes
	// useful, this site is the place to look up a per-element override
	// instead.)
	const auto density = mesh.density();
	if (!density) {
		throw std::invalid_argument("Element mass assembly requires mesh.density");
	}
	for (int64_t e = 0; e < std::ssize(mesh.elements()); ++e) {
		const Element& elem = *mesh.elements()[e];
		elem.computeLumpedMass(mesh.X0(), *density, mLocal);

		const auto& nIds = elem.nodeIds();
		int d = elem.dim();
		for (int64_t I = 0; I < std::ssize(nIds); ++I) {
			int nId = nIds[I];
			for (int k = 0; k < d; ++k) {
				mDiag(d * nId + k) += mLocal(d * I + k);
			}
		}
	}
}

void SerialAssembler::assembleExternalForce(
	const Mesh& mesh,
	double t,
	const std::vector<PressureLoad>& loads,
	VectorXd& fExt)
{
	fExt = VectorXd::Zero(mesh.numDofs());
	VectorXd fLocal;

	for (int64_t L = 0; L < std::ssize(loads); ++L) {
		const PressureLoad& load = loads[L];
		const SurfaceElement& surf = *load.surface;
		const double p = load.pressureAtTime(t);

		// Skip the surface kinematics entirely if the amplitude is exactly
		// zero — small win on long simulations where many loads are dormant
		// outside their time window.
		if (p == 0.0) continue;

		surf.computePressureForce(mesh.X0(), mesh.u(), p, fLocal);

		const auto& nIds = surf.nodeIds();
		const int sd = surf.spaceDim();
		for (int64_t A = 0; A < std::ssize(nIds); ++A) {
			int nId = nIds[A];
			for (int i = 0; i < sd; ++i) {
				fExt(sd * nId + i) += fLocal(sd * A + i);
			}
		}
	}
}
