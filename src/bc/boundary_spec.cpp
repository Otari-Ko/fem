#include "bc/boundary_spec.h"

#include <stdexcept>

const AmplitudeCurve* BoundarySpec::findAmplitude(const std::string& name) const
{
	if (name.empty()) {
		return nullptr;
	}
	auto it = amplitudes.find(name);
	if (it == amplitudes.end()) {
		throw std::out_of_range("BoundarySpec: unknown amplitude '" + name + "'");
	}
	return it->second.get();
}
