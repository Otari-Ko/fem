#pragma once

// Problem dimensionality / kinematic assumption. Determines how the 3x3
// deformation gradient F is extended from the element's spatial (2D) kinematics
// and which Voigt components of stress enter the internal force.
//
// Iteration 1 implements only PlaneStrain (2D) and ThreeDimensional (3D).
// PlaneStress and Axisymmetric are placeholders for iteration 2.
enum class ProblemType {
	// 2D, F33 = 1, F3i = Fi3 = 0.  Standard Wriggers assumption, p.131.
	PlaneStrain,

	// 2D, F33 determined iteratively from the condition sigma_33 = 0.
	// Wriggers Exercise 4.3, p.131-133.
	PlaneStress,

	// 2D axisymmetric (r, z) with F33 = x1 / (x1 - u1) — Wriggers (4.114), p.139.
	Axisymmetric,

	// Full 3D, F is the unconstrained 3x3 tensor.  Wriggers Ch. 4.1.3.
	ThreeDimensional
};
