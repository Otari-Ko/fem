#pragma once

#include <Eigen/Dense>

// Project-wide Eigen type aliases. All fixed-size kinematic / stress tensors
// use these short names so code matches the formulas in Wriggers.

// Fixed 2x2 double matrix. Used for 2D reference/current Jacobians (J_e, j_e)
// and the planar block of the deformation gradient in 2D problems.
using Eigen::Matrix2d;

// Fixed 3x3 double matrix. Used for the deformation gradient F, right
// Cauchy-Green tensor C, and all stress tensors (Pk2nd, Pk1st, Kirchhoff, Cauchy).
// Every material law operates on 3x3 tensors regardless of problem dimension.
using Eigen::Matrix3d;

// Fixed 2-vector of doubles. Used for 2D positions, displacements, velocities.
using Eigen::Vector2d;

// Fixed 3-vector of doubles. Used for 3D positions, displacements, velocities.
using Eigen::Vector3d;

// Dynamically-sized double vector. Used for all global mesh arrays
// (coordinates, displacements, velocities, internal forces, lumped mass) stored
// in flat layout with dim components per node.
using Eigen::VectorXd;

// Dynamically-sized double matrix. Reserved for future use (tangent stiffness
// in implicit iteration 5).
using Eigen::MatrixXd;
