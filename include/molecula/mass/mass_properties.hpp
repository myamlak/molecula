#pragma once

#include "molecula/error.hpp"
#include "molecula/molecule/molecule.hpp"

#include <Eigen/Core>

namespace molecula::mass {

/// Mass-derived properties of a validated molecule.
struct MassProperties {
    /// Total isotopic mass in u.
    double totalMass = 0.0;
    /// Mass-weighted centre in Bohr.
    Eigen::Vector3d centerOfMass = Eigen::Vector3d::Zero();
    /// Inertia tensor in u Bohr^2 about the centre of mass.
    Eigen::Matrix3d inertiaTensor = Eigen::Matrix3d::Zero();
    /// Principal moments in u Bohr^2, ordered descending.
    Eigen::Vector3d principalMoments = Eigen::Vector3d::Zero();
    /// Principal axes as columns matching principalMoments.
    Eigen::Matrix3d principalAxes = Eigen::Matrix3d::Identity();
    /// Whether the molecule is classified as linear by the threshold.
    bool isLinear = false;
};

/// Default relative threshold for the linear-molecule test.
inline constexpr double kDefaultLinearityThreshold = 1e-6;

/// Compute mass properties for a validated molecule.
/// The linearity threshold must be finite and in [0, 1).
/// \returns The mass properties, or kInvalidArgument for an invalid threshold
/// or malformed storage, or kNumericalFailure when the mass-weighted
/// coordinates or inertia tensor overflow or the eigensolver fails.
[[nodiscard]] Result<MassProperties> ComputeMassProperties(
    const molecule::Molecule& molecule, double linearityThreshold = kDefaultLinearityThreshold);

/// Compute nuclear repulsion energy in Hartree using atomic numbers.
/// \returns The energy, or kInvalidArgument for a non-positive inter-nuclear
/// distance, or kNumericalFailure when the distance or energy overflows.
[[nodiscard]] Result<double> NuclearRepulsionEnergy(const molecule::Molecule& molecule);

} // namespace molecula::mass
