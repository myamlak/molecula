#include "molecula/mass/mass_properties.hpp"

#include <Eigen/Eigenvalues>
#include <cmath>
#include <cstddef>

namespace molecula::mass {

Result<MassProperties> ComputeMassProperties(const molecule::Molecule& molecule,
                                             double linearityThreshold) {
    if (!std::isfinite(linearityThreshold) || linearityThreshold < 0.0 || linearityThreshold >= 1.0)
    {
        return std::unexpected(InvalidArgument("linearity threshold must be finite and in [0, 1)"));
    }
    const auto& atoms = molecule.Atoms();
    const auto& coords = molecule.CoordinatesBohr();
    if (atoms.empty() || atoms.size() != coords.size())
    {
        return std::unexpected(InvalidArgument("invalid molecule storage"));
    }

    double totalMass = 0.0;
    Eigen::Vector3d weighted = Eigen::Vector3d::Zero();
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
        const double m = atoms[i].isotopicMass;
        totalMass += m;
        weighted += m * Eigen::Vector3d(coords[i][0], coords[i][1], coords[i][2]);
    }
    if (!std::isfinite(totalMass) || totalMass <= 0.0 || !weighted.allFinite())
    {
        return std::unexpected(NumericalFailure("mass-weighted coordinates overflowed"));
    }
    const Eigen::Vector3d center = weighted / totalMass;
    Eigen::Matrix3d inertia = Eigen::Matrix3d::Zero();
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
        const double m = atoms[i].isotopicMass;
        const double x = coords[i][0] - center[0];
        const double y = coords[i][1] - center[1];
        const double z = coords[i][2] - center[2];
        inertia(0, 0) += m * (y * y + z * z);
        inertia(1, 1) += m * (x * x + z * z);
        inertia(2, 2) += m * (x * x + y * y);
        inertia(0, 1) -= m * x * y;
        inertia(1, 0) -= m * x * y;
        inertia(0, 2) -= m * x * z;
        inertia(2, 0) -= m * x * z;
        inertia(1, 2) -= m * y * z;
        inertia(2, 1) -= m * y * z;
    }
    if (!inertia.allFinite())
    {
        return std::unexpected(NumericalFailure("inertia tensor overflowed"));
    }

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(inertia);
    if (solver.info() != Eigen::Success)
    {
        return std::unexpected(NumericalFailure("inertia eigensolver failed"));
    }

    MassProperties result;
    result.totalMass = totalMass;
    result.centerOfMass = center;
    result.inertiaTensor = inertia;
    result.principalMoments = solver.eigenvalues().reverse();
    result.principalAxes = solver.eigenvectors().rowwise().reverse();
    // A one-atom object has no molecular axis and is not classified as linear.
    result.isLinear = atoms.size() > 1 &&
                      result.principalMoments[2] <= linearityThreshold * result.principalMoments[0];
    return result;
}

Result<double> NuclearRepulsionEnergy(const molecule::Molecule& molecule) {
    const auto& atoms = molecule.Atoms();
    const auto& coords = molecule.CoordinatesBohr();
    double energy = 0.0;
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
        for (std::size_t j = i + 1; j < atoms.size(); ++j)
        {
            const double dx = coords[i][0] - coords[j][0];
            const double dy = coords[i][1] - coords[j][1];
            const double dz = coords[i][2] - coords[j][2];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (!std::isfinite(r2))
            {
                return std::unexpected(
                    NumericalFailure("inter-nuclear distance squared overflowed in repulsion sum"));
            }
            if (r2 <= 0.0)
            {
                return std::unexpected(
                    InvalidArgument("invalid inter-nuclear distance in repulsion sum"));
            }
            const double zi = static_cast<double>(atoms[i].atomicNumber);
            const double zj = static_cast<double>(atoms[j].atomicNumber);
            energy += zi * zj / std::sqrt(r2);
        }
    }
    if (!std::isfinite(energy))
    {
        return std::unexpected(NumericalFailure("nuclear repulsion energy overflowed"));
    }
    return energy;
}

} // namespace molecula::mass
