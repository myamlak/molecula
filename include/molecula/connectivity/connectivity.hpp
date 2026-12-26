#pragma once

#include "molecula/error.hpp"
#include "molecula/molecule/molecule.hpp"

#include <cstddef>
#include <vector>

namespace molecula::connectivity {

/// Default additive tolerance in Bohr added to the covalent-radius sum.
inline constexpr double kDefaultConnectivityToleranceBohr = 0.3 * molecule::kAngstromToBohr;

/// Compressed sparse row adjacency list for a molecular connectivity graph.
struct ConnectivityCsr {
    /// Size N + 1; neighbors of atom i are [offsets[i], offsets[i + 1]).
    std::vector<std::size_t> offsets;
    /// Sorted, unique, symmetric neighbor indices with no self-edges.
    std::vector<std::size_t> neighbors;
};

/// Build the covalent-radius connectivity graph for a validated molecule.
/// An atom with a zero published covalent radius never forms a bond.
[[nodiscard]] Result<ConnectivityCsr> BuildConnectivity(
    const molecule::Molecule& molecule, double toleranceBohr = kDefaultConnectivityToleranceBohr);

/// Validate the public CSR representation before adapters consume it.
[[nodiscard]] Result<void> ValidateCsr(const ConnectivityCsr& csr, std::size_t atomCount);

} // namespace molecula::connectivity
