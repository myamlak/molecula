#include "molecula/connectivity/connectivity.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace molecula::connectivity {

Result<void> ValidateCsr(const ConnectivityCsr& csr, std::size_t atomCount) {
    if (csr.offsets.size() != atomCount + 1 || csr.offsets.empty() || csr.offsets.front() != 0 ||
        csr.offsets.back() != csr.neighbors.size())
    {
        return std::unexpected(InvalidArgument("invalid CSR offsets/extent"));
    }
    // Validate every offset before using a neighbor index to look up another
    // row. Otherwise malformed future-row offsets could form invalid iterators.
    for (std::size_t i = 0; i < atomCount; ++i)
    {
        if (csr.offsets[i] > csr.offsets[i + 1] || csr.offsets[i + 1] > csr.neighbors.size())
        {
            return std::unexpected(InvalidArgument("CSR offsets are not monotone/in range"));
        }
    }
    // First validate every row; the symmetry pass below relies on every row
    // being sorted before calling binary_search on a reciprocal row.
    for (std::size_t i = 0; i < atomCount; ++i)
    {
        const std::size_t first = csr.offsets[i];
        const std::size_t last = csr.offsets[i + 1];
        auto begin = csr.neighbors.begin() + static_cast<std::ptrdiff_t>(first);
        auto end = csr.neighbors.begin() + static_cast<std::ptrdiff_t>(last);
        if (!std::is_sorted(begin, end) || std::adjacent_find(begin, end) != end)
        {
            return std::unexpected(InvalidArgument("CSR neighbor rows must be sorted and unique"));
        }
        for (auto it = begin; it != end; ++it)
        {
            if (*it >= atomCount || *it == i)
            {
                return std::unexpected(InvalidArgument("CSR contains invalid/self neighbor"));
            }
        }
    }
    for (std::size_t i = 0; i < atomCount; ++i)
    {
        const auto begin = csr.neighbors.begin() + static_cast<std::ptrdiff_t>(csr.offsets[i]);
        const auto end = csr.neighbors.begin() + static_cast<std::ptrdiff_t>(csr.offsets[i + 1]);
        for (auto it = begin; it != end; ++it)
        {
            const std::size_t j = *it;
            const auto jBegin = csr.neighbors.begin() + static_cast<std::ptrdiff_t>(csr.offsets[j]);
            const auto jEnd =
                csr.neighbors.begin() + static_cast<std::ptrdiff_t>(csr.offsets[j + 1]);
            if (!std::binary_search(jBegin, jEnd, i))
            {
                return std::unexpected(InvalidArgument("CSR adjacency is not symmetric"));
            }
        }
    }
    return {};
}

Result<ConnectivityCsr> BuildConnectivity(const molecule::Molecule& molecule,
                                          double toleranceBohr) {
    if (!std::isfinite(toleranceBohr) || toleranceBohr < 0.0)
    {
        return std::unexpected(
            InvalidArgument("connectivity tolerance must be finite and non-negative"));
    }
    const auto& atoms = molecule.Atoms();
    const auto& coordinates = molecule.CoordinatesBohr();
    const std::size_t n = atoms.size();
    if (n == 0 || coordinates.size() != n)
    {
        return std::unexpected(InvalidArgument("invalid molecule storage"));
    }

    std::vector<double> radii(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        const molecule::ElementData* element = molecule::FindElement(atoms[i].atomicNumber);
        if (element == nullptr)
        {
            return std::unexpected(InvalidArgument("molecule contains unknown element"));
        }
        radii[i] = element->covalentRadiusBohr;
    }

    std::vector<std::vector<std::size_t>> adjacency(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        for (std::size_t j = i + 1; j < n; ++j)
        {
            // Radius zero means "no published radius": never create a bond.
            if (radii[i] == 0.0 || radii[j] == 0.0)
            {
                continue;
            }
            const double dx = coordinates[i][0] - coordinates[j][0];
            const double dy = coordinates[i][1] - coordinates[j][1];
            const double dz = coordinates[i][2] - coordinates[j][2];
            const double distance = std::hypot(dx, dy, dz);
            const double cutoff = radii[i] + radii[j] + toleranceBohr;
            if (!std::isfinite(distance) || !std::isfinite(cutoff))
            {
                return std::unexpected(InvalidArgument("distance/cutoff overflow in connectivity"));
            }
            if (distance <= cutoff)
            {
                adjacency[i].push_back(j);
                adjacency[j].push_back(i);
            }
        }
    }

    ConnectivityCsr result;
    result.offsets.resize(n + 1, 0);
    for (std::size_t i = 0; i < n; ++i)
    {
        auto& row = adjacency[i];
        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
        result.offsets[i + 1] = result.offsets[i] + row.size();
        result.neighbors.insert(result.neighbors.end(), row.begin(), row.end());
    }
    auto valid = ValidateCsr(result, n);
    if (!valid)
    {
        return std::unexpected(valid.error());
    }
    return result;
}

} // namespace molecula::connectivity
