#include "molecula/molecule/molecule.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace molecula::molecule {
namespace {

constexpr double kCoincidentDistanceSquaredBohr2 = 1e-14;

bool Finite(const Vec3& p) noexcept {
    return std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]);
}

double DistanceSquared(const Vec3& a, const Vec3& b) noexcept {
    const double dx = a[0] - b[0];
    const double dy = a[1] - b[1];
    const double dz = a[2] - b[2];
    return dx * dx + dy * dy + dz * dz;
}

bool CanonicalLess(const Atom& a,
                   const Vec3& pa,
                   std::size_t ia,
                   const Atom& b,
                   const Vec3& pb,
                   std::size_t ib) noexcept {
    if (a.atomicNumber != b.atomicNumber)
    {
        return a.atomicNumber < b.atomicNumber;
    }
    for (std::size_t d = 0; d < 3; ++d)
    {
        if (pa[d] < pb[d])
        {
            return true;
        }
        if (pb[d] < pa[d])
        {
            return false;
        }
    }
    return ia < ib;
}

} // namespace

Result<Molecule> Molecule::Create(std::vector<Atom> atoms,
                                  std::vector<Vec3> coordinatesBohr,
                                  int charge,
                                  int multiplicity,
                                  AtomOrder order) {
    if (atoms.empty())
    {
        return std::unexpected(InvalidArgument("molecule must contain at least one atom"));
    }
    if (coordinatesBohr.size() != atoms.size())
    {
        return std::unexpected(InvalidArgument("coordinatesBohr size must equal atom count"));
    }
    if (multiplicity < 1)
    {
        return std::unexpected(InvalidArgument("multiplicity must be at least one"));
    }

    // Validate all coordinates before any sort/comparison. NaN makes ordinary
    // floating-point ordering unsuitable for std::sort's strict-weak-order rule.
    for (std::size_t i = 0; i < coordinatesBohr.size(); ++i)
    {
        if (!Finite(coordinatesBohr[i]))
        {
            return std::unexpected(
                InvalidArgument("non-finite coordinate at atom index " + std::to_string(i)));
        }
    }

    std::int64_t chargeBudget = 0;
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
        Atom& atom = atoms[i];
        const ElementData* element = FindElement(atom.atomicNumber);
        if (element == nullptr)
        {
            return std::unexpected(
                InvalidArgument("unknown atomic number: " + std::to_string(atom.atomicNumber)));
        }
        if (atom.symbol != element->symbol)
        {
            return std::unexpected(InvalidArgument("symbol '" + atom.symbol +
                                                   "' does not match atomic number " +
                                                   std::to_string(atom.atomicNumber)));
        }
        if (!std::isfinite(atom.isotopicMass))
        {
            return std::unexpected(
                InvalidArgument("non-finite isotope mass at atom index " + std::to_string(i)));
        }
        if (atom.isotopicMass < 0.0)
        {
            return std::unexpected(
                InvalidArgument("negative isotope mass at atom index " + std::to_string(i)));
        }
        if (atom.isotopicMass == 0.0)
        {
            atom.isotopicMass = element->mostAbundantIsotopeMass;
        }
        if (!std::isfinite(atom.isotopicMass) || atom.isotopicMass <= 0.0)
        {
            return std::unexpected(
                InvalidArgument("element has no valid default isotope mass: " + atom.symbol));
        }
        chargeBudget += static_cast<std::int64_t>(atom.atomicNumber);
    }

    if (static_cast<std::int64_t>(charge) > chargeBudget)
    {
        return std::unexpected(InvalidArgument("charge cannot exceed the sum of atomic numbers"));
    }

    // Reject coincident atoms using the same physical threshold as the qcx
    // implementation. The loop is deliberately serial and deterministic.
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
        for (std::size_t j = i + 1; j < atoms.size(); ++j)
        {
            if (DistanceSquared(coordinatesBohr[i], coordinatesBohr[j]) <
                kCoincidentDistanceSquaredBohr2)
            {
                return std::unexpected(InvalidArgument("molecule has coincident atoms"));
            }
        }
    }

    const std::size_t n = atoms.size();
    std::vector<std::size_t> storageToInput(n);
    std::iota(storageToInput.begin(), storageToInput.end(), std::size_t{0});

    if (order == AtomOrder::kCanonical)
    {
        std::stable_sort(
            storageToInput.begin(), storageToInput.end(), [&](std::size_t ia, std::size_t ib) {
                return CanonicalLess(
                    atoms[ia], coordinatesBohr[ia], ia, atoms[ib], coordinatesBohr[ib], ib);
            });
    } else if (order != AtomOrder::kInput)
    { return std::unexpected(InvalidArgument("unknown atom-order policy")); }

    std::vector<std::size_t> inputToStorage(n);
    std::vector<Atom> storedAtoms;
    std::vector<Vec3> storedCoordinates;
    storedAtoms.reserve(n);
    storedCoordinates.reserve(n);
    for (std::size_t storage = 0; storage < n; ++storage)
    {
        const std::size_t input = storageToInput[storage];
        inputToStorage[input] = storage;
        storedAtoms.push_back(std::move(atoms[input]));
        storedCoordinates.push_back(coordinatesBohr[input]);
    }

    return Molecule(std::move(storedAtoms),
                    std::move(storedCoordinates),
                    std::move(inputToStorage),
                    std::move(storageToInput),
                    charge,
                    multiplicity);
}

} // namespace molecula::molecule
