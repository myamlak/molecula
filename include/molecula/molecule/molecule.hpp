#pragma once

#include "molecula/error.hpp"
#include "molecula/molecule/elements.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace molecula::molecule {

/// Bohr per Angstrom (2018 CODATA Bohr radius).
inline constexpr double kAngstromToBohr = 1.8897261246257702;

using Vec3 = std::array<double, 3>;

struct Atom {
    std::string symbol;
    int atomicNumber = 0;
    /// Nuclear mass in u. Exactly zero requests the most-abundant isotope.
    double isotopicMass = 0.0;
};

enum class AtomOrder {
    /// Preserve the order supplied to Create. This is the standalone default.
    kInput,
    /// Sort by (atomic number, x, y, z), with original index as final tie-break.
    kCanonical,
};

/// Immutable validated nuclei and coordinates. Coordinates are in Bohr.
/// The order maps always refer to the caller's original input order.
class Molecule {
public:
    static Result<Molecule> Create(std::vector<Atom> atoms,
                                   std::vector<Vec3> coordinatesBohr,
                                   int charge,
                                   int multiplicity,
                                   AtomOrder order = AtomOrder::kInput);

    Molecule(const Molecule&) = default;
    Molecule& operator=(const Molecule&) = default;
    Molecule(Molecule&&) noexcept = default;
    Molecule& operator=(Molecule&&) noexcept = default;
    ~Molecule() = default;

    const std::vector<Atom>& Atoms() const noexcept {
        return atoms_;
    }

    const std::vector<Vec3>& CoordinatesBohr() const noexcept {
        return coordinatesBohr_;
    }

    const std::vector<std::size_t>& InputToStorage() const noexcept {
        return inputToStorage_;
    }

    const std::vector<std::size_t>& StorageToInput() const noexcept {
        return storageToInput_;
    }

    int Charge() const noexcept {
        return charge_;
    }

    int Multiplicity() const noexcept {
        return multiplicity_;
    }

    std::size_t AtomCount() const noexcept {
        return atoms_.size();
    }

    std::int64_t ElectronCount() const noexcept {
        std::int64_t count = 0;
        for (const Atom& atom : atoms_)
        {
            count += static_cast<std::int64_t>(atom.atomicNumber);
        }
        return count - static_cast<std::int64_t>(charge_);
    }

private:
    Molecule(std::vector<Atom> atoms,
             std::vector<Vec3> coordinatesBohr,
             std::vector<std::size_t> inputToStorage,
             std::vector<std::size_t> storageToInput,
             int charge,
             int multiplicity) :
        atoms_(std::move(atoms)), coordinatesBohr_(std::move(coordinatesBohr)),
        inputToStorage_(std::move(inputToStorage)), storageToInput_(std::move(storageToInput)),
        charge_(charge), multiplicity_(multiplicity) {}

    std::vector<Atom> atoms_;
    std::vector<Vec3> coordinatesBohr_;
    std::vector<std::size_t> inputToStorage_;
    std::vector<std::size_t> storageToInput_;
    int charge_ = 0;
    int multiplicity_ = 1;
};

} // namespace molecula::molecule
