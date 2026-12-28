#pragma once

#include "molecula/error.hpp"
#include "molecula/molecule/molecule.hpp"
#include "molecula/symmetry/character_tables.hpp"
#include "molecula/symmetry/point_group.hpp"
#include "molecula/symmetry/point_group_name.hpp"

#include <Eigen/Core>
#include <cstddef>
#include <vector>

namespace molecula::symmetry {

/// Maximum atom-permutation candidates the detector enumerates. The search
/// stops once this many candidates have been collected.
inline constexpr std::size_t kMaxPermutationCandidates = 256;

/// Tolerances of the detector.
/// \ingroup molecula-symmetry
struct DetectOptions {
    /// Absolute position tolerance in Bohr for a permutation match. Must be
    /// finite and strictly positive. The per-fit rotation-angle classification
    /// tolerance is DERIVED from it and the geometry (a position error of
    /// ~positionToleranceBohr on an atom at radius r from the fit's axis
    /// perturbs the recovered angle by ~positionToleranceBohr / r, so
    /// near-axis atoms need a wider angle tolerance than any fixed value).
    double positionToleranceBohr = 1e-4;
    /// Moment ratio below which a molecule counts as linear. Must be finite
    /// and in [0, 1).
    double linearRatio = 1e-6;
};

/// One atom of the exact geometry snapshot taken at detection time, in the
/// molecule's storage order.
/// \ingroup molecula-symmetry
struct GeometryAtomStamp {
    int atomicNumber = 0; ///< Nuclear charge of the atom.
    molecule::Vec3 coordinatesBohr{}; ///< Exact coordinates in Bohr.
};

/// One verified symmetry operation with its concrete geometry.
/// \ingroup molecula-symmetry
struct SymmetryElement {
    OperationKind kind; ///< What the operation is.
    int order; ///< n for Cn/Sn; 1 for identity, inversion, and mirrors.
    Eigen::Vector3d axis; ///< Normalized rotation axis (mirrors: plane
                          ///< normal); zero for identity and inversion.
};

/// Result of point-group detection.
/// \ingroup molecula-symmetry
struct SymmetryAnalysis {
    PointGroupName group; ///< The full detected group.
    PointGroup computational; ///< group reduced via LargestAbelianSubgroup.
    /// The verified operations: identity, inversion (when present), one
    /// mirror per verified normal, the maximal rotation per axis, and the
    /// verified improper rotations (S2n). The SALC generator selects the
    /// computational group's subset from this list; powers of a recorded Cn
    /// (e.g. C2 of a C6 axis) are derivable as rotations about the same axis.
    std::vector<SymmetryElement> elements;
    /// The position tolerance the analysis was produced with, in Bohr.
    double positionToleranceBohr = 1e-4;
    /// Exact atomic numbers and coordinates of the molecule in storage order
    /// at detection time. SALC generation compares this snapshot with the
    /// supplied molecule and refuses a different geometry or atom order.
    std::vector<GeometryAtomStamp> sourceGeometryOrder;
};

/// Detects the point group of a molecule, psi4-style [Turney2012].
///
/// The detector centers the molecule on its center of mass and classifies
/// the inertia tensor (linear / spherical / symmetric / asymmetric top),
/// then enumerates the automorphisms of the labeled atom set (same element,
/// all pair distances preserved within tolerance) with a deterministic
/// depth-first search, capped at 256. Each permutation is fit to its
/// proper and improper least-squares orthogonal transformation (Kabsch with
/// nullspace completion for planar sets), and a fit is kept when it maps the
/// atom set onto itself. Finding operations from the structure itself - not
/// from guessed axes - is what catches D2d's diagonal C2' axes, which no
/// pair-direction or plane-normal candidate set contains. Degenerate inertia
/// eigenvectors are never used (their basis is arbitrary), which makes the
/// result deterministic; per-fit classification is a deterministic serial
/// loop.
///
/// The full group names cover the supported finite groups: C1, Ci, Cs; Cn,
/// Cnv, Cnh, Dn, Dnh and Dnd for n = 2..8; the pure improper groups S4, S6 and
/// S8; T, Td, Th, O, Oh, I and Ih; and the linear labels `C∞v` and `D∞h`.
/// Computational reduction is to the eight Abelian `PointGroup` values.
/// Improper rotations S2n are tested for 2n = 4, 6, 8, 10, 12, 14 and 16, so
/// the Dnd groups through D8d are reachable. A pure S10, S12, S14 or S16
/// group, and any group with a principal rotation order above 8 (for example
/// C9, D9h or C10h), has no supported name and is refused with kUnsupported
/// rather than being reported as a subgroup; rotation angles are resolved
/// from the fitted angle, with a gap guard above order 16 so noise fits
/// cannot produce spurious high orders. Permutation enumeration is capped
/// at kMaxPermutationCandidates (256). The detector handles finite atom sets
/// with same-element labels and a geometry tolerance; it is not a general
/// continuous-symmetry engine. Any three-atom molecule is planar and therefore
/// at least Cs - the in-plane mirror is a genuine symmetry element. SALCs are
/// atom-space SALCs of the computational Abelian subgroup, not AO or integral
/// symmetry reductions.
/// \param molecule Validated molecule (coincident atoms already rejected).
/// \param options Tolerances; the defaults match psi4's strategy.
/// \returns The detected group, its Abelian reduction, the verified elements,
/// and the exact source geometry/order snapshot; kInvalidArgument when the
/// options or molecule state are invalid; kUnsupported for a pure S10, S12,
/// S14 or S16 group or a principal rotation order above 8; kNumericalFailure
/// when the mass-properties precheck overflows.
Result<SymmetryAnalysis> DetectPointGroup(const molecula::molecule::Molecule& molecule,
                                          const DetectOptions& options = {});

} // namespace molecula::symmetry
