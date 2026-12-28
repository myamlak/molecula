#pragma once

// Regression corpus for point-group detection: molecules whose coordinates
// are exact symmetries by construction (seeds transformed by the group
// generators), so the detector is tested against ground truth, not
// hand-typed approximations. Test-only - not part of the public API.

#include "molecula/molecule/molecule.hpp"

namespace molecula::symmetry::testing {

/// H2O, bent in the yz plane: C2v.
molecula::Result<molecula::molecule::Molecule> MakeWater();

/// Planar C2H4: D2h.
molecula::Result<molecula::molecule::Molecule> MakeEthene();

/// Regular hexagon, C6H6: D6h.
molecula::Result<molecula::molecule::Molecule> MakeBenzene();

/// Pyramidal NH3: C3v.
molecula::Result<molecula::molecule::Molecule> MakeAmmonia();

/// Tetrahedral CH4: Td.
molecula::Result<molecula::molecule::Molecule> MakeMethane();

/// Octahedral SF6: Oh.
molecula::Result<molecula::molecule::Molecule> MakeSulfurHexafluoride();

/// Linear CO2: D infinity h.
molecula::Result<molecula::molecule::Molecule> MakeCarbonDioxide();

/// Linear HF: C infinity v.
molecula::Result<molecula::molecule::Molecule> MakeHydrogenFluoride();

/// Twisted (non-planar) H2O2: C2.
molecula::Result<molecula::molecule::Molecule> MakeTwistedHydrogenPeroxide();

/// Planar trans-HN=NH: C2h.
molecula::Result<molecula::molecule::Molecule> MakeTransDiazene();

/// Allene H2C=C=CH2 with perpendicular end planes: D2d.
molecula::Result<molecula::molecule::Molecule> MakeAllene();

/// meso-CHFCl-CHFCl (substituents mirrored through the center): Ci.
molecula::Result<molecula::molecule::Molecule> MakeMesoDifluoroethane();

/// Planar HOF: Cs.
molecula::Result<molecula::molecule::Molecule> MakeHypofluorousAcid();

/// Eclipsed C2H6: D3h.
molecula::Result<molecula::molecule::Molecule> MakeEclipsedEthane();

/// Staggered C2H6: D3d.
molecula::Result<molecula::molecule::Molecule> MakeStaggeredEthane();

/// S8 crown: D4d.
molecula::Result<molecula::molecule::Molecule> MakeS8Crown();

/// No symmetry at all: C1.
molecula::Result<molecula::molecule::Molecule> MakeGenericC1();

/// Four identical atoms on the D2 orbit of a generic seed (a, b, c): D2.
molecula::Result<molecula::molecule::Molecule> MakeD2Synthetic();

/// Eight atoms on the D2d orbit pair of two seeds: four identical atoms on
/// the C2' axes (the xy diagonals, z = 0) plus four in the allene ring
/// pattern: D2d. The S4 axis (z) carries no atom, so the C2 on it fixes
/// nothing while each C2' fixes its two axis atoms.
molecula::Result<molecula::molecule::Molecule> MakeD2dSynthetic();

/// Four identical atoms on the S4 orbit of a generic seed: pure S4.
molecula::Result<molecula::molecule::Molecule> MakeS4Synthetic();

/// Six identical atoms on the S6 orbit of a generic seed: pure S6.
molecula::Result<molecula::molecule::Molecule> MakeS6Synthetic();

/// Eight identical atoms on the S8 orbit of a generic seed: pure S8.
molecula::Result<molecula::molecule::Molecule> MakeS8Synthetic();

/// Twenty identical atoms on the D5d orbit of a generic seed (C5, a
/// perpendicular C2 and inversion): D5d, with an S10 improper rotation.
molecula::Result<molecula::molecule::Molecule> MakeD5dSynthetic();

/// Twenty-four identical atoms on the D6d orbit of a generic seed (S12 and
/// a perpendicular C2): D6d, with an S12 improper rotation.
molecula::Result<molecula::molecule::Molecule> MakeD6dSynthetic();

/// Twenty-eight identical atoms on the D7d orbit of a generic seed (S14 and
/// a perpendicular C2): D7d, with an S14 improper rotation.
molecula::Result<molecula::molecule::Molecule> MakeD7dSynthetic();

/// Thirty-two identical atoms on the D8d orbit of a generic seed (S16 and a
/// perpendicular C2): D8d, with an S16 improper rotation.
molecula::Result<molecula::molecule::Molecule> MakeD8dSynthetic();

/// Thirty-six identical atoms on the D9d orbit of a generic seed (S18 and a
/// perpendicular C2): D9d, refused because its C9 order is above 8.
molecula::Result<molecula::molecule::Molecule> MakeD9dSynthetic();

/// Twenty identical atoms on two offset S10 orbits: pure S10 (refused by the
/// detector; no PointGroupName).
molecula::Result<molecula::molecule::Molecule> MakeS10Synthetic();

/// Twenty-four identical atoms on two offset S12 orbits: pure S12 (refused).
molecula::Result<molecula::molecule::Molecule> MakeS12Synthetic();

/// Twenty-eight identical atoms on two offset S14 orbits: pure S14 (refused).
molecula::Result<molecula::molecule::Molecule> MakeS14Synthetic();

/// Thirty-two identical atoms on two offset S16 orbits: pure S16 (refused).
molecula::Result<molecula::molecule::Molecule> MakeS16Synthetic();

/// Twelve identical atoms on the T orbit of a generic seed: pure T.
molecula::Result<molecula::molecule::Molecule> MakeTSynthetic();

/// The T orbit plus its inverted copy (24 atoms): Th.
molecula::Result<molecula::molecule::Molecule> MakeThSynthetic();

} // namespace molecula::symmetry::testing
