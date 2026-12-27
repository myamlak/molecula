# molecula release notes

## 0.4.0 - 2026-12-27

`molecula` 0.4.0 adds the optional `molecula::symmetry` component to the
molecule, mass, connectivity and NWChem basis/ECP components.

### Highlights

- Point-group detection for the supported finite groups and linear `C∞v` /
  `D∞h`, with reduction to the eight Abelian computational groups, verified
  operation records and deterministic serial execution.
- Abelian character tables, full-group character tables with irrep dimensions
  and subgroup correlations, and atom-space symmetry-adapted linear
  combinations (SALCs) of the computational Abelian subgroup.
- Detector options and explicit limits: `S2n` improper rotations are tested for
  `2n = 4, 6, 8` and permutation enumeration is capped at 256 candidates.
  SALCs are atom-space SALCs, not AO or integral symmetry reductions.
- `MOLECULA_BUILD_SYMMETRY` requires `MOLECULA_BUILD_MASS`; both use Eigen3
  3.4 or newer. Optional components remain off by default.

### Components available in this release

- `molecula::molecule`: standard-library atoms, validated Bohr geometry,
  elements/isotopes and atom-order maps.
- `molecula::mass`: optional Eigen-backed mass properties and nuclear
  repulsion.
- `molecula::connectivity` and `molecula::connectivity_boost`: standard
  library CSR adjacency and the optional Boost.Graph adapter.
- `molecula::basisset`: NWChem basis/ECP parser; the basis corpus is
  distributed separately.
- `molecula::symmetry`: optional Eigen-backed point-group detection, operation
  records, character/full-group tables and SALCs.

### Build and install

The molecule and connectivity core require only a C++23 standard library.
Eigen3 is needed for mass and symmetry, and Boost.Graph for the optional
connectivity adapter. Set `-DMOLECULA_BUILD_TESTS=OFF` for an install-only
build that performs no network access; with tests enabled and no installed
GTest package, configure fetches pinned GoogleTest v1.17.0.

See the [CHANGELOG](CHANGELOG.md) for the full history and the
[documentation](https://myamlak.github.io/molecula/) for the API reference.
