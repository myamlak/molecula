# Changelog

All notable changes to `molecula` are recorded here.

## [0.4.0] - 2026-12-27

### Added

- `molecula::symmetry`: optional Eigen-backed point-group detection, operation
  records, Abelian character tables, full-group tables/correlations, and
  atom-space SALCs of the computational Abelian subgroup, with validated
  detector options, an exact source geometry/order stamp checked by SALC
  generation, deterministic serial execution, and the documented `S2n`
  `2n = 4, 6, 8` and 256-candidate limits. `MOLECULA_BUILD_SYMMETRY` requires
  `MOLECULA_BUILD_MASS`.

## [0.3.0] - 2026-12-27

### Added

- `molecula::basisset`: NWChem basis/ECP model and parser with caller
  text/path/directory entry points, strict locale-independent numeric parsing
  and a forced-fallback test option (`MOLECULA_FORCE_FLOAT_FALLBACK`); the
  basis corpus is distributed separately with its own manifest, checksums,
  licence and provenance.

## [0.2.0] - 2026-12-27

### Added

- `molecula::mass`: optional Eigen-backed centre of mass, inertia tensor,
  principal moments/axes and nuclear repulsion, with finite/in-range
  linearity-threshold and numerical-failure validation.
- `molecula::connectivity`: standard-library covalent-radius heuristic and
  validated CSR adjacency, with finite/non-negative tolerance validation and
  deterministic sorted, unique, symmetric rows.
- `molecula::connectivity_boost`: optional Boost.Graph adapter for validated
  CSR adjacency, built as a separate target from the dependency-free CSR core.
- `MOLECULA_BUILD_MASS`, `MOLECULA_BUILD_CONNECTIVITY` and
  `MOLECULA_BUILD_BOOST_ADAPTER` build options, optional-component CI
  activation and a core-only audit retaining no-Eigen/no-Boost connectivity.

## [0.1.0] - 2026-12-27

### Added

- `molecula::molecule`: standard-library-only atoms, validated Bohr geometry,
  generated periodic-table and isotope data, input-preserving atom order and
  explicit canonical order with both index maps.
- Validation of non-finite coordinates and non-finite or negative isotope
  masses, with zero as the only default-isotope sentinel.
- Installable CMake package, deterministic periodic-table regeneration check and
  external consumer smoke example.
