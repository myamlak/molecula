# Changelog

All notable changes to `molecula` are recorded here.

## [Unreleased]

### Added

- `tools/gen_full_group_tables.py`, the generator of `full_group_tables.hpp`,
  with a `--check` mode that CI runs.

## [0.5.0] - 2026-12-28

### Added

- `ErrorCode::kNumericalFailure` and `ErrorCode::kUnsupported`, with
  `NumericalFailure` and `Unsupported` error builders, and Doxygen
  documentation for the error header.
- Symmetry detection of `S10`, `S12`, `S14` and `S16` improper rotations, so
  `D5d`, `D6d`, `D7d` and `D8d` are reachable; a pure `S10`, `S12`, `S14` or
  `S16` group and any group with a principal rotation order above 8 (for
  example `C9`, `D9h` or `C10h`) are refused with `kUnsupported` instead of
  being reported as a subgroup. Rotation orders above 16 are resolved from
  the fitted angle with a gap guard.
- `tools/requirements-periodic.txt` pinning the periodic-table data packages,
  and a README requirements section with compiler, CMake, Eigen and Boost
  floors and the explicit supported point-group list.

### Changed

- `MOLECULA_BUILD_TESTS` defaults to `ON` only when molecula is the top-level
  project and `OFF` when consumed as a subdirectory or through
  `FetchContent`.
- The Boost adapter requires only header-only Boost headers
  (`Boost::headers`), not a compiled Boost component.
- The CMake package version accepts the same minor version only before 1.0.
- Mass-property and nuclear-repulsion overflows and eigensolver failures
  report `kNumericalFailure` instead of `kInvalidArgument`.
- The periodic-table provenance in `THIRD_PARTY_NOTICES.md` cites the public
  `myamlak/bladawiec` tag `v0.1.0`, the pinned data packages and separate
  literature references for isotope masses (Audi & Wapstra 1995), standard
  atomic weights (Coplen 2001) and natural isotope abundances (Rosman &
  Taylor 1998). The generated table header cites the literature references
  and its source file.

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
