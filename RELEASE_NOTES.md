# molecula release notes

## 0.5.0 - 2026-12-28

`molecula` 0.5.0 is a corrections and hardening release for the molecule, mass,
connectivity, NWChem basis/ECP and symmetry components.

### Highlights

- Point-group detection now covers `S10`, `S12`, `S14` and `S16` improper
  rotations, so `D5d` through `D8d` are reachable. A pure `S10`, `S12`, `S14`
  or `S16` group and any group with a principal rotation order above 8 (for
  example `C9`, `D9h` or `C10h`) are refused with `kUnsupported` instead of
  being reported as a subgroup; rotation orders above 16 are resolved from
  the fitted angle with a gap guard.
- `ErrorCode::kNumericalFailure` and `ErrorCode::kUnsupported` with matching
  error builders, and Doxygen documentation for the error header.
  Mass-property and nuclear-repulsion overflows and eigensolver failures
  report `kNumericalFailure`.
- Packaging: `MOLECULA_BUILD_TESTS` defaults to `ON` only when molecula is the
  top-level project and `OFF` in `add_subdirectory` or `FetchContent`
  consumption; the Boost adapter requires only header-only Boost headers;
  the CMake package version accepts the same minor version only before 1.0;
  an install ships every public header and a consumer example; the README
  lists the compiler, CMake, Eigen and Boost floors and the supported
  point-group list.
- Provenance: `THIRD_PARTY_NOTICES.md` cites separate references for isotope
  masses (Audi & Wapstra 1995), standard atomic weights (Coplen 2001) and
  natural isotope abundances (Rosman & Taylor 1998); the periodic-table data
  package pins live in `tools/requirements-periodic.txt`.

### Detector limits

- `S2n` improper rotations are tested for `2n = 4, 6, 8, 10, 12, 14, 16` and
  permutation enumeration is capped at 256 candidates. SALCs are atom-space
  SALCs of the computational Abelian subgroup, not AO or integral symmetry
  reductions.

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
