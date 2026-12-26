# Changelog

All notable changes to `molecula` are recorded here.

## [Unreleased]

### Added

- `molecula::molecule`: standard-library-only atoms, validated Bohr geometry,
  generated periodic-table and isotope data, input-preserving atom order and
  explicit canonical order with both index maps.
- Validation of non-finite coordinates and non-finite or negative isotope
  masses, with zero as the only default-isotope sentinel.
- Installable CMake package, deterministic periodic-table regeneration check and
  external consumer smoke example.
