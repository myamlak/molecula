# molecula

`molecula` is a standalone C++23 library for validated molecular geometry and
selected structure-level utilities used by molecular and quantum-chemistry
software.

## Documentation and project policies

- [API reference](https://myamlak.github.io/molecula/)
- [Release notes](RELEASE_NOTES.md)
- [Changelog](CHANGELOG.md)
- [Citation metadata](CITATION.cff)
- [License](LICENSE)
- [Contributing guide](CONTRIBUTING.md)
- [Security policy](SECURITY.md)
- [Third-party notices](THIRD_PARTY_NOTICES.md)

## Components

- `molecula::molecule`: standard-library-only atoms, validated Bohr geometry,
  elements/isotopes, and explicit atom-order maps.
- `molecula::mass`: optional Eigen-backed centre of mass, inertia, principal
  moments/axes, and nuclear repulsion.
- `molecula::connectivity`: standard-library covalent-radius heuristic and CSR
  adjacency.
- `molecula::connectivity_boost`: optional CSR-to-Boost.Graph adapter.
- `molecula::basisset`: NWChem basis/ECP model and parser. It accepts caller
  data; the separately distributed `molecula-basis-data` corpus is optional and
  carries its own manifest, checksums, licence and provenance.
- `molecula::symmetry`: optional Eigen-backed point-group detection, operation
  records, character tables, full-group tables/correlations and atom-space
  SALCs.

The library does not own integral engines, SCF, qcx backends, or harmonic/
anharmonic vibrational evaluation. It has no runtime dependency on qcx.

## Build

### Requirements

- CMake 3.27 or newer, and a generator such as Ninja (Ninja is optional; any
  CMake generator works).
- A C++23 compiler and standard library with `std::expected`: GCC 12+, Clang
  16+ (with libc++ 16+ or libstdc++ 12+), or MSVC 19.33+ (Visual Studio 2022
  17.3+). CI builds with GCC, Clang 21, Apple Clang and MSVC.
- Eigen3 3.4+ only for the optional mass and symmetry components.
- Boost headers (Boost.Graph) only for the optional connectivity adapter; the
  adapter uses no compiled Boost component.

The molecule and CSR connectivity targets require only a C++23 standard library
implementation. Eigen3 3.4+ is needed only for mass and symmetry; Boost.Graph
is needed only for the optional connectivity adapter. The optional components
are off by default.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

### Build options

| Option | Default | Notes |
| --- | --- | --- |
| `MOLECULA_BUILD_MASS` | `OFF` | Eigen-backed mass properties and nuclear repulsion. |
| `MOLECULA_BUILD_CONNECTIVITY` | `OFF` | Standard-library covalent-radius CSR connectivity. |
| `MOLECULA_BUILD_SYMMETRY` | `OFF` | Eigen-backed point groups, tables and SALCs; requires `MOLECULA_BUILD_MASS`. |
| `MOLECULA_BUILD_BASISSET` | `OFF` | NWChem basis/ECP parser; no corpus needed to build or test. |
| `MOLECULA_BUILD_BOOST_ADAPTER` | `OFF` | Boost.Graph adapter; requires `MOLECULA_BUILD_CONNECTIVITY`. |
| `MOLECULA_BUILD_TESTS` | `ON` top-level, `OFF` as a subproject | Builds tests. A consumer that pulls molecula in with `add_subdirectory` or `FetchContent` gets no tests and no configure-time download unless it sets this option `ON`. With tests ON and no installed GTest package, configure fetches pinned GoogleTest v1.17.0. Set `OFF` for an install-only, no-network build. |
| `MOLECULA_WARNINGS_AS_ERRORS` | `OFF` | Adds `-Werror` (GCC/Clang) or `/WX` (MSVC); CI enables it. |
| `MOLECULA_FORCE_FLOAT_FALLBACK` | `OFF` | Forces the locale-independent numeric-parser fallback instead of `std::from_chars` for floating point. |

Enable the optional mass properties, connectivity, symmetry and Boost adapter
(Eigen3 3.4+ and Boost.Graph are needed for these):

```sh
cmake -S . -B build-opt -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DMOLECULA_BUILD_MASS=ON -DMOLECULA_BUILD_CONNECTIVITY=ON \
  -DMOLECULA_BUILD_SYMMETRY=ON -DMOLECULA_BUILD_BOOST_ADAPTER=ON \
  -DMOLECULA_BUILD_TESTS=ON
cmake --build build-opt --parallel
ctest --test-dir build-opt --output-on-failure
```

The Boost adapter requires connectivity, and symmetry requires mass. The
symmetry detector names the supported finite point groups and linear `C∞v` and
`D∞h`: `C1`, `Ci`, `Cs`; `Cn`, `Cnv`, `Cnh`, `Dn`, `Dnh` and `Dnd` for
`n = 2..8`; the pure improper groups `S4`, `S6` and `S8`; and `T`, `Td`, `Th`,
`O`, `Oh`, `I` and `Ih`. It reduces them to the eight Abelian computational
groups, tests improper `S2n` rotations for `2n = 4, 6, 8, 10, 12, 14, 16` (so
`D5d` through `D8d` are reachable), refuses a pure `S10`, `S12`, `S14` or `S16`
group and any group with a principal rotation order above 8 (for example `C9`,
`D9h` or `C10h`) with a named unsupported error, and caps permutation
enumeration at 256 candidates. Its SALCs are atom-space SALCs of the
computational Abelian subgroup, not AO or integral symmetry reductions.
Enable the basis/ECP parser
with `-DMOLECULA_BUILD_BASISSET=ON`. To exercise the locale-independent
numeric-parser fallback on a standard library that provides floating-point
`std::from_chars`, configure a second build with
`-DMOLECULA_FORCE_FLOAT_FALLBACK=ON`; the comma-decimal locale test runs where
such a locale is installed and skips cleanly elsewhere.

Core-only configuration with no Eigen or Boost (the standard-library connectivity
core remains enabled):

```sh
cmake -S . -B build-core -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DMOLECULA_BUILD_MASS=OFF -DMOLECULA_BUILD_CONNECTIVITY=ON \
  -DMOLECULA_BUILD_SYMMETRY=OFF -DMOLECULA_BUILD_BASISSET=OFF \
  -DMOLECULA_BUILD_BOOST_ADAPTER=OFF -DMOLECULA_BUILD_TESTS=ON
cmake --build build-core --parallel
ctest --test-dir build-core --output-on-failure
```

Install and consume the package:

```sh
cmake -S . -B build-install -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$PWD/install" -DMOLECULA_BUILD_TESTS=OFF
cmake --build build-install --parallel
cmake --install build-install
cmake -S examples/consumer -B build-consumer -G Ninja \
  -DCMAKE_PREFIX_PATH="$PWD/install"
cmake --build build-consumer --parallel
./build-consumer/molecula-consumer
```

Expected consumer output: `atoms=2 electrons=2`. Add the optional component
flags to the install build above to install and consume those targets as well;
`examples/consumer/optional_main.cpp` is built as
`molecula-optional-consumer` when all optional targets are present. An install
ships every public header under `include/molecula/`; only targets for the
components enabled at configure time are exported and linkable. Before 1.0,
`find_package(molecula 0.4 ...)` accepts the same minor version only.

## Optional component examples

Link the installed targets from CMake:

```cmake
find_package(molecula 0.4.0 CONFIG REQUIRED)
target_link_libraries(app PRIVATE
  molecula::mass molecula::connectivity molecula::connectivity_boost
  molecula::basisset molecula::symmetry)
```

Sketch the optional entry points after constructing a validated
`molecula::molecule::Molecule`:

```cpp
#include <molecula/basisset/basis_set.hpp>
#include <molecula/connectivity/boost_adapter.hpp>
#include <molecula/connectivity/connectivity.hpp>
#include <molecula/mass/mass_properties.hpp>
#include <molecula/symmetry/detection.hpp>
#include <molecula/symmetry/salc.hpp>

auto mass = molecula::mass::ComputeMassProperties(molecule);
auto connectivity = molecula::connectivity::BuildConnectivity(molecule);
auto graph = molecula::connectivity::ToBoostGraph(*connectivity, molecule.AtomCount());
auto basis = molecula::basisset::ParseNwchemText(nwchem_text);
auto analysis = molecula::symmetry::DetectPointGroup(molecule);
auto salcs = molecula::symmetry::GenerateSalcs(molecule, *analysis);
```

Each call returns a `Result`; check the result before using its value.
