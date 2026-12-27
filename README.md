# molecula

`molecula` is a standalone C++23 library for validated molecular geometry and
selected structure-level utilities used by molecular and quantum-chemistry
software.

## Components

- `molecula::molecule`: standard-library-only atoms, validated Bohr geometry,
  elements/isotopes, and explicit atom-order maps.
- `molecula::mass`: optional Eigen-backed centre of mass, inertia, principal
  moments/axes, and nuclear repulsion.
- `molecula::connectivity`: covalent-radius heuristic and CSR adjacency.
- `molecula::connectivity_boost`: optional CSR-to-Boost.Graph adapter.
- `molecula::basisset`: NWChem basis/ECP model and parser. It accepts caller
  data; the separately distributed corpus is optional.
- `molecula::symmetry`: optional Eigen-backed point-group detection, operation
  records, character tables and atom-space SALCs.

The library does not own integral engines, SCF, qcx backends, or harmonic/
anharmonic vibrational evaluation. It has no runtime dependency on qcx.

## Build

The molecule and CSR connectivity targets require only a C++23 standard library
implementation. Eigen3 is needed only for mass and symmetry; Boost.Graph is
needed only for the optional adapter. The optional components are off by default.
The NWChem basis/ECP parser has its own option and takes caller-supplied text,
file paths or directories; the basis corpus is a separate data package and is
not required to build or test the parser.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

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
`D∞h`, reduces them to the eight Abelian computational groups, tests improper
`S2n` rotations for `2n = 4, 6, 8`, and caps permutation enumeration at 256
candidates. Its SALCs are atom-space SALCs of the computational Abelian
subgroup, not AO or integral symmetry reductions. Enable the basis/ECP parser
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
  -DCMAKE_INSTALL_PREFIX="$PWD/install"
cmake --build build-install --parallel
cmake --install build-install
cmake -S examples/consumer -B build-consumer -G Ninja \
  -DCMAKE_PREFIX_PATH="$PWD/install"
cmake --build build-consumer --parallel
./build-consumer/molecula-consumer
```

Expected consumer output: `atoms=2 electrons=2`.
