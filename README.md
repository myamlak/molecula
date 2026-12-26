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

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Enable the optional mass properties, connectivity and Boost adapter (Eigen3 3.4+
and Boost.Graph are needed for these):

```sh
cmake -S . -B build-opt -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DMOLECULA_BUILD_MASS=ON -DMOLECULA_BUILD_CONNECTIVITY=ON \
  -DMOLECULA_BUILD_BOOST_ADAPTER=ON -DMOLECULA_BUILD_TESTS=ON
cmake --build build-opt --parallel
ctest --test-dir build-opt --output-on-failure
```

The Boost adapter requires connectivity; the symmetry and basis-set options are
reserved for later releases.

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
