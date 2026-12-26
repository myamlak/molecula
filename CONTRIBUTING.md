# Contributing to molecula

- Public target dependencies must match the component graph; no target may link qcx.
- The molecule and CSR targets must compile without Eigen, Boost, OpenMP, MPI, CUDA, or any qcx target.
- Atom order is input-preserving by default; canonical sorting must remain explicit and return both index maps.
- Reject non-finite geometry and mass inputs before they enter sorting or derived numerical work.
- Keep serial deterministic reference implementations and test them independently of optional acceleration.
- No locale mutation; all numeric text parsing must be locale-independent and strict.
- The installed library and `MOLECULA_BUILD_TESTS=OFF` perform no network access; with tests ON and no installed GTest package, configure fetches pinned GoogleTest v1.17.0. Other ordinary configure, build and test steps do not download, and basis-data regeneration is an explicit tool operation.
- Add tests for rejection and refusal behaviour as well as happy paths.
- `elements.hpp` is generated from `tools/periodic/elements_data.json`; regenerate it with
  `python tools/periodic/generate_element_table.py` and run the `--check` mode in tests.
