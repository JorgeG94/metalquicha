# The build system, the serial build and compilers

`CMAKE_STYLE.md` is the style guide; this is what is not obvious from it. Read from `AGENTS.md`, which says when.

## Build System

`CMAKE_STYLE.md` is the guide. The short version: the top-level `CMakeLists.txt`
is an outline of four `include()`s, every dependency is declared in its own
`cmake/modules/Find<pkg>.cmake` through `mqc_fetch`, every option lives in
`cmake/MqcOptions.cmake`, and validation programs go through
`mqc_add_validation_program`. `CMakePresets.json` carries the configurations
worth remembering, `perlmutter` among them.

### Building serially

`-DMQC_ENABLE_SERIAL=ON` turns off OpenMP, MPI and tblite together, leaving
BLAS/LAPACK as the only parallel-adjacent dependency. The three go together
because they are not independent: tblite is built with OpenMP and cannot be
configured without it, and a build with neither has no reason to carry MPI.

It exists for a compiler that cannot yet build the parallel forms, not for
speed -- nothing is threaded, nothing is distributed, and the fragment loop
runs one fragment at a time. Do not benchmark against it.

Two things it does that are not obvious. It sets
`CMAKE_DISABLE_FIND_PACKAGE_OpenMP`, because libfint runs its own
`find_package(OpenMP)` to make its shell-quartet workspace `!$omp
threadprivate` and would otherwise put the flag back. And it compiles
`compat/omp_lib_serial.f90`, which answers the OpenMP runtime API as one
thread: the `!$omp` directives vanish without the flag but the twenty-odd
unguarded `use omp_lib` statements do not, and gfortran leaves
`omp_get_max_threads_` in libgomp. Linking libgomp instead would work and would
be one line, but it restores the dependency the mode exists to remove and
reports the machine's core count in a build with no parallel region to use it.

The whole CPU validation suite -- 307 cases -- passes on a serial gfortran
build.

**LFortran** is why this exists. As of 0.66.0 every source file in this project
compiles and `libmetalquicha.a` links; the `mqc` executable does not, and
`.github/workflows/lfortran-build.yml` therefore builds the library target and
stops there. It is a pinned 0.66.0, deliberately -- LFortran moves fast enough
that a floating version turns the job red for reasons unrelated to the commit.

What stops the executable is two LFortran codegen bugs, both reached only when a
*program* forces a module's procedures to be instantiated, which is why the
library goes through and the binary does not:
`visit_StructConstructor() not implemented`, on a component default initialised
by a structure constructor -- pic-mpi's serial `comm_t`, `request_t` and `win_t`
-- and `Internal error: x is nullptr`, reached from `run_calculation`. Neither
is anything in this tree. Reproducers are kept outside this repository.

The widest-reaching gap is still that a continued `!$omp` directive is rejected
-- 359 of them across 23 files -- which is what makes serial the only shape
worth trying. LFortran also needs `--implicit-interface`,
`--mangle-underscore-external` and `--legacy-array-sections`, set in
`cmake/CMakeLists.txt`; each is load-bearing and each is commented there. The
second of those mangles `bind(c)` binding labels as well as Fortran externals,
which is what stops libxc's own Fortran examples from linking; the library
target does not build them.

## Compiler Support

| Compiler | Status |
|----------|--------|
| gfortran 11+ | Full support |
| Intel ifort | Full support |
| Intel ifx | Full support, built with 2026.2; 2025.0 and 2025.1 stop with an internal error on `mqc_json_config_reader.f90` |
| nvfortran | Partial (no tblite) |
| LLVM Flang | Partial (no tblite); 22, not 20, and the Makefile generator |
| LFortran 0.66 | Library only, serial build; see "Building serially" |

`.github/workflows/compilers.yml` builds gfortran 11 and 15, ifx and flang on
every pull request. What that took:

- **gfortran 11 miscompiles a function returning an allocatable `len=:`
  array**: every element lands on the first. It shows as "basis set file not
  found". Give such a result a fixed length.
- **flang under Ninja loses submodule dependencies.** Its preprocessor folds a
  long line, CMake scans the folded text, and a submodule is compiled before
  its parent. The Makefile generator scans the source itself.
- **flang 20 miscompiles json-fortran**: every deck ends in a segmentation
  fault before anything is printed. json-fortran on its own shows it, at any
  optimisation; 22 is right.
- conda-forge's flang ships no `omp_lib`.
- **An absent optional `allocatable` may not be passed on to an optional dummy
  that is not `allocatable`.** gfortran and ifx let it through; flang reads a
  null descriptor and crashes. Give the inner dummy the attribute, or test
  `present` before the call.
- conda-forge's ifx needs `-latomic`.

## Dependencies

| Library | Purpose |
|---------|---------|
| tblite | xTB quantum chemistry engine |
| pic | Utility library (sorting, logging, timers) |
| pic-mpi | MPI wrapper layer |
| pic-blas | BLAS/LAPACK interface |
| test-drive | Unit testing framework |
| jsonfortran | I/O |

## Dependency tests in ctest

`cmake/MqcDependencies.cmake` turns off every dependency test suite that can be turned off, which is all but two. `mctc-lib` and `dftd4` `add_subdirectory("test")` unconditionally and cannot be configured away, so their ~38 cases remain. `ctest --preset mqc`, or `ctest -R "mqc"`, filters to this project's own.

## Coverage

The build type is `Coverage-mqc`, not `Coverage`: the flags are applied for that type only, in `cmake/CMakeLists.txt`.

```bash
cmake -DCMAKE_BUILD_TYPE=Coverage-mqc -B build && cmake --build build && cmake --build build --target coverage   # needs lcov, GCC only
```

## CI: what runs when, and the dependency cache

- A pull request runs lint (`check-precommit.yml`), the compiler builds (`compilers.yml`) and LFortran. `main` runs those, nvfortran and the docs deploy. The feature matrix with its tests, and coverage, are started by hand for now, from the Actions tab or with `gh workflow run <file> --ref <branch>`. The `LONG` tests run on `main`, and elsewhere only when the `long_tests` box is ticked. Start the matrix on `main` after a pin moves, or the cache stays empty.
- Lint runs first. The matrix and coverage call `check-precommit.yml` as their first job and wait for it, because `needs` cannot reach another workflow. On `main` they do not wait.
- nvfortran takes forty minutes to an hour for the executable alone, so it runs on `main` only. Start it by hand on a branch that might trouble it.
- nvfortran loads every module a file reaches, private `use`s included, so a widely used module that pulls in a backend costs all its callers. That is why `mqc_czt_bridge` is interfaces and its code a submodule: worth about a quarter of the build. The runners differ by as much, so compare a time with that run's own dependency build.
- In a submodule, nvfortran takes a module function for one of the same name in a module it reads, imported or not, and refuses the definition (`NVFORTRAN-S-1056`). Give it a name of its own; order, `pure` and `module procedure` do not help.
- The matrix and nvfortran cache `build/_deps`, built by the target `mqc_dependencies`. Only `main` saves, branches read. The configure is always from scratch and this project's own objects are never in it.
- The key carries the CPU, because Release is `-march=native` and hosted runners are not all the same machine; the compilers, because `environment.yml` does not pin them; and the hash of `cmake/**`, so moving a pin misses. A miss costs only the old build time.
- Object timestamps are what makes it work: the archive keeps them, so the restored objects are newer than the restored sources. Anything that touches `_deps/*-src` at configure time makes the cache useless without breaking anything; the number of `Building` lines in "Build the dependencies" shows it.

**gfortran 13 can leave `x = matmul(a, y)` at the length `x` had.** With `x`
allocatable and already allocated to another length, `a` a matrix and `y` a
vector, and any `-O`, the product is inlined and `x` is not reallocated: 3
elements for a product of 1, and anything done with `x` after that reads or
writes past what it is multiplied with. A loop over atoms with different
numbers of orbitals did it (`mqc_czt_atomic_partition`): most molecules ran and
gave the right numbers, one aborted in `realloc`. `-fcheck=all` finds it at once.
A product with the vector first, and one of two matrices, are reallocated.
Allocate it and assign to `x(:)`.
