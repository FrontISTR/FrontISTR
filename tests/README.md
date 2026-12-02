[Japanese Version](./README.ja.md)

Run test
---------

Use [ctest][ctest].
We assume here that FrontISTR project is built by [cmake][cmake]:

```
git clone https://gitlab.com/FrontISTR-Commons/FrontISTR
cd FrontISTR   # we call here as FRONTISTR_HOME
cmake . -Bbuild
cmake --build build/ -j $(nproc)
```

Then `fistr1` and other executables are built in `${FRONTISTR_HOME}/build`.
You can run test on this directory:

```
cd build/
ctest
```

### Labels of tests

Tests are managed by ctest's label. There are 4 labels about parallelization:

Labels describe execution modes, not build types. CMake registers only modes
supported by `WITH_MPI` and `WITH_OPENMP`; every build supports `serial`.
`with_mumps/*` and `with_mkl/*` are registered only when the corresponding
solver is enabled. Non-MPI builds exercise sequential MUMPS, while MPI runs
of `with_mkl/*` exercise Cluster PARDISO. `with_refiner/*` is registered only
when REVOCAP_Refiner is enabled (`WITH_REFINER`). `unit/saamg` holds unit tests
that check the building blocks of the SA-AMG preconditioner directly, without
`fistr1`; they are registered only when LAPACK is enabled (`WITH_LAPACK`) and
the build is not for Windows, and only in the `serial` and `openmp` modes since
they run on a single process. `unit/directmf` holds unit tests of the DIRECTmf
solver under the same conditions; its MPI test `mpi` is registered in every
mode of an MPI build, and `mpi_np4` runs it on 4 processes in the `mpi` mode.
`unit/input` runs `fistr1` on inp files made from the mesh of
`analysis/inp/standalone_static` to check the input diagnostics, including
inputs that must stop, in the `serial` mode of every build.
`unit/curing` checks the integration of the cure kinetics of curing materials
against closed-form solutions, in the `serial` and `openmp` modes of every build.
Reconfigure after changing build options;
CTest uses the generated test list rather than detecting libraries at run time.

| label | OpenMP | MPI |
|:------|:------:|:---:|
|serial | OFF    | OFF |
|openmp | ON     | OFF |
|mpi    | OFF    | ON  |
|hybrid | ON     | ON  |

To execute labeled tests, please run [ctest][ctest] with `-L` (`--label-regex`) flag:

```
ctest -L mpi
```

In addition to these parallelization labels, there are labels for "target".
As described below, [cmake][cmake] seeks tests in this directory,
and put a label `analysis/eigen/exJ` to tests for `${FRONTISTR_HOME}/tests/analysis/eigen/exJ` for example.
To run tests on this directory, please use this label:

```
ctest -L analysis/eigen/exJ
```

Because `-L` flag can select by partial match, 

```
ctest -L analysis
```

will executes all tests in `${FRONTISTR_HOME}/tests/analysis`

### Configure test output

As a general technique of [ctest][ctest],

```
ctest -V
```

displays all output of test processes, and

```
ctest --output-on-failure
```

displays the output of failed tests. See `ctest -h` for detail.

Benchmark
---------

The `benchmark` build target builds the current source and another revision in
separate build directories, runs four tutorial benchmarks, and writes a JSON
comparison under `build/benchmark-results/`. Revisions use temporary worktrees;
uncommitted changes are benchmarked from the current working tree and identified
as such in the JSON. Both binaries use the current tutorial inputs, with the
same solver settings. Regression CTest tests are not run by this target.
Elapsed time includes input preparation, partitioning (for MPI), solving and
output. Successful completion is checked; reference results are not compared.
The runner uses only Perl core modules; the test suite already requires Perl
for `compare_res.pl`.

```
make -C build benchmark
BENCHMARK_REF=v5.5.0 make -C build benchmark
BENCHMARK_REF=master make -C build benchmark
BENCHMARK_CASE=10_contact_2tubes BENCHMARK_MODE=serial make -C build benchmark
```

The latest tag reachable from `HEAD` is the default comparison revision. Both
revisions use every non-internal entry from the invoking build's CMake cache,
including compilers, flags, dependency paths, and project options. Extra
configure arguments can be supplied with `BENCHMARK_CMAKE_ARGS`.

A previous report can supply the baseline measurement when its commit and
environment fingerprint match:

```
BENCHMARK_REF=v5.5.0 \
BENCHMARK_BASELINE_JSON=build/benchmark-results/previous.json \
make -C build benchmark
```

Large regressions are highlighted but do not fail the target by default. Set
`BENCHMARK_FAIL_ON_REGRESSION=1` to make critical regressions fail it. Test
failures always make the target fail.

The cases are `19_conrod` (CG/ML), `15_eigen_spring` (MUMPS),
`10_contact_2tubes` (CG/SSOR), and `05_plastic_cylinder` (unchanged CG/SSOR).
Solver overrides are applied to disposable input copies. ML and MUMPS must be
enabled to run all four cases; otherwise dependent cases are skipped with a
message. `BENCHMARK_CASE` explicitly selects one case and fails if its dependency
is disabled;
`BENCHMARK_MODE` selects serial, openmp, mpi or hybrid execution (default: the
build mode), using one or two processes and threads. Each solver and partitioner
invocation has a 180-second timeout; failures always fail the benchmark.

GitLab CI reuses the four Ubuntu 24.04 builds and builds four matching baselines.
It covers all nine valid build/execution-mode combinations, with one job per
combination. Serial/openmp builds run 2tubes and plastic cylinder; mpi/hybrid builds
also run conrod and eigen spring because ML and MUMPS are enabled in those builds.
The nine benchmark jobs each measure their two or four cases sequentially.
MPI execution partitions each tutorial mesh
into two domains; OpenMP execution uses two threads. Each job runs baseline then
current on the same runner and saves JSON and execution logs.
Normal regression tests retain their existing build matrix.

Add test
---------

[cmake][cmake] seeks mesh data (`*.msh`, or `*.inp` read with `TYPE=INP`) from `${FRONTISTR_HOME}/tests/`, and then registers it as a test target.
This target compares the result of `fistr1` of current build with reference build,
and tests the difference is enough small.
In order to append a new test, you should

1. Create a directory under `${FRONTISTR_HOME}/tests`
    - Directories created in analysis, lib and solver are always included in the test run.
    - Directories created in with_[mkl|mumps|ml] are included in the test run when the cmake option -DWITH_[MKL|MUMPS|ML] is ON.
    - Directories created in _archive are not included in the test run.
2. Put `*.msh` (or `*.inp`) and `*.cnt` files
    - An `*.inp` file without a `*.cnt` file of the same name is run with the file itself as the control file.
3. Generate reference result by `${FRONTISTR_HOME}/tests/create_reference.sh`
4. and Confirm this result is correct by your eye

Be sure that because `create_reference.sh` uses executable binary `${FRONTISTR_HOME}/build/fistr/fistr1` by default, you have to build it in advance.
Be sure that because `create_reference_docker.sh` uses official release image, you need the authority for execution of [Docker][docker].

### Frequency response analysis

Frequency response analysis (`!SOLUTION,TYPE=DYNAMIC` with the second item of the first `!DYNAMIC` data line set to `2`)
superposes the modes obtained by a preceding eigen analysis.
When `<mesh>_eigen.cnt` is placed beside `<mesh>.msh`, `test.sh` and `create_reference.sh` run the eigen analysis first
and hand its outputs over to the frequency response analysis.

| handed over | file name |
|:------------|:----------|
| eigenvalues (log)      | `eigen_0.log` |
| eigenvectors (result)  | `<mesh>_eigen.res` |
| time history output    | `<mesh>_dyna.res` |

So `!EIGENREAD` of `<mesh>.cnt` has to specify `eigen_0.log` as its log file.
Both the frequency sweep result `<mesh>.res.0.*` and the time history result `<mesh>_dyna.res.0.*` are compared with the reference.

The tests under `${FRONTISTR_HOME}/tests/analysis/freq` are separated by the condition each of them varies.
A new test case is added to the directory of the condition it exercises, and the other conditions are kept
as the base configuration so that the effect of the varied condition stays isolated.

| directory  | varied condition | cases |
|:-----------|:-----------------|:------|
| `element`  | element type     | `FQ341` `FQ342` `FQ351` `FQ352` `FQ361` `FQ362` |
| `load`     | `!FLOAD`         | `FQL01` real, `FQL02` imaginary, `FQL03` complex on several groups and DOFs, `FQL04` traction on a surface group |
| `boundary` | `!BOUNDARY`, `!FACCELERATION` | `FQB01` cantilever, `FQB02` additional sliding support, `FQB03` both ends fixed, `FQB04` acceleration input at the free end, `FQB05` acceleration input at the fixed end |
| `modal`    | damping and mode range | `FQM01` mass proportional, `FQM02` mass and stiffness proportional, `FQM03` `!EIGENREAD` starting from the 2nd mode |
| `output`   | `!OUTPUT_RES`    | `FQO01` nodal strain and principal values, `FQO02` elemental values |

The base configuration is a 1.0 x 0.2 x 0.1 cantilever of 361 elements fixed at `FIX`,
loaded at `LOADP` in the z direction, 5 modes, Rayleigh damping of alpha=0 and beta=1.0E-4,
and a frequency sweep of 5 points up to 250 Hz.

The response is complex, so every item of the result file is written twice, with the
label suffixed by `_real` and `_imag`.

### Thermal stress analysis reading temperatures from results

A static analysis with `!TEMPERATURE, READRESULT` reads the temperatures from the result of a heat analysis.
When `<mesh>_heat.cnt` is placed beside `<mesh>.msh`, `test.sh` and `create_reference.sh` run the heat analysis first
and register its result `<mesh>_heat.res` as `fstrTEMP` for the static analysis.
Only the result of the static analysis `<mesh>.res.0.*` is compared with the reference.

[cmake]: https://cmake.org/cmake/help/latest/manual/cmake.1.html
[ctest]: https://cmake.org/cmake/help/latest/manual/ctest.1.html
[docker]: https://www.docker.com/
