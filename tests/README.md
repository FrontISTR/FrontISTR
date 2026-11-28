[日本語版](./README.ja.md)

# Tests

The tests of FrontISTR are evidence of its features, the correctness of its solutions and its performance, and confirm that changes to the source do not break them.
The tests registered in ctest run in CI on every change.

## Categories

The tests are divided into the following directories by what they check and how they pass.

| Directory | What it checks | How it passes |
|:--|:--|:--|
| [`unit/`](unit/README.md) | Behavior of functions and modules | The test program decides by itself |
| [`feature/`](feature/README.md) | Features as users see them (input diagnostics, restart, reproducing results under MPI, ...) | Agreement with the registered reference results |
| [`numerical/`](numerical/README.md) | Accuracy and properties of the numerical solution | Agreement with reference values, such as analytical solutions, within tolerances |
| [`performance/`](performance/README.md) | Time, memory and parallel scaling | Comparison with an earlier revision (no pass or fail) |

The ground for passing is written in the test itself, so that the test shows it.
If the ground is only in documents or merge requests, what the test proves cannot be checked later.

- unit: the reasons for the values compared with and their tolerances, in the test program
- feature: how the reference results were confirmed to be reasonable (a hand calculation, a comparison with a theoretical value, ...), at the top of the control file
- numerical: the formula and source of the reference values and the reasons for the tolerances, at the top of `expected.txt`

The cases in `_archive/` are not registered.

## Adding tests

### Changes that need a test

Add a test for these changes.

- A feature, keyword or parameter is added
- A bug is fixed. Add a case that reproduces the bug, and confirm that it fails on the revision before the fix
- The accuracy of an element, material or method is claimed
- A change affects performance. Compare with the earlier revision in performance, and add a case only when the existing ones do not show the difference

A change that does not change behavior, such as refactoring, needs no new test; confirm that all the existing tests pass.

### Conditions of a test

A new test should meet these conditions.

- A case checks one thing, written at the top of its control file or program
- Confirm once that it fails when the part it checks is broken
- A case of unit, feature or numerical finishes in a few seconds

Do not add these cases.

- A case that checks only what an existing case checks
- A case whose pass or fail cannot be explained
- A slow case (except in performance)

### Choosing where to add

Choose where to add a test by what it checks, not by the model or the kind of analysis it uses,
so that the directory of a failing test tells what broke.
The cases of `feature/solver/saamg/`, for example, use the mesh and loads of a cantilever, but they check the SA-AMG preconditioner,
so they are under the linear solvers (`solver/`), not under the kind of analysis (`analysis/static/`).

The usual question is feature or numerical.
A reference result of feature is an output of FrontISTR itself, so it can only show that a result has not changed.
If the correctness of the solution can be shown against reference values independent of FrontISTR, add the test to numerical.

The folder within a category follows the README of that category.

### Changing existing tests

- Recreate a reference result of feature only when the reason for the change can be explained. A change that cannot be explained is treated as a bug.
- Do not change the reference values or tolerances of numerical to make a test pass. When changing them, write the new ground in `expected.txt`.

### Files to refer to

| File | Contents |
|:--|:--|
| The README of each category | Folder layout and how to make a case |
| Top of `tests/test.sh` | Files to prepare in a case folder, and their effects |
| Top of `tests/compare_res.pl` | How results are compared with the references |
| Top of `tests/compare_expected.pl` | Format of `expected.txt` of numerical |
| `tests/create_reference.sh` | How reference results are made |
| `tests/CMakeLists.txt` | When tests are registered |
| Top of `tests/performance/benchmark.pl` | Environment variables, entries of `cases.json` and thresholds of the benchmark |

## Running the tests

The tests of unit, feature and numerical are run by ctest.
Tests are named and labelled as follows, so that `-L` can select a category, a folder or an execution mode.

```
name   test_<execution mode>_<path relative to tests>    e.g. test_serial_feature/analysis/eigen/exJ
label  <path relative to tests>,<execution mode>         e.g. feature/analysis/eigen/exJ,serial
```

```
ctest                       # all
ctest -L '^feature/'        # one category
ctest -L analysis/eigen     # one folder
ctest -L ',serial$'         # one execution mode (serial / openmp / mpi / hybrid)
ctest --output-on-failure   # show the output of failed tests
```

The tests run by `test.sh` keep their input and results in `run_test/<test name>/<date>/`.
performance is not registered in ctest, and runs through the `benchmark` build target.
