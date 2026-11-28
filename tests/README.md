[日本語版](./README.ja.md)

# Tests

The tests of FrontISTR confirm that changes to the source do not break its features, the correctness of its solutions or its performance.
The tests registered in ctest run in CI on every change.

## Categories

The tests are divided into the following directories by what they check and how they pass.

| Directory | What it checks | How it passes |
|:--|:--|:--|
| [`unit/`](unit/README.md) | Behavior of functions and modules | The test program decides by itself |
| [`feature/`](feature/README.md) | Features as users see them (input diagnostics, restart, reproducing results under MPI, ...) | Agreement with the registered reference results |
| [`numerical/`](numerical/README.md) | Accuracy and properties of the numerical solution | Agreement with reference values, such as analytical solutions, within tolerances |
| [`performance/`](performance/README.md) | Time, memory and parallel scaling | Comparison with an earlier revision (no pass or fail) |

A test is classified by what it checks, not by the model or the kind of analysis it uses,
so that the category of a failing test tells what broke.
A test that checks the convergence criterion on a contact example, for instance, is a test of the convergence criterion.

feature and numerical both run analyses, but they pass on different grounds.
A reference result of feature is an output of FrontISTR itself, so it can only show that a result has not changed.
Showing that a solution is correct needs a numerical test, which compares with reference values independent of FrontISTR.

The cases in `_archive/` are not registered.

## Adding a test

### When to add

Add a test for these changes.

- A feature, keyword or parameter is added
- A bug is fixed. Add a case that reproduces the bug, and confirm that it fails on the revision before the fix
- The accuracy of an element, material or method is claimed
- A change affects performance. Compare with the earlier revision in performance, and add a case only when the existing ones do not show the difference

A new test should meet these conditions.

- A case checks one thing, written at the top of its control file or program
- Confirm once that it fails when the part it checks is broken
- A case of unit, feature or numerical finishes in a few seconds

Do not add these cases.

- A case that checks only what an existing case checks
- A case whose pass or fail cannot be explained
- A slow case (except in performance)

### Choosing where to add

Choose the category from the table above by what the test checks.
The usual question is feature or numerical: numerical if the result can be compared with reference values independent of FrontISTR, feature otherwise.
The folder within a category follows the README of that category.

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
A test is named `test_<execution mode>_<path relative to tests>` and labelled `<path relative to tests>,<execution mode>`
(e.g. `test_serial_feature/analysis/eigen/exJ` and `feature/analysis/eigen/exJ,serial`), so that `-L` can select a category, a folder or an execution mode.

```
ctest                       # all
ctest -L '^feature/'        # one category
ctest -L analysis/eigen     # one folder
ctest -L ',serial$'         # one execution mode (serial / openmp / mpi / hybrid)
ctest --output-on-failure   # show the output of failed tests
```

The tests run by `test.sh` keep their input and results in `run_test/<test name>/<date>/`.
performance is not registered in ctest, and runs through the `benchmark` build target.
