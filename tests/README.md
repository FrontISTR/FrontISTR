[日本語版](./README.ja.md)

# Tests

This README describes how the tests of FrontISTR are organized and what to consider when adding one.
The tests registered in ctest run in CI on every change.

## Categories

The tests are divided into four categories by what they check and how they pass.

| Category | What it checks | How it passes |
|:--|:--|:--|
| [`unit/`](unit/README.md) | Behavior of functions and modules | The test program decides by itself |
| [`feature/`](feature/README.md) | Features as users see them (input diagnostics, restart, reproducing results under MPI, ...) | Agreement with the registered reference results |
| [`numerical/`](numerical/README.md) | Accuracy and properties of the numerical solution | Agreement with reference values, such as analytical solutions, within tolerances |
| [`performance/`](performance/README.md) | Time, memory and parallel scaling | Comparison with an earlier revision (no pass or fail) |

Each category has a README with the details. The cases in `_archive/` are not registered.

## Principles

- Choose the category and folder by what a test checks, not by the model it uses. A test that checks the convergence criterion on a contact example, for instance, is a test of the convergence criterion.
- A reference result of feature is an output of FrontISTR itself, so feature only tells whether a result has changed. A test that shows the correctness of a solution goes to numerical and compares with a value independent of FrontISTR.
- A case checks one thing, written at the top of its control file. A case under another condition changes only one condition from the base case.
- After adding a test, confirm once that it fails when the part it checks is broken.
- A case of unit, feature or numerical finishes in a few seconds. Large models belong to performance.
- Mechanical rules, such as file names and how results are compared, are written as comments in the scripts that apply them (`test.sh` and others). The READMEs hold only the criteria for judgment.

## When to add a test

| Change | Test to add |
|:--|:--|
| A feature or keyword is added | feature, and unit for the parts a function alone can show |
| A bug is fixed | An input that reproduces the bug, in feature. Confirm that it fails on the revision before the fix |
| The accuracy of an element or method is claimed | numerical |
| A change affects performance | Compare with the earlier revision in performance |

Do not add these cases.

- A case that checks only what an existing case checks
- A case whose pass or fail cannot be explained
- A slow case (except in performance)

## Running the tests

Run ctest in the directory where FrontISTR was built with CMake.
A label has the form `<path relative to tests>,<execution mode>`, so `-L` can select a category, a folder or an execution mode.

```
ctest                       # all
ctest -L '^feature/'        # one category
ctest -L analysis/eigen     # one folder
ctest -L ',serial$'         # one execution mode (serial / openmp / mpi / hybrid)
ctest --output-on-failure   # show the output of failed tests
```

The tests run by `test.sh` keep their input and results in `run_test/<test name>/<date>/`.
