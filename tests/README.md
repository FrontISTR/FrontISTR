[日本語版](./README.ja.md)

# Tests

This directory holds the tests of FrontISTR.
The tests registered in ctest run in CI on every change and check that no feature or result has been broken.

## Categories

Some tests check the behavior of functions, some the features users see, some the correctness of solutions, and some measure performance.
They pass or fail in different ways, so they are placed in four categories.

| Category | What it checks | How it passes |
|:--|:--|:--|
| [`unit/`](unit/README.md) | Behavior of functions and modules | The test program decides by itself |
| [`feature/`](feature/README.md) | Features as users see them (input diagnostics, restart, reproducing results under MPI, ...) | The results agree with the registered reference results |
| [`numerical/`](numerical/README.md) | Accuracy and properties of the numerical solution | The results agree with reference values, such as analytical solutions, within tolerances |
| [`performance/`](performance/README.md) | Time, memory and parallel scaling | Compared with an earlier revision (no pass or fail) |

Each category has a README with its own rules. The cases in `_archive/` are not registered.

## Principles

### Place a test by what it checks

Choose the place by what the test checks, not by the model it uses, so that a failure tells what broke.
For example, a test that checks the convergence criterion on a contact example is placed as a test of the convergence criterion, not of contact.

### Show correctness in numerical

A reference result of feature is an output of FrontISTR itself, so feature can only tell whether a result has changed.
To show that a solution is correct, add a test to numerical that compares it with a value from outside FrontISTR.

### One case checks one thing

Write what a case checks at the top of its control file.
When making a case under another condition, change only one condition from the base case. A failure then points to a single cause.

### See it fail when broken

A test that still passes after breaking what it checks checks nothing.
After adding a test, break that part on purpose once and see the test fail.

### Keep it small and fast

Each case of unit, feature and numerical should finish in a few seconds. Large models belong to performance.

### Mechanical rules live in the scripts

Mechanical rules, such as the names of the files to place and how results are compared, are written as comments in the scripts that apply them, such as `test.sh`.
The READMEs hold only the principles that people need when making tests.

## When to add a test

Add tests according to the kind of change.

| Change | Test to add |
|:--|:--|
| A feature or keyword is added | Add it to feature, and to unit for the parts a function alone can show |
| A bug is fixed | Add an input that reproduces the bug to feature, and see it fail on the revision before the fix |
| The accuracy of an element or method is claimed | Add it to numerical |
| A change affects performance | Compare with the earlier revision in performance |

Do not add these, however.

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
