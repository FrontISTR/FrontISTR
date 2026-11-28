[日本語版](./README.ja.md)

# Tests

The tests in `tests/` fall into four categories by what they check.

| Category | What it checks | How it passes |
|:--|:--|:--|
| [`unit/`](unit/README.md) | Functions and modules | The test program decides |
| [`feature/`](feature/README.md) | Features as users see them (input diagnostics, restart, reproducing results under MPI, ...) | Agrees with a registered reference result |
| [`numerical/`](numerical/README.md) | Accuracy and properties of the solution | Agrees with a reference value such as an analytical solution |
| [`performance/`](performance/README.md) | Time, memory and parallel scaling | Compared with an earlier revision (no pass or fail) |

`_archive/` is not registered.

## Principles

### Place a test by what it checks

Not by the model it uses.
A test that uses a contact example to check the convergence criterion is a test of the convergence criterion.

### numerical shows correctness

A reference result of feature is an output of FrontISTR itself, so it only shows whether the result is the same as before.
To show that a solution is correct, compare it in numerical with a value from outside FrontISTR.

### One case checks one thing

Write what a case checks at the top of its control file.
To vary a condition, change only one from the base case.

### See it fail when broken

After adding a test, break what it checks once.
A test that still passes checks nothing.

### Small and fast

The ctest tests run in CI on every change.
Keep a case to a few seconds. Large models belong to performance.

### Mechanical rules live in the scripts

File names and comparison rules are written as comments in `test.sh` and the other scripts, not in the READMEs.

## When to add a test

| Change | Add to |
|:--|:--|
| A feature or keyword is added | feature; unit for what a function alone can show |
| A bug is fixed | feature, with an input that reproduces it; see it fail before the fix |
| Accuracy is claimed | numerical |
| A change affects performance | compare with the earlier revision in performance |

Do not add:

- a case that checks only what an existing case checks
- a case whose pass or fail cannot be explained
- a slow case (except in performance)

## Running the tests

Run ctest in the build directory.

```
ctest                       # all
ctest -L '^feature/'        # one category
ctest -L analysis/eigen     # one folder
ctest -L ',serial$'         # one execution mode (serial / openmp / mpi / hybrid)
ctest --output-on-failure   # show the output of failed tests
```

A label has the form `<path relative to tests>,<execution mode>`.
The tests run by `test.sh` keep their input and results in `run_test/<test name>/<date>/`.
