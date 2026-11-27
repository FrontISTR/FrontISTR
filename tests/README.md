[日本語版](./README.ja.md)

# Tests

`tests/` holds the tests that check that FrontISTR behaves as specified and solves problems correctly.
The tests fall into four categories, by what they check and by what decides whether they pass.

| Category | What it checks | What decides the result | Run by |
|:--|:--|:--|:--|
| [`unit/`](unit/README.md) | Calls functions and modules directly and checks each of them alone | The test program itself | ctest |
| [`feature/`](feature/README.md) | Runs fistr1 and others, and checks the features as users see them: input diagnostics, restart, reproducing results under MPI, and so on | Agreement with a reference result that a person checked and registered | ctest |
| [`numerical/`](numerical/README.md) | Runs analyses and checks the accuracy and properties of the numerical solution against analytical solutions, equilibrium, mesh convergence, and so on | A reference value independent of FrontISTR, and a tolerance with its reason | ctest |
| [`performance/`](performance/README.md) | Runs analyses and measures time, memory and parallel scaling | Comparison with another revision (no pass or fail) | `make benchmark` |

The cases in `_archive/` are not registered.

## Principles

### Place a test by what it checks

Not by the model it uses or the kind of analysis. Place it where a failure tells what broke.
A test that uses a contact example to check the convergence criterion is a test of the convergence criterion, not of contact.

### feature finds changes; numerical shows correctness

A reference result of feature is an output of FrontISTR itself. A person checks it when it is registered,
but from then on the test only sees whether the result is the same as before.
Passing feature tests does not show that the solution is correct.
A test that claims a correct solution belongs to numerical, and takes the value it compares with from outside FrontISTR.
The value and the tolerance are written in the test together with where they come from.

### One case checks one thing

Write what a case checks in a comment at the top of its control file.
To make a case under another condition, change only one condition from the base case,
so that a failure points to a single cause.

### A test must fail when the thing it checks is broken

A test that still passes after breaking what it checks checks nothing.
After adding a test, break that part once and see the test fail.

### Small and fast

The tests registered in ctest run in CI on every change.
A case of unit, feature or numerical finishes in a few seconds. Large models belong to performance.

### Mechanical rules live in the scripts

Rules to follow mechanically, such as the names and meaning of the files to place, how results are compared,
and when a test is registered, are written as comments in the scripts that apply them
(`test.sh`, `compare_res.pl`, `compare_expected.pl`, `CMakeLists.txt` and others), not in the READMEs,
so that a README and a script never disagree.

## Whether to add a test

Add one in these cases.

- A feature, keyword or parameter is added: add a feature test, and a unit test for what can be checked on a function alone
- A bug is fixed: add the input that reproduces the bug to feature, and see that it fails before the fix and passes after it
- The accuracy of an element, material or method is claimed: add a numerical test
- A change affects performance: compare it with the previous revision in performance; add a case only when the existing ones do not show the difference

Do not add these.

- A case that goes through the same path as an existing one and checks the same thing
- A case whose pass or fail cannot be explained
- A slow case in unit, feature or numerical

## Running the tests

Run ctest in the directory where FrontISTR was built with CMake.

```
ctest                      # all
ctest -L '^feature/'       # one category
ctest -L ',serial$'        # one execution mode (serial / openmp / mpi / hybrid)
ctest -L feature/analysis/eigen
ctest --output-on-failure  # show the output of failed tests
```

A label is `<path relative to tests>,<execution mode>`.
The build options decide which tests are registered, so rerun CMake after changing them.
The tests run by `test.sh` keep their input, log and results in `run_test/<test name>/<date>/`.
