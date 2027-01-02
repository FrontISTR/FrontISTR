[日本語版](./README.ja.md)

# Tests

The tests of FrontISTR are evidence of its features, the correctness of its solutions and its performance, and confirm that changes to the source do not break them.
The tests registered in ctest run in CI before a change is merged.

## Categories

The tests are divided into the following directories by how they pass.

| Directory | What it checks | How it passes |
|:--|:--|:--|
| [`unit/`](unit/README.md) | Behavior of functions and modules, input diagnostics | The test program or script decides by itself |
| [`feature/`](feature/README.md) | Features as users see them (restart, reproducing results under MPI, ...) | Agreement with the registered reference results, and all the additional conditions set to check that the feature under test works |
| [`numerical/`](numerical/README.md) | Accuracy and properties of the numerical solution | Agreement with reference values, such as analytical solutions, within tolerances |
| [`performance/`](performance/README.md) | Time, memory and parallel scaling | Comparison with an earlier revision (no pass or fail) |

The ground for passing each test is written as comments in the files of the test, so that it can be checked. Some existing tests do not have their ground written; contributions that check them again and write the ground are welcome.

- unit: the reasons for the values compared with and their tolerances, in the test program or script
- feature: how the reference results were confirmed to be reasonable (a hand calculation, a comparison with a theoretical value, ...), at the top of the control file. When the log or others are also checked, also what is taken as showing that the feature under test worked
- numerical: the formula and source of the reference values and the reasons for the tolerances, at the top of `expected.txt`

The cases in `_archive/` are not run by ctest.

## Running the tests

The tests of unit, feature and numerical are run by ctest.
The cases of feature and numerical run in the following execution modes, depending on the parallelization enabled in the build.

| Execution mode | MPI processes | OpenMP threads |
|:--|:--:|:--:|
| `serial` | 1 | 1 |
| `openmp` | 1 | 2 |
| `mpi`    | 2 | 1 |
| `hybrid` | 2 | 2 |

`openmp` needs a build with OpenMP enabled, `mpi` a build with MPI enabled, and `hybrid` a build with both enabled.
In `mpi` and `hybrid`, a case with `np.txt` in its folder runs on the number of MPI processes given in `np.txt`.
The execution modes of the unit tests are set in the `CMakeLists.txt` of each folder.
Reconfigure after changing build options; CTest uses the generated test list rather than detecting libraries at run time.

Tests are named and labelled as follows, so that `-L` can select a category, a folder or an execution mode.

```
name   test_<execution mode>_<path relative to tests>    e.g. test_serial_feature/analysis/eigen/exJ
label  <path relative to tests>,<execution mode>         e.g. feature/analysis/eigen/exJ,serial
```

```
ctest                       # all
ctest -L '^feature/'        # one category
ctest -L analysis/eigen     # one folder
ctest -L ',serial$'         # one execution mode
ctest --output-on-failure   # show the output of failed tests
```

The input and results of the tests run by `test.sh` are written to `run_test/<test name>/<date>/`.
performance runs through the `benchmark` build target.

In a build with Open MPI, ctest (`ctest_env.cmake`) and `test.sh` set environment variables that shorten the start of a program and the wait of its threads.
Variables that are already set are kept. To test a real network such as Omni-Path, turn them off.

```
FRONTISTR_TEST_OPENMPI_ENV=OFF ctest
```

## Adding tests

### Changes that need a test

Add a test for these changes.

- A feature, keyword or parameter is added
- A bug is fixed. Add a case that reproduces the bug (and confirm that it fails on the revision before the fix)
- The accuracy of an element, material or method is claimed
- A change affects performance. Compare with the earlier revision in performance, and add a case only when the existing ones do not show the difference

A change that does not change behavior, such as refactoring, needs no new test; confirm that all the existing tests pass.
For how to add a test, see the README in the directory of each category.

### Conditions a test must meet

A new test should meet these conditions.

- What it checks is written as a comment at the top of its control file or program
- A case of unit, feature or numerical finishes in a few seconds

These cases must not be added.

- Duplicate cases: cases that go through the same code as an existing case and check only the same thing
- Cases that cannot check the change: cases that do not fail when the change to be checked is reverted, for example because they do not go through the code concerned, or because they pass even when a specified parameter is ignored
  - For example, specifying the relaxation factor of the SSOR preconditioner leaves the converged solution almost the same as with the default, so comparing the solution cannot detect that the specification is ignored. Check the value used by the preconditioner, not that the specification was read.
- Cases without ground: cases for which it cannot be explained why the expected result is correct

### Choosing where to add

- Choose one place to add a test, by what it checks. When it fits more than one, adding it only to the directory of its main purpose is enough.
  - For example, a case that checks a linear solver with an example of static analysis is added to `feature/solver/`, and the same case is not added to `feature/analysis/static/`.
- When an analysis feature is added, first consider whether a test can be added to numerical. When the feature has no property that can be compared in numbers, or when the change is minor, a test need not be forced into numerical. When numerical alone cannot cover the combinations of inputs, add cases with other conditions to feature.
- Choose the folder within a category by the README of that category.

### Changing existing tests

- Recreate a reference result of feature only when the reason for the change can be explained. A change that cannot be explained is treated as a bug.
- As a rule, do not change the reference values or tolerances of numerical. When changing them, write the new ground in `expected.txt`.
- When changing how a test is judged, find out which bugs that were detected before can no longer be detected. When an item that was checked is dropped, write in the MR where it is checked instead, or why it is dropped.
