[日本語版](./README.ja.md)

# performance tests

Run analyses and measure time, memory and parallel scaling.
They do not check whether the solution is correct, and decide no pass or fail. When a large slowdown appears against another revision, they make it stand out.
A measured value means something only when compared with another revision on the same machine.

## Running

Use the `benchmark` build target. It builds the current source and the revision to compare with, runs the same cases on both, and compares them.
The results are saved as JSON in `build/benchmark-results/`.

```
make -C build benchmark                                   # compare with the latest tag
BENCHMARK_REF=master make -C build benchmark              # choose the revision to compare with
BENCHMARK_CASE=10_contact_2tubes make -C build benchmark  # choose a case
BENCHMARK_FAIL_ON_REGRESSION=1 make -C build benchmark    # fail the target on a critical slowdown
```

The environment variables, the entries of `cases.json` and the thresholds of a slowdown are described at the top of `benchmark.pl`.

## How to measure

Both revisions get the same input and the same solver settings, so that nothing but the revision changes the time.
The time of the solver is measured, without preparing the input and the domain decomposition. A short case is repeated a few times and compared by medians.

## Cases

`cases.json` selects the cases to measure from `tutorial/`, and overrides their solver settings when needed.
Choose cases that go through the parts that affect performance, such as solvers, contact and nonlinear materials.
