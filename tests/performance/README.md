[日本語版](./README.ja.md)

# performance tests

Run analyses and measure time, memory and parallel scaling.
They do not check whether the solution is correct. They decide no pass or fail, and make large slowdowns stand out instead.
A measured value means something only when compared with another revision on the same machine.

## Running

The `benchmark` build target builds the current source and a revision to compare with in separate directories,
runs the same cases on both in turn, and compares them.
The results are saved as JSON in `build/benchmark-results/`.

```
make -C build benchmark                             # compare with the latest tag reachable from HEAD
BENCHMARK_REF=master make -C build benchmark        # choose the revision to compare with
BENCHMARK_CASE=10_contact_2tubes BENCHMARK_MODE=serial make -C build benchmark
BENCHMARK_FAIL_ON_REGRESSION=1 make -C build benchmark  # fail the target on a critical slowdown
```

The environment variables and the thresholds are listed in `benchmark.pl`.

## How to measure

- Give both revisions the same input and the same solver settings, so that nothing but the revision changes the time
- Measure the time of the solver; preparing the input and the domain decomposition are not included
- Repeat a short case and compare medians, keeping the logs of every run

## Cases

`cases.json` selects the cases to measure from `tutorial/` and overrides their solver settings.
The meaning of its entries is described in `benchmark.pl`.
Choose cases that go through the parts that affect performance (solvers, contact, nonlinear materials, and so on)
and finish in a time long enough to compare.
