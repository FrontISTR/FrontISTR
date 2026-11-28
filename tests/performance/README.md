[日本語版](./README.ja.md)

# performance tests

Measure time, memory and parallel scaling, and compare with another revision.
They do not check the solution. They give no pass or fail, and make large slowdowns stand out.

## Running

```
make -C build benchmark                                   # compare with the latest tag
BENCHMARK_REF=master make -C build benchmark              # choose the revision to compare with
BENCHMARK_CASE=10_contact_2tubes make -C build benchmark  # choose a case
BENCHMARK_FAIL_ON_REGRESSION=1 make -C build benchmark    # fail on a critical slowdown
```

The two revisions are built separately and run the same cases. The results are saved as JSON in `build/benchmark-results/`.
The environment variables, the entries of `cases.json` and the thresholds are described at the top of `benchmark.pl`.

## How to measure

- Give both revisions the same input and solver settings
- Measure the solver time (without preparing the input and the domain decomposition)
- Repeat a short case and compare medians

## Cases

`cases.json` selects the cases from `tutorial/` and overrides their solver settings.
Choose cases that go through the parts that affect performance (solvers, contact, nonlinear materials, ...).
