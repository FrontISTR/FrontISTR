[日本語版](./README.ja.md)

# numerical tests

Check the accuracy and properties of the solution against reference values from outside FrontISTR.
A passing test is evidence that FrontISTR solves that problem correctly.

## Reference values

Only these three are accepted.

- Analytical solutions (beam theory, the Hertz contact theory, ...)
- Target values of published benchmarks (NAFEMS, ...)
- Properties the solution must have (equilibrium, the order of mesh convergence, patch tests, ...)

Results of other software are not used.

## Layout

```
numerical/<kind of analysis>/<problem>/
  expected.txt                         reference values and tolerances
  <element number>.msh, .cnt           a variant
  <element number>_h<level>.msh, .cnt  a variant with another mesh size
```

Example: `numerical/static/cantilever_tip_load/361.msh`

- Kind of analysis: `static`, `eigen`, `dynamic`, `heat`, ...
- Problem name: English words for the physics (e.g. `cantilever_tip_load`); a benchmark takes its number (e.g. `nafems_le1`)

If the reference values change, make another problem (geometry, boundary conditions, loads, materials).
If only the approximation changes, make a variant of the same problem (element, mesh, solver).

## expected.txt

A shortened `static/cantilever_tip_load/expected.txt`:

```
# Cantilever, L = 10, b = h = 1, E = 4000, tip load P = 1
#   delta = P L^3 / (3 E I) = 1.0
# Shear adds 0.8 % to the solid elements; 2 % covers it and the discretization error.
#
# variant  step  item            at      reference  tolerance
6??        1     DISPLACEMENT.3  maxabs  1.0        0.1%
3??        1     DISPLACEMENT.3  maxabs  1.0        2%
```

Each line is one comparison. `3??` matches the variants whose names start with 3; `maxabs` is the largest absolute value.
The full format is at the top of `tests/compare_expected.pl`.

The header gives the formula and source of the reference values, and the reason for each tolerance.
A tolerance without a reason can always be widened until the test passes.

Do not widen a tolerance to admit a variant that does not reach the reference. Refine its mesh, or place it in feature.

## Reference results (res)

With res files as well, changes of the results are found as in feature.

## Documentation

The verification chapter of frontistr_documents explains the problems here one by one. Figures and the results of each variant go there.
