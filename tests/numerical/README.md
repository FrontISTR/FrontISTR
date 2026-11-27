[日本語版](./README.ja.md)

# numerical tests

Run analyses and check the accuracy and properties of the numerical solution against reference values independent of FrontISTR.
A passing test of this category is evidence that FrontISTR solves that problem correctly.

## Accepted reference values

- Analytical solutions (beam theory, the Lamé solution, the Hertz contact theory, and so on)
- Target values of published benchmarks (NAFEMS and others)
- Properties the solution must have (equilibrium of reactions and loads, the order of convergence under mesh refinement, patch tests, and so on)

Results of other software are not reference values, since they give no ground for a tolerance.

## Layout

```
numerical/<kind of analysis>/<problem>/
```

- Kind of analysis: `static`, `contact`, `eigen`, `dynamic`, `frequency`, `heat` and so on
- Problem: a set of geometry, boundary conditions and loads, with the reference values for it. Name it in English after the physics,
  as `<object>_<condition>` (e.g. `cantilever_tip_load`). An established benchmark takes its number as the name (e.g. `nafems_le1`)

What changes the reference values (geometry, boundary conditions, loads, materials) makes another problem.
What changes only the approximation, such as the element, the mesh size, the solver or the time integration,
makes a variant within the same problem.
Name the mesh of a variant after its element number (e.g. `361.msh`).
For a series of mesh sizes, use `<element number>_h<level>` (e.g. `361_h1.msh`, `361_h2.msh`).

## Expected values

Put `expected.txt` in the problem folder, giving the quantity, the place, the reference value and the tolerance to compare.
Its header comment states the problem, and the formula and source of the reference values.
The format is described at the top of `tests/compare_expected.pl`.

Give the reason for the size of each tolerance (the effects the reference neglects, the expected discretization error, and so on).
A tolerance without a reason checks nothing, since widening it always makes the test pass.

Do not widen a tolerance to admit a variant that does not reach the reference value (a low-order element on a coarse mesh, for example).
Add a variant on a finer mesh, or place it in feature.

In a folder that also has reference results (res), changes of the results are detected as in feature.
When recreating those references, see that the comparison with the expected values still passes.

## Documentation

The verification chapter of frontistr_documents explains the problems here, one by one.
The background of a problem, its figures and the table of results of the variants are written there.
