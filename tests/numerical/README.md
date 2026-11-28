[日本語版](./README.ja.md)

# numerical tests

Run analyses and compare the accuracy and properties of the numerical solution with reference values from outside FrontISTR.
A passing test is evidence that FrontISTR solves that problem correctly.
In this, it differs from feature, which finds changes of the results.

## Accepted reference values

These are used as reference values.

- Analytical solutions (beam theory, the Hertz contact theory, ...)
- Target values of published benchmarks (NAFEMS, ...)
- Properties the solution must have (equilibrium of reactions and loads, the order of convergence under mesh refinement, patch tests, ...)

Results of other software are not used, since they give no ground for a tolerance.

## Layout

Each problem has its own folder, `<kind of analysis>/<problem>/`. Below is the problem of a cantilever with a tip load.

```
numerical/static/cantilever_tip_load/
  expected.txt         reference values and tolerances
  361.msh  361.cnt     a variant (named after its element number)
  741.msh  741.cnt
  ...
```

The kind of analysis is `static`, `eigen`, `dynamic`, `heat` and so on.
A problem is named in English after the physics (e.g. `cantilever_tip_load`), and an established benchmark takes its number (e.g. `nafems_le1`).

A different geometry, boundary condition, load or material changes the reference values, so it makes another problem.
What changes only the approximation, such as the element, the mesh size or the solver, makes a variant within the same problem.
For a series of mesh sizes, add the level to the name, as `361_h1.msh` and `361_h2.msh`.

## expected.txt

The problem folder has `expected.txt` with the values to compare. Below is a shortened `static/cantilever_tip_load/expected.txt`.

```
# Cantilever, L = 10, b = h = 1, E = 4000, tip load P = 1
#   delta = P L^3 / (3 E I) = 1.0
# Shear adds 0.8 % to the solid elements; 2 % covers it and the discretization error.
#
# variant  step  item            at      reference  tolerance
6??        1     DISPLACEMENT.3  maxabs  1.0        0.1%
3??        1     DISPLACEMENT.3  maxabs  1.0        2%
```

Each line other than comments is one comparison. The columns are the variant, step, quantity, place, reference value and tolerance.
`3??` matches the variants whose names start with 3, and `maxabs` is the largest absolute value over all nodes.
The full format is described at the top of `tests/compare_expected.pl`.

The header comment gives the conditions of the problem, the formula and source of the reference values, and why each tolerance has its size.
A tolerance without a reason can always be widened until the test passes.

A variant that does not reach the reference, such as a low-order element on a coarse mesh, is not admitted by widening the tolerance.
Refine its mesh, or place it in feature.

## Combining with reference results

If the problem folder also has reference results (res), changes of the results are detected as in feature.

## Documentation

The verification chapter of frontistr_documents explains the problems here one by one.
The background of a problem, its figures and the results of each variant are written there.
