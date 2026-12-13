[日本語版](./README.ja.md)

# numerical tests

These tests run analyses and compare the accuracy and properties of the numerical solution with reference values independent of FrontISTR.
Unlike feature, which detects changes of the results, a passing test here is evidence that FrontISTR solves that problem correctly.

## Reference values

These are used as reference values.

- Analytical solutions (beam theory, the Hertz contact theory, ...)
- Target values of published benchmarks (NAFEMS, ...)
- Properties the solution must have (equilibrium of reactions and loads, the order of convergence under mesh refinement, patch tests, ...)

Results of other software are not used, since they give no ground for a tolerance.

## Folder layout

- Each problem has a folder `<kind of analysis>/<problem>/`. The kind of analysis is `static`, `eigen`, `dynamic`, `heat` and so on.
- A problem is named in English after the physics (e.g. `cantilever_tip_load`). An established benchmark takes its number (e.g. `nafems_le1`).
- A different geometry, boundary condition, load or material changes the reference values, so it is another problem.
- What differs only in the element and the mesh size is a variant of the same problem. A variant mesh is named after its element number, and a series of mesh sizes adds the level, as `361_h1.msh` and `361_h2.msh`.
- A case that changes only the linear solver is not placed in numerical but in `feature/solver/`.

```
numerical/static/cantilever_tip_load/
  expected.txt         reference values and tolerances
  361.msh  361.cnt     a variant
  741.msh  741.cnt
  ...
```

## expected.txt

Each problem gives the values to compare in `expected.txt`. Below is a simplified `static/cantilever_tip_load/expected.txt`.

```
# Cantilever, L = 10, b = h = 1, E = 4000, tip load P = 1
#   delta = P L^3 / (3 E I) = 1.0
# Shear adds 0.8 % to the solid elements; 2 % covers it and the discretization error.
#
# variant  step  item            at      reference  tolerance
6??        1     DISPLACEMENT.3  maxabs  1.0        0.1%
3??        1     DISPLACEMENT.3  maxabs  1.0        2%
```

- Each line other than comments is one comparison. The columns are the variant, step, quantity, place, reference value and tolerance. `3??` matches the variants whose names start with 3, and `maxabs` is the largest absolute value over all nodes. The full format is described at the top of `tests/compare_expected.pl`.
- The header comment gives the conditions of the problem, the formula and source of the reference values, and the reason for the size of each tolerance. Without a reason, a tolerance does not tell what the test guarantees.
- A variant that does not reach the reference (a low-order element on a coarse mesh, for example) is not included by widening the tolerance. Refine its mesh, or handle it in feature.
- No reference results (res) are placed. Whether a variant passes is decided by `expected.txt` alone. Cases that detect changes of the results are placed in feature.

## Documentation

The verification chapter of frontistr_documents explains the problems here one by one.
The background of a problem, its figures and the results of each variant are written there.
