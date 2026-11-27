[日本語版](./README.ja.md)

# Tests of frequency response analysis

The folders are separated by the condition each of them varies.
Add a case to the folder of the condition it checks, and keep the other conditions as in the base configuration below,
so that only the effect of the varied condition shows in the results.

| Folder | Varied condition | Cases |
|:--|:--|:--|
| `element`  | element type     | `FQ341` `FQ342` `FQ351` `FQ352` `FQ361` `FQ362` |
| `load`     | `!FLOAD`         | `FQL01` real, `FQL02` imaginary, `FQL03` complex on several groups and DOFs, `FQL04` traction on a surface group |
| `boundary` | `!BOUNDARY`, `!FACCELERATION` | `FQB01` cantilever, `FQB02` additional sliding support, `FQB03` both ends fixed, `FQB04` acceleration input at the free end, `FQB05` acceleration input at the fixed end |
| `modal`    | damping and mode range | `FQM01` mass proportional, `FQM02` mass and stiffness proportional, `FQM03` `!EIGENREAD` starting from the 2nd mode |
| `output`   | `!OUTPUT_RES`    | `FQO01` nodal strain and principal values, `FQO02` elemental values |

The base configuration is a 1.0 x 0.2 x 0.1 cantilever of 361 elements fixed at `FIX`,
loaded at `LOADP` in the z direction, 5 modes, Rayleigh damping of alpha=0 and beta=1.0E-4,
and a frequency sweep of 5 points up to 250 Hz.

Frequency response analysis superposes the modes of an eigenvalue analysis run before it.
How the eigenvalue analysis is run first and its results handed over (`<mesh>_eigen.cnt`) is described at the top of `tests/test.sh`.
The response is complex, so every item of the result file is written twice, with the label suffixed by `_real` and `_imag`.
