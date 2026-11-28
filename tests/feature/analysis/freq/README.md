[日本語版](./README.ja.md)

# Tests of frequency response analysis

The folders are separated by the condition they vary.
To add a case, change only the condition of its folder from the base configuration below.

| Folder | Varied condition | Cases |
|:--|:--|:--|
| `element`  | element type     | `FQ341` `FQ342` `FQ351` `FQ352` `FQ361` `FQ362` |
| `load`     | `!FLOAD`         | `FQL01` real, `FQL02` imaginary, `FQL03` complex on several groups and DOFs, `FQL04` traction on a surface group |
| `boundary` | `!BOUNDARY`, `!FACCELERATION` | `FQB01` cantilever, `FQB02` additional sliding support, `FQB03` both ends fixed, `FQB04` acceleration at the free end, `FQB05` acceleration at the fixed end |
| `modal`    | damping and mode range | `FQM01` mass proportional, `FQM02` mass and stiffness proportional, `FQM03` `!EIGENREAD` from the 2nd mode |
| `output`   | `!OUTPUT_RES`    | `FQO01` nodal strain and principal values, `FQO02` elemental values |

The base configuration:

- A 1.0 x 0.2 x 0.1 cantilever of 361 elements, fixed at `FIX` and loaded at `LOADP` in z
- 5 modes, Rayleigh damping of alpha=0 and beta=1.0E-4
- A sweep of 5 points up to 250 Hz

Each case runs an eigenvalue analysis first (`<mesh>_eigen.cnt`) and uses its modes.
The response is complex, so every item of the results has `_real` and `_imag`.
