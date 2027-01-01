[日本語版](./README.ja.md)

# Tests of frequency response analysis

The tests of frequency response analysis are separated into folders by the condition they vary.
Every case changes only one condition from the base configuration below, and a new case should do the same.

| Folder | Varied condition | Cases |
|:--|:--|:--|
| `element`  | element type     | `FQ341` `FQ342` `FQ351` `FQ352` `FQ361` `FQ362`, and with a separate solid element `FQ641` beams (611), `FQ761` `FQ781` shells (731, 741) |
| `load`     | `!FLOAD`         | `FQL01` real, `FQL02` imaginary, `FQL03` complex on several groups and DOFs, `FQL04` traction on a surface group, `FQL05` DOFs beyond the nodal DOF, which are ignored |
| `boundary` | `!BOUNDARY`, `!FACCELERATION` | `FQB01` cantilever, `FQB02` additional sliding support, `FQB03` both ends fixed, `FQB04` acceleration at the free end, `FQB05` acceleration at the fixed end, `FQB06` the imaginary part also given to the DOFs of FQB05 |
| `modal`    | damping and mode range | `FQM01` mass proportional, `FQM02` mass and stiffness proportional, `FQM03` `!EIGENREAD` from the 2nd mode, `FQM04` modal damping added by `!MODAL_DAMPING` |
| `output`   | `!OUTPUT_RES`    | `FQO01` nodal strain and principal values, `FQO02` elemental values |
| `solver`   | `!SOLVER`        | `FQS01` a solver that does not converge for FQB04, with which the analysis must stop |

The base configuration is as follows.

- A 1.0 x 0.2 x 0.1 cantilever of 361 elements, fixed at `FIX` and loaded at `LOADP` in the z direction
- 5 modes, Rayleigh damping of alpha=0 and beta=1.0E-4
- A sweep of 5 points up to 250 Hz

Frequency response analysis superposes the modes of an eigenvalue analysis run before it.
Each case therefore has the control file of the eigenvalue analysis, `<mesh>_eigen.cnt`, which `tests/test.sh` runs first.
The response is complex, so every item of the result file is written twice, with `_real` and `_imag` added to the label.
