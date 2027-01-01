[日本語版](./README.ja.md)

# unit tests

In these tests, the test program or script decides by itself whether the test passes.
Tests that call functions and modules directly, without fistr1, suit conditions that are hard to reach from an input of fistr1, such as edge values and rare branches, checked in a narrow scope.
Tests that run fistr1 to check the input diagnostics (the error messages and how it stops) suit results that cannot be compared with reference results, such as an input that must stop.

## How a test passes

- The test program or script decides and returns the result as its exit status.
- The values it compares with and their tolerances are written in the program or script with their reasons.

## Folder layout

| Folder | Target |
|:--|:--|
| `saamg/` | The SA-AMG preconditioner |
| `directmf/` | The DIRECTmf solver |
| `las/` | The matrix-vector product, the orderings for the threads, and the scaling of the matrix |
| `api/` | The API called from C |
| `result/` | Writing result files |
| `visualizer/` | Writing visualization files |
| `curing/` | Integration of the cure kinetics of curing materials |
| `plasticity/` | The stress update and the tangent matrix of Mohr-Coulomb and Drucker-Prager |
| `table/` | Interpolation of the material tables |
| `input/` | Input diagnostics of inp files |
| `cnt/` | Input diagnostics of control files and meshes |

The `CMakeLists.txt` of each folder decides how the test programs are built and when they are registered (the libraries they need and the execution modes).

## Making a test

- A test that calls functions and modules links only the modules under test, and builds the data in the program without input files of fistr1.
- A test of input diagnostics runs fistr1 on an input modified from a case of feature, and checks the exit status and the error messages in a cmake script.
- Write what a test checks at the top of its program or script.
