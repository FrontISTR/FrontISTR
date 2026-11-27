[日本語版](./README.ja.md)

# unit tests

Call functions and modules directly, without fistr1, and check each of them alone.
Use them to check, quickly and in a narrow scope, conditions that are hard to reach from an input of fistr1
(edge values, rare branches, agreement across processes, and so on).

## What decides the result

The test program decides by itself and returns it as the exit status.
The values it compares with and their tolerances are written in the program with their reasons.

## Layout

| Folder | Target |
|:--|:--|
| `saamg/` | Each stage of the SA-AMG preconditioner |
| `directmf/` | The DIRECTmf solver |
| `api/` | The API called from C |

The `CMakeLists.txt` of each folder builds the test programs and decides when they are registered
(the libraries they need and the execution modes).

## Making a test

Link only the modules under test, and build the data without input files of fistr1.
Write what a program checks at the top of its file.
