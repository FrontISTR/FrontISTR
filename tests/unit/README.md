[日本語版](./README.ja.md)

# unit tests

Call functions and modules directly, without fistr1, and check how each of them behaves alone.
They suit conditions that are hard to reach from an input of fistr1, such as edge values and rare branches, checked quickly in a narrow scope.

## How a test passes

The test program decides by itself and returns the result as its exit status.
The values it compares with and their tolerances are written in the program with their reasons.

## Layout

| Folder | Target |
|:--|:--|
| `saamg/` | The SA-AMG preconditioner |
| `directmf/` | The DIRECTmf solver |
| `api/` | The API called from C |

The `CMakeLists.txt` of each folder decides how the test programs are built and when they are registered (the libraries they need and the execution modes).

## Making a test

Link only the modules under test, and build the data in the program without input files of fistr1.
Write what a program checks at the top of its file.
