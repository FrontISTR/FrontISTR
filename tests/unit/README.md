[日本語版](./README.ja.md)

# unit tests

Call functions and modules directly and check them.
Use them for conditions that are hard to reach from an input of fistr1 (edge values, rare branches, ...), checked quickly.

## How a test passes

The test program decides and returns the result as its exit status.
The values it compares with and their tolerances are written in the program with their reasons.

## Layout

| Folder | Target |
|:--|:--|
| `saamg/` | The SA-AMG preconditioner |
| `directmf/` | The DIRECTmf solver |
| `api/` | The API called from C |

The `CMakeLists.txt` of each folder says how the programs are built and when they are registered.

## Making a test

Link only the modules under test, and build the data in the program.
Write what a program checks at the top of its file.
