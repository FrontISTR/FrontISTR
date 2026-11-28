[日本語版](./README.ja.md)

# feature tests

Run fistr1 and others, and check that the features behave as specified, as users see them.
Input diagnostics, restart and reproducing results under MPI are features users see as well.

## What decides the result

A case passes when fistr1 ends normally and its results agree with the registered reference results.
A reference result is an output of FrontISTR itself, so a person checks that it is reasonable when it is registered.
Write at the top of the control file what showed it to be reasonable (a hand calculation, a theoretical value,
agreement with another feature, and so on).

Recreate a reference result only when the reason for the change can be explained.
A change that cannot be explained is treated as a possible bug.

## Layout

The folders follow the layout of the FrontISTR source,
so that the cases to check after changing a source file can be found from where it is.

| Folder | Source | Features checked |
|:--|:--|:--|
| `analysis/` | `fistr1/src/analysis/` | The features of each kind of analysis |
| `lib/` | `fistr1/src/lib/` | Elements and materials |
| `solver/` | `hecmw1/src/solver/` | Linear solvers |
| `input/` | `fistr1/src/common/` | Diagnostics of input files |

A feature that works only in a build with a certain library goes to `with_<library>/`
(`with_mkl/`, `with_ml/`, `with_mumps/`, `with_refiner/`), whatever source it belongs to.
In a build without that library, the whole folder is not registered.

## Making a case

Put meshes and control files in a folder; `tests/test.sh` runs fistr1 on each mesh and compares the results with the references.

Different ways of running, such as restart, frequency response analysis that takes over the results of an eigenvalue analysis,
checks of the log and settings of the domain decomposition, are switched by placing a file with a fixed name in the case folder.
The names and effects of these files are listed at the top of `tests/test.sh`.
When another way of running is needed, add one such file to `test.sh` and list it there.
Do not write a script for a single case.

Make a case under another condition by changing only one condition from the base case.
`analysis/freq/` is an example that separates folders by the condition changed.

Create reference results with `tests/create_reference.sh`, and always check what it produced before registering it.
