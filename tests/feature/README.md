[日本語版](./README.ja.md)

# feature tests

Run fistr1 and others, and check the features as users see them.

## How a case passes

fistr1 ends normally and its results agree with the reference results.

A reference result is an output of FrontISTR itself. A person checks that it is reasonable when registering it.
Write how it was checked (a hand calculation, a theoretical value, ...) at the top of the control file.
Recreate a reference result only when the reason for the change can be explained.

## Layout

The folders follow the layout of the FrontISTR source, so that the cases for a changed source file are easy to find.

| Folder | Source | Contents |
|:--|:--|:--|
| `analysis/` | `fistr1/src/analysis/` | Features of each kind of analysis |
| `lib/` | `fistr1/src/lib/` | Elements and materials |
| `solver/` | `hecmw1/src/solver/` | Linear solvers |
| `input/` | `fistr1/src/common/` | Diagnostics of input files |

A feature that needs a certain library goes to `with_<library>/` (`with_mkl/` and others).
It is registered only in a build with that library.

## Making a case

Put a mesh and a control file in a folder. `tests/test.sh` runs fistr1 on each mesh and compares the results with the references.

```
analysis/interaction/contact_restart_fric/
  contact_restart_fric.msh
  contact_restart_fric.cnt
  contact_restart_fric.res.0.*          reference results (made by tests/create_reference.sh)
  contact_restart_fric_half.cnt         solves halfway and writes a restart file
  contact_restart_fric_restart.cnt      reads it and solves the rest
```

Another way of running is chosen by placing files with fixed names, like `_half.cnt` and `_restart.cnt` here.
In this example the case is also solved through a restart and compared with the same references.
The list of these files is at the top of `tests/test.sh`.
If none fits, add one to `test.sh`. Do not write a script for a single case.

To vary a condition, change only one from the base case. `analysis/freq/` is an example.
