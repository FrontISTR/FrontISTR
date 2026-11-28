[日本語版](./README.ja.md)

# feature tests

These tests run fistr1 and others, and check that the features users see behave as specified.
Input diagnostics, restart and reproducing results under MPI are included.

## How a case passes

- A case passes when fistr1 ends normally and its results agree with the registered reference results. How they are compared is described at the top of `tests/compare_res.pl`.
- A reference result is an output of FrontISTR itself, so a person confirms that it is reasonable when registering it. Write how it was confirmed (a hand calculation, a comparison with a theoretical value, ...) at the top of the control file.
- A reference result is recreated only when the reason for the change can be explained.

## Folder layout

The folders correspond to the layout of the FrontISTR source, so that the cases to check after changing a source file can be found from the folders.

| Folder | Source | Features checked |
|:--|:--|:--|
| `analysis/` | `fistr1/src/analysis/` | Features of each kind of analysis |
| `lib/` | `fistr1/src/lib/` | Elements and materials |
| `solver/` | `hecmw1/src/solver/` | Linear solvers |
| `input/` | `fistr1/src/common/` | Diagnostics of input files |

Features that need a certain library are separated into `with_<library>/` (`with_mkl/` and others).
They are registered only in a build with that library.

## Making a case

- Prepare a mesh and a control file in the case folder, and `tests/test.sh` runs fistr1 on each mesh and compares the results with the references. Reference results are made by `tests/create_reference.sh`.
- To run a case in another way, such as through a restart, add files with fixed names to the case folder. The files and their effects are listed at the top of `tests/test.sh`. When another way of running is needed, add one file to that list instead of writing a script for a single case.
- A case under another condition changes only one condition from the base case. `analysis/freq/` is an example with a folder for each condition.

Below is a case that checks restart.
With `_half.cnt` and `_restart.cnt`, the case is also run through a restart after the normal run, and compared with the same references.

```
analysis/interaction/contact_restart_fric/
  contact_restart_fric.msh
  contact_restart_fric.cnt
  contact_restart_fric.res.0.*          reference results
  contact_restart_fric_half.cnt         solves halfway and writes a restart file
  contact_restart_fric_restart.cnt      reads the restart file and solves the rest
```
