[日本語版](./README.ja.md)

# feature tests

Run fistr1 and others, and check that the features users see behave as specified.
Input diagnostics, restart and reproducing results under MPI are also treated as features users see.

## How a case passes

A case passes when fistr1 ends normally and its results agree with the registered reference results.
How they are compared is described at the top of `tests/compare_res.pl`.

A reference result is an output of FrontISTR itself, so a person checks that it is reasonable when registering it.
Write how it was checked (a hand calculation, a comparison with a theoretical value, ...) at the top of the control file.
Once registered, a reference result is recreated only when the reason for the change can be explained.

## Layout

The folders follow the layout of the FrontISTR source,
so that the cases to check after changing a source file can be found from where they are.

| Folder | Source | Features checked |
|:--|:--|:--|
| `analysis/` | `fistr1/src/analysis/` | Features of each kind of analysis |
| `lib/` | `fistr1/src/lib/` | Elements and materials |
| `solver/` | `hecmw1/src/solver/` | Linear solvers |
| `input/` | `fistr1/src/common/` | Diagnostics of input files |

A feature that needs a certain library goes to `with_<library>/` (`with_mkl/` and others), apart from the source layout.
These are registered only in a build with that library.

## Making a case

Put a mesh and a control file in the case folder, and `tests/test.sh` runs fistr1 on each mesh and compares the results with the references.
Reference results are made by `tests/create_reference.sh`.

To run a case in another way, such as through a restart, place files with fixed names in the same folder.
The example below has `_half.cnt` and `_restart.cnt`. With these two, the case is also run through a restart after the normal run, and compared with the same references.

```
analysis/interaction/contact_restart_fric/
  contact_restart_fric.msh
  contact_restart_fric.cnt
  contact_restart_fric.res.0.*          reference results
  contact_restart_fric_half.cnt         solves halfway and writes a restart file
  contact_restart_fric_restart.cnt      reads the restart file and solves the rest
```

The files that can be placed and their effects are listed at the top of `tests/test.sh`.
When another way of running is needed, add one file to that list instead of writing a script for a single case.

When making a case under another condition, change only one condition from the base case.
`analysis/freq/` is an example that separates folders by the condition changed.
