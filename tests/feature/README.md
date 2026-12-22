[日本語版](./README.ja.md)

# feature tests

These tests run fistr1 and others, and check that the features users see behave as specified.
Restart and reproducing results under MPI are included.

## How a case passes

- A case checks that fistr1 ends normally and that its results agree with the registered reference results. How they are compared is described at the top of `tests/compare_res.pl`. When comparing with the reference results alone cannot tell whether the feature under test worked, add the checks needed, such as a check of the log (`.chk`). A case passes when it meets all the conditions.
- A case that checks that fistr1 stops with an error gives the expected exit status in `.exit`, and the message that tells the reason in `.chk`.
- A reference result is an output of FrontISTR itself, so a person confirms that it is reasonable when registering it. Write how it was confirmed (a hand calculation, a comparison with a theoretical value, ...) at the top of the control file.
- A reference result is recreated only when the reason for the change can be explained.

## Folder layout

The folder is chosen by the feature that the case checks.

| Folder | Features checked |
|:--|:--|
| `analysis/` | Features of each kind of analysis (including contact and reading inp files) |
| `lib/` | Elements and materials |
| `solver/` | Linear solvers |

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
