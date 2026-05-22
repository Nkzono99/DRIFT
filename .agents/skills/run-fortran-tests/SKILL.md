---
name: run-fortran-tests
description: Run this repository's fpm Fortran tests, either the full auto-discovered test/test_*.f90 suite or a focused --target test, and summarize failures. Use after Fortran changes, Python/Fortran interface changes, integrator edits, or before committing solver behavior changes.
---

# Run Fortran Tests

Use this skill to validate the Fortran side of DRIFT.

## Workflow

1. Inspect available test programs when choosing a focused run:
   ```bash
   rg --files test
   ```
2. For broad validation, prefer a Kyoto University supercomputer compute node
   via `$run-on-compute-node`:
   ```bash
   tssrun -p "$DRIFT_TSSRUN_QUEUE" -t 0:30:0 --rsc p=1:t=4:c=4:m=8G \
     bash -lc 'cd <work>/Github/DRIFT && source env/camphor.env && make test OPENMP=1'
   ```
3. If the user explicitly wants a local quick check, or the environment is not
   on the supercomputer, run:
   ```bash
   fpm test
   ```
4. For a focused check, run a single fpm target, preferably through `tssrun`
   when on the supercomputer:
   ```bash
   source env/camphor.env && PROFILE=debug NOIPO=1 ./scripts/fpm-env.sh test --target test_integrator
   ```
5. For MPI runtime tests, use `$run-mpi-tests`. Plain
   `ENABLE_MPI_RUNTIME=1 fpm test --target ...` is useful for compile feedback,
   but it starts executables without MPI launcher metadata and can fail in
   `MPI_Init` with PMI errors. Confirm runtime behavior through the explicit
   `tssrun` plus MPI launcher workflow.
6. If output is long, summarize the important failure lines and rerun the
   failing target without truncation when the first error is unclear.

## Failure Triage

- Compile failure: identify the source file/module and the first compiler
  diagnostic.
- Runtime assertion failure: report the test program, label, actual value,
  expected value, and likely implementation file.
- Module export failure: inspect the relevant `test/test_*.f90` target and the
  Fortran module public lists before changing exports.
