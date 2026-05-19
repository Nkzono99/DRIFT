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
2. For broad validation, run:
   ```bash
   fpm test
   ```
3. For a focused check, run a single fpm target, for example:
   ```bash
   fpm test --target test_integrator
   ```
4. If output is long, summarize the important failure lines and rerun the
   failing target without truncation when the first error is unclear.

## Failure Triage

- Compile failure: identify the source file/module and the first compiler
  diagnostic.
- Runtime assertion failure: report the test program, label, actual value,
  expected value, and likely implementation file.
- Module export failure: inspect the relevant `test/test_*.f90` target and the
  Fortran module public lists before changing exports.
