---
name: run-on-compute-node
description: Run DRIFT tests, builds, import jobs, or heavier smoke checks on Kyoto University supercomputer compute nodes through tssrun instead of the login node. Use when a command may compile Fortran, read large HDF5 files, allocate substantial memory, or take more than a trivial amount of CPU time.
---

# Run On Compute Node

Use this skill whenever a DRIFT command should avoid the login node. This
includes `make test`, `fpm test`, `drift import-mpiemses` on production outputs,
`drift scaffold` for large field snapshots, `drift-sim`, and any check that may
read multi-GB HDF5 files.

## Policy

- Prefer Kyoto University supercomputer compute nodes for non-trivial tests and
  builds.
- Small read-only inspection commands such as `rg`, `sed`, `git diff`,
  `python -m compileall`, and targeted metadata inspection can run locally.
- If a command is expected to finish quickly but compiles Fortran or runs the
  solver, still use `tssrun`.
- If the run may exceed an interactive wait or needs many resources, create a
  batch script instead of using a long interactive allocation.

## Queue And Resource Selection

1. Prefer an explicit environment variable when it exists:
   ```bash
   echo "$DRIFT_TSSRUN_QUEUE"
   ```
2. If the queue is not known, inspect available queues:
   ```bash
   spartition
   ```
3. Use the user's project queue, not placeholder examples from manuals.
4. Start conservatively:
   - Python smoke: `--rsc p=1:t=2:c=2:m=4G`, `-t 0:10:0`
   - `fpm test` / `make test`: `--rsc p=1:t=4:c=4:m=8G`, `-t 0:30:0`
   - Large HDF5 import/prepare checks: request enough memory for the field
     arrays and surface products, often `m=32G` or more.

Resource notation follows the Kyoto University supercomputer `--rsc` rules:

- `p` is the number of MPI processes.
- `t` is the number of OpenMP threads per process.
- `c` is the number of CPU cores per process.
- `m` is memory per process.

For MPI scaling, set `p` to the intended MPI rank count. Do not emulate MPI
ranks by requesting `p=1` and then running `mpiexec -n N`; that can start N
processes inside one scheduled process allocation and gives misleading
benchmark results. It is OK to make `c` larger than `t` when extra cores are
needed for memory allocation or hyperthreading policy, but record that in the
run summary.

## Command Pattern

Run from the repository root and keep setup inside `bash -lc`:

```bash
tssrun -p "$DRIFT_TSSRUN_QUEUE" -t 0:30:0 --rsc p=1:t=4:c=4:m=8G \
  bash -lc 'cd <work>/Github/DRIFT && source env/camphor.env && make test'
```

Focused examples:

```bash
tssrun -p "$DRIFT_TSSRUN_QUEUE" -t 0:30:0 --rsc p=1:t=4:c=4:m=8G \
  bash -lc 'cd <work>/Github/DRIFT && source env/camphor.env && make test OPENMP=1'
```

```bash
tssrun -p "$DRIFT_TSSRUN_QUEUE" -t 0:10:0 --rsc p=1:t=2:c=2:m=4G \
  bash -lc 'cd <work>/Github/DRIFT && .venv/bin/python -m drift.cli validate --case all'
```

MPI runtime tests need separate care; use `$run-mpi-tests` for the full
compile-plus-launch workflow. `ENABLE_MPI_RUNTIME=1 fpm test` launches test
executables directly unless a runner is configured, so tests that call
`MPI_Init` can fail with missing PMI job metadata even when compilation passed.
Do not treat a plain `fpm test` MPI_Init/PMI failure as a solver regression
until the launch method is checked.

For short single-node Intel MPI smoke tests, request one `tssrun` process per
MPI rank and launch the executable with the site Slurm MPI launcher:

```bash
tssrun -p "$DRIFT_TSSRUN_QUEUE" -t 0:10:0 --rsc p=2:t=1:c=1:m=4G \
  -sopt srun --mpi=pmi2 bash -lc 'cd <work>/Github/DRIFT && source env/camphor.env && \
  ./build/<mpi-build-id>/test/test_mpi_spatial_migration'
```

Build the MPI-enabled test executable first, for example with
`ENABLE_MPI_RUNTIME=1 PROFILE=debug NOIPO=1 ./scripts/fpm-env.sh test --target test_mpi_spatial_migration`.
The direct `fpm test` execution may still report a PMI error after compiling;
in that case use the newest generated executable with the launcher above. See
`$run-mpi-tests` for stale executable checks and reporting rules.

For long-running commands, use an `exec_command` session with `tty=true` and
poll it instead of blocking without feedback.

## Batch Fallback

Use batch execution when the test is long, memory-heavy, or should survive the
agent session:

```bash
cat > drift-test.sbatch <<'SH'
#!/bin/bash
#SBATCH -p <your_queue>
#SBATCH -t 0:30:0
#SBATCH --rsc p=1:t=4:c=4:m=8G
#SBATCH -o drift-test.%j.out
#SBATCH -e drift-test.%j.err
set -euo pipefail
cd <work>/Github/DRIFT
source .venv/bin/activate
srun make test
SH
sbatch drift-test.sbatch
```

Do not leave temporary batch scripts in the repository unless the user asked for
them. Put ad hoc scripts under `working/` or `/tmp/` when possible.

## Reporting

- Report the exact `tssrun` or `sbatch` command used.
- Summarize queue wait, exit code, and the first actionable failure.
- For memory or time-limit failures, include the job id and suggest adjusted
  `--rsc` or `-t` values.
