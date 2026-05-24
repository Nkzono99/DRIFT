---
name: run-mpi-tests
description: Build and run DRIFT MPI-runtime Fortran tests on Kyoto University supercomputer compute nodes using tssrun plus an MPI launcher, without mistaking fpm's direct-launch PMI failures for solver regressions.
---

# Run MPI Tests

Use this skill for Fortran tests or smoke checks that require
`DRIFT_ENABLE_MPI_RUNTIME`, multiple ranks, or `MPI_Init`.

## Policy

- Run MPI checks on a compute node through `$run-on-compute-node`; do not run
  MPI executables on the login node.
- Do not treat `ENABLE_MPI_RUNTIME=1 fpm test --target ...` as the final
  runtime check. `fpm` starts the executable directly, and tests that call
  `MPI_Init` can fail with PMI metadata errors even after successful compile.
- Separate the result into:
  - compile result from `fpm`
  - launcher/runtime result from `mpiexec` or the site-supported MPI launcher
- If launcher setup fails with PMI, invalid communicator, or bootstrap errors,
  report it as a launcher failure unless the same executable also fails under a
  known-good MPI launch.

## Preferred Runner

Use the bundled runner script for focused MPI tests. It compiles the selected
`fpm` target inside `tssrun`, finds the newest built executable, rejects stale
non-MPI binaries, and launches it with `mpiexec` inside a fresh `tssrun`
allocation.

```bash
.agents/skills/run-mpi-tests/scripts/run_mpi_test.sh test_mpi_spatial_runner 2
```

Use the larger 4-rank smoke after OhHelp, MPI-HDF5, particle storage, or
streaming record changes:

```bash
DRIFT_MPI_RUN_RSC=p=4:t=1:c=1:m=8G DRIFT_MPI_RUN_TIME=0:10:0 \
  .agents/skills/run-mpi-tests/scripts/run_mpi_test.sh test_mpi_spatial_large_runner 4
```

Tune resources with environment variables instead of editing the command:

```bash
DRIFT_TSSRUN_QUEUE=<queue> \
DRIFT_MPI_COMPILE_RSC=p=1:t=8:c=8:m=16G \
DRIFT_MPI_RUN_RSC=p=4:t=1:c=1:m=8G \
  .agents/skills/run-mpi-tests/scripts/run_mpi_test.sh test_mpi_spatial_runner 4
```

On this system, `--rsc p=...` is the MPI process count, `t` is OpenMP threads
per process, `c` is cores per process, and `m` is memory per process. For MPI
runtime checks and scaling measurements, `p` must match the requested rank
count. Avoid `p=1` with `mpiexec -n N` for performance work; it can launch N
processes inside one scheduled process allocation.

If the compile phase exits nonzero after producing an executable, the runner
continues to the explicit launcher step. This is intentional: direct `fpm`
execution can fail in `MPI_Init` because it was not started by an MPI launcher.

## Focused Test Workflow

Use this manual workflow when the runner script needs to be debugged or a custom
launcher is required.

Set the target and rank count explicitly:

```bash
target=test_mpi_spatial_runner
ranks=2
```

Compile the MPI-enabled target inside a `tssrun` allocation. The direct
execution may fail after the compile step; inspect whether the target was built.

```bash
tssrun -p "${DRIFT_TSSRUN_QUEUE:-<queue>}" -t 0:25:0 --rsc p=1:t=4:c=4:m=8G \
  bash -lc 'cd <work>/Github/DRIFT && source env/camphor.env && \
  ENABLE_MPI_RUNTIME=1 PROFILE=debug NOIPO=1 ./scripts/fpm-env.sh test --target '"$target"''
```

Find the newest executable for the target:

```bash
exe=$(
  find build -path "*/test/${target}" -type f -perm -111 -printf "%T@ %p\n" |
  sort -nr |
  awk "NR==1 {print \$2}"
)
test -n "$exe"
```

Reject a stale non-MPI executable before launching:

```bash
if strings "$exe" | rg -q "DRIFT_ENABLE_MPI_RUNTIME is disabled"; then
  echo "stale non-MPI executable: $exe" >&2
  exit 1
fi
```

Run the executable with the MPI launcher inside a fresh `tssrun` allocation:

```bash
tssrun -p "${DRIFT_TSSRUN_QUEUE:-<queue>}" -t 0:10:0 --rsc p="${ranks}":t=1:c=1:m=4G \
  -sopt srun --mpi=pmi2 bash -lc 'cd <work>/Github/DRIFT && source env/camphor.env && \
  '"$exe"''
```

## Common Outcomes

- `Project compiled successfully` followed by `PMI2_Job_GetId returned ...`:
  compile passed, but the `fpm` direct launch did not provide MPI job metadata.
  Continue with the explicit MPI launcher step.
- `DRIFT_ENABLE_MPI_RUNTIME is disabled` in the executable strings: the target
  path is from a non-MPI build. Rebuild with `ENABLE_MPI_RUNTIME=1` and choose
  the newest matching executable again.
- `Invalid communicator` or other MPI bootstrap failure under `mpiexec`: do not
  call this a DRIFT regression without a known-good launcher comparison. Record
  the exact `tssrun`/`mpiexec` command, target, ranks, executable path, and MPI
  error text.

## Reporting

- Report compile and launcher results separately.
- Include the target name, rank count, queue, resource request, and executable
  path.
- If runtime was not proven because the launcher failed, say that explicitly and
  keep the code-level validation limited to what compiled or ran.
