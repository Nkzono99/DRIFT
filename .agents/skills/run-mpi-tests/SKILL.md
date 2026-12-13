---
name: run-mpi-tests
description: Run DRIFT's MPI runtime tests (test_mpi_spatial_runner, test_mpi_spatial_large_runner) on KUDPC with the repo-local runner script, which compiles the fpm target and launches it under tssrun with the Slurm MPI launcher. Use after OhHelp, MPI-HDF5, particle storage or streaming record changes, or when an fpm MPI test fails with a PMI error.
---

# Run MPI Tests

`.agents/skills/run-mpi-tests/scripts/run_mpi_test.sh` runs one MPI test
target on KUDPC compute nodes. MPI executables are not run on the login node.

## Why a runner

`ENABLE_MPI_RUNTIME=1 fpm test --target ...` is not a runtime check. fpm
starts the test executable directly, and a test that calls `MPI_Init` can fail
with PMI metadata errors although it compiled. The runner separates the two
results:

1. It compiles the target with `scripts/fpm-env.sh test --target <target>`
   inside `tssrun`. A nonzero exit here is expected when fpm's direct launch
   fails in `MPI_Init`; the runner continues if an executable was produced.
2. It takes the newest `build/*/test/<target>` and skips executables that
   contain the string `DRIFT_ENABLE_MPI_RUNTIME is disabled` (left over from a
   non-MPI build).
3. It launches that executable in a fresh allocation with
   `tssrun ... -sopt srun --mpi=pmi2`.

## Usage

`DRIFT_TSSRUN_QUEUE` (a Slurm partition) is required; the script has no
default.

```bash
DRIFT_TSSRUN_QUEUE=<queue> \
  .agents/skills/run-mpi-tests/scripts/run_mpi_test.sh test_mpi_spatial_runner 2
```

Use the larger 4-rank smoke after OhHelp, MPI-HDF5, particle storage, or
streaming record changes:

```bash
DRIFT_TSSRUN_QUEUE=<queue> DRIFT_MPI_RUN_RSC=p=4:t=1:c=1:m=8G DRIFT_MPI_RUN_TIME=0:10:0 \
  .agents/skills/run-mpi-tests/scripts/run_mpi_test.sh test_mpi_spatial_large_runner 4
```

Resources and the fpm profile are set by the environment variables that
`run_mpi_test.sh --help` lists. In `DRIFT_MPI_RUN_RSC`, keep `p` equal to the
rank count (the default is `p=<ranks>:t=1:c=1:m=4G`). An earlier version of
the runner requested `p=1` and started N ranks with `mpiexec -n N`, which puts
N processes inside one scheduled process allocation.

The runner sources `env/camphor.env`; it has no switch for `env/gardenia.env`.

## Reading the result

- `Project compiled successfully` followed by `PMI2_Job_GetId returned ...`:
  the compile passed and fpm's direct launch had no MPI job metadata. The
  launcher step decides.
- `no MPI-enabled executable was produced`: only non-MPI builds of the target
  exist, or the compile failed. Fix the compile, or rebuild with
  `ENABLE_MPI_RUNTIME=1`.
- `Invalid communicator`, PMI, or another MPI bootstrap failure in the
  launcher step: a launcher failure, not a DRIFT regression, unless the same
  executable also fails under a known-good MPI launch. Report the compile
  result and the launcher result separately, and say that the runtime was not
  proven.
