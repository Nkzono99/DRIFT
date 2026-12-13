---
name: run-mpi-tests
description: Run DRIFT's MPI runtime tests (test_mpi_spatial_runner, test_mpi_spatial_large_runner) on KUDPC with the repo-local runner script, which compiles the fpm target and launches it under tssrun with the Slurm MPI launcher. Use after OhHelp, MPI-HDF5, particle storage or streaming record changes, or when an fpm MPI test fails with a PMI error. General Slurm, host routing and compiler guidance comes from the KUDPC HPC plugin.
---

# Run MPI Tests

This skill covers DRIFT's MPI runtime test runner,
`.agents/skills/run-mpi-tests/scripts/run_mpi_test.sh`: its targets, its
environment variables, and how to read its result. Host routing, resource
syntax, Modules and Slurm behavior belong to the KUDPC HPC plugin skills
(`kudpc-hpc-safe-workflows`, `kudpc-host-role-routing`, `kudpc-slurm-jobs`,
`kudpc-env-compile`).

## Why a runner

`ENABLE_MPI_RUNTIME=1 fpm test --target ...` is not a runtime check. fpm
starts the test executable directly, and a test that calls `MPI_Init` can fail
with PMI metadata errors although it compiled. The runner therefore separates
the two results:

1. It compiles the target with `scripts/fpm-env.sh test --target <target>`
   inside `tssrun`. A nonzero exit here is expected when fpm's direct launch
   fails in `MPI_Init`; the runner continues if an executable was produced.
2. It takes the newest `build/*/test/<target>` and skips executables that
   contain the string `DRIFT_ENABLE_MPI_RUNTIME is disabled` (left over from a
   non-MPI build).
3. It launches that executable in a fresh allocation with
   `tssrun ... -sopt srun --mpi=pmi2`.

MPI executables are not run on the login node.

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

Tune resources with the environment variables listed by
`run_mpi_test.sh --help` (`DRIFT_MPI_COMPILE_RSC`, `DRIFT_MPI_COMPILE_TIME`,
`DRIFT_MPI_RUN_RSC`, `DRIFT_MPI_RUN_TIME`, `DRIFT_MPI_PROFILE`,
`DRIFT_REPO_ROOT`) instead of editing the script.

In `--rsc`, `p` is the MPI process count, `t` the OpenMP threads per process,
`c` the cores per process, and `m` the memory per process. `p` must equal the
rank count for runtime checks and scaling measurements. That is the runner's
default (`p=<ranks>:t=1:c=1:m=4G`); keep it so when overriding
`DRIFT_MPI_RUN_RSC`. Do not request `p=1` and start N ranks with
`mpiexec -n N`: that launches N processes inside one scheduled process
allocation (an earlier version of the runner did this).

The runner sources `env/camphor.env`; it has no switch for `env/gardenia.env`.

## Manual run

When the runner itself needs debugging or a different launcher is required,
run its three steps by hand; the script is the reference for the exact
commands. Use KUDPC plugin guidance for the launcher choice.

## Reading the result

- `Project compiled successfully` followed by `PMI2_Job_GetId returned ...`:
  the compile passed and fpm's direct launch had no MPI job metadata. The
  launcher step decides.
- `no MPI-enabled executable was produced`: only non-MPI builds of the target
  exist, or the compile failed. Fix the compile, or rebuild with
  `ENABLE_MPI_RUNTIME=1`.
- `Invalid communicator`, PMI, or another MPI bootstrap failure in the
  launcher step: a launcher failure, not a DRIFT regression, unless the same
  executable also fails under a known-good MPI launch. Record the exact
  `tssrun` command, target, ranks, executable path, and MPI error text.

## Reporting

- Report the compile result and the launcher result separately.
- Include the target name, rank count, queue, resource request, and
  executable path.
- If the launcher failed, say that the runtime was not proven, and limit the
  claim to what compiled or ran.
