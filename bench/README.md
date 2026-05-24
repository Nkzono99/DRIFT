# Benchmarks

`generate_synthetic_case.py` recreates the small speed benchmark inputs under a
chosen case directory. Defaults match the historical `working/bench_speed`
setup: `max_steps=100`, `macro_particles_per_step=10000`, `dt=0.01`, a
`32x16x8` field, and one release source at `[15.2, 3.0, 3.0]`.

```bash
.venv/bin/python bench/generate_synthetic_case.py --case-dir working/bench_speed/case --nodes 2,2,1
```

`run_speed_scaling.sh` builds a release MPI/OpenMP `drift-sim`, generates one
case per MPI/thread setting, runs them on a compute node, and writes
`summary.tsv`.

```bash
bench/run_speed_scaling.sh
```

The default matrix is:

```text
1x1 2x1 4x1 1x4 1x8 1x16 4x2 4x4 4x8 2x8
```

Override it with `DRIFT_BENCH_MATRIX`, using entries of the form
`label:mpi_ranks:openmp_threads:nx,ny,nz_process_grid`.
