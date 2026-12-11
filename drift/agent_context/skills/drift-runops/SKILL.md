---
name: drift-runops
description: Set up, run and check DRIFT (charged dust release, flight and impact; the drift-sim runner) under runops. Use when a runops project has a `drift` simulator and a case, per-run parameter, MPI layout, executable or output question comes up.
---

Use this skill when a user wants to create, run, vary or check DRIFT runs in a runops project.

## Response language

- Respond in the user's language. If the request mixes languages and includes Japanese, use Japanese.
- Keep TOML keys, commands and file paths unchanged.

## What one run is

- One `drift-sim input/drift.toml` under the job's MPI launcher; the job's working directory is
  the run directory.
- drift-sim reads `drift.toml` and up to three HDF5 products:
  `fields.field_snapshot` (always required), `source.release_kernels`, and
  `charging.charging_lut` (for charging modes that use a LUT).
- drift-sim does not make these products. `drift prepare` makes them in a DRIFT workspace
  (`drift init <dir> --level 0..3`; level 0 needs no external simulation, levels 1–3 need a
  finished MPIEMSES3D run, levels 2–3 also vdist jobs and level 3 BEACH jobs). Prepare once per
  physical setup, then point runs at the products.
- drift-sim cannot restart. runops refuses `runo new --from RUN --continue`; make a new run with
  a larger `time.max_steps` instead.

## The case

- `runo case new NAME -s drift` writes a level-0 `drift.toml` without the workflow tables. Or copy the
  workspace's `drift.toml` after `drift prepare` (prepare at level 1–3 writes
  `[fields]`, `[domain]` and `[photoemission]` values from the EMSES run into it). `[pipeline]`,
  `[jobs]` and `[sweep]` may stay: drift-sim skips them.
- Product paths: give absolute paths into the workspace (no copy per run), or put the files in
  `cases/<name>/input/` and give paths relative to `drift.toml` (runops copies them into every run).
  `runo new` stops when a product is missing or its path is longer than the 256 characters
  drift-sim can hold.
- runops rewrites `[output]` for every run: `directory` becomes `work/latest`, and a set `hdf5`
  keeps only its file name.
- The product of `[parallel] nodes` must equal the job's MPI ranks (`[job] ntasks` or
  `processes` in `case.toml`). drift-sim splits the field grid over these nodes and stops on a
  mismatch; `runo submit` refuses such a run.

## Per-run parameters

- Fine to vary per run: `time.*`, `run.random_seed`, `source.scale`,
  `source.macro_particles_per_step`, `source.start_step`, `source.end_step`, `dust.*`,
  `forces.*`, `gravity.*`, `polarization.*`, `image_force.*`, `ion_drag.*`, `near_surface.*`,
  `collision.*`, `parallel.*`, `charging.mode`, `charging.stochastic_max_mean_per_substep`, and
  the product paths.
- `drift prepare` builds the products from `[fields]`, `[charging]`, `[domain]` and
  `[photoemission]`, so `runo new` warns when a run changes them. To compare such values,
  prepare one workspace per value and set the product paths per run, together with the values
  that workspace was prepared with. At level 0 the snapshot holds a zero grid field and
  drift-sim adds `[fields] electric/magnetic` itself, so varying those two there is fine.
- drift-sim stops on a key it does not know; `runo new` warns about keys outside
  `drift_config.schema.json`.
- Release parameters (launch speed, size, charge) live in the workspace's
  `release_kernel.toml` and go into the release kernels: vary them with one workspace per value,
  or with `drift sweep` inside a workspace.

## The executable

- `pip install` of `drift-simulator` installs the Python side (this adapter, the `drift` CLI,
  analysis); it does not build drift-sim. With runops 2.14+, `runo init drift` takes the package
  and `executable = "drift-sim"` from the simulator index and writes
  `resolver_mode = "local_executable"`; runops 2.13 writes `executable = "drift"`, which resolves
  to that Python CLI: `runo submit` refuses runs made with it. Build drift-sim in a DRIFT checkout (`make build`; on
  KUDPC it loads the HDF5 and MPI modules) and register the binary, for example:

  ```toml
  [simulators.drift]
  adapter = "drift"
  package = "drift-simulator @ git+https://github.com/Nkzono99/DRIFT@v0.2.0"
  resolver_mode = "local_executable"
  executable = "/path/to/drift-sim"
  ```

  `PROFILE=release scripts/fpm-env.sh install --prefix <dir>` in the checkout puts the
  binary at `<dir>/bin/drift-sim`.

## Outputs and status

- `work/latest/dust_output.h5` holds particles, flux grids and totals (one file for all ranks).
  `drift_diagnostics.txt` is the last file drift-sim writes: in `work/latest/` for one rank, in
  `work/latest/rank_NNNNNN/` for each rank otherwise.
- `runo sync` marks a run completed when every rank wrote `drift_diagnostics.txt`, and failed
  when the job ended without them. Look at `work/` job logs for `ERROR STOP` messages from
  drift-sim's input checks.
- Analysis: `drift analyze --input work/latest/dust_output.h5 --output analysis/`, or
  `from drift import Drift; Drift("work/latest/dust_output.h5")` in Python.
- `runo tidy --purge-work` keeps the diagnostics and job logs and deletes `dust_output.h5`.

## Further reading

The DRIFT repository documents the inputs (`docs/inputs.md`), the workflow levels
(`docs/usage.md`) and the output layout (`docs/output_data.md`):
https://github.com/Nkzono99/DRIFT
