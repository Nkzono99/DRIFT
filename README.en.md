# DRIFT

> Dust Release, Impact, and Flight Tracker
>
> Lang: [日本語](README.md) | **English**

DRIFT is a forward test-particle simulator for charged dust release, flight, and
impact tracking. The specification draft lives in [SPEC.md](SPEC.md). The
simulator `drift-sim` is written in Fortran; the Python CLI `drift` prepares
inputs, manages runs, and analyses and visualises results.

## Current Scope

- **Fortran runner `drift-sim`**: reads `drift.toml`, injects dust continuously,
  advances it in time with MPI/OhHelp spatial decomposition, and writes a combined
  `dust_output.h5` plus text diagnostics. It reads `field_snapshot.h5`,
  `charging_lut.h5`, and `release_kernels.h5` directly.
- **Charging**: `equilibrium` uses the LUT equilibrium potential; the transient
  `current_balance` mode integrates the LUT currents implicitly, and `stochastic`
  adds discrete charging. With `[charging] mode = "relaxation"`, set `relaxation_time_s` in seconds to model the charging lag in flight.
  Grid outputs account for each particle’s charge when radii are sampled within a size bin.
- **Forces and collisions**: Lorentz force, gravity, polarization, image force,
  ion drag, near-surface correction, and finbound collisions along wrapped trajectories.
- **Python workflow `drift`**: declare how fields, charging, and release are
  produced in `[pipeline]`; `drift prepare` derives the required steps and
  external jobs.
  - Fields: uniform fields, or `field_snapshot.h5` imported from MPIEMSES3D output
  - Charging LUT: fixed charge, analytic Maxwell OML (`oml_maxwell`), or OML
    currents from local velocity distributions computed with vdist-solver-fortran (`vdist`)
  - Release kernels: numerical models such as Maxwell or lognormal (`model`), or BEACH (`beach`)
    The release gate reads surface charging LUT rows by surface face ID.
  - Parameter sweeps over release models (`drift sweep`), analysis and plots
    (`drift analyze`, `Drift(path)`)

## Requirements

- `gfortran`
- `make`
- `fpm`
- Python 3.11 or newer
- For vdist charging: `pip install -e ".[vdist]"`
  (vdist-solver-fortran 1.8 or newer) and the `vdsolverf-batch` executable on compute nodes

Collision queries use finbound v0.7.1, pinned by commit in `fpm.toml`, including
fixes for finite cylinders, hyperboloids, short sphere-crossing segments, and
boundary priorities.

## Quick Start

```bash
python -m pip install -e .
drift init case --level 1 --emses-dir /path/to/emses
cd case
drift prepare
drift run            # submits drift-sim via [jobs.sim]; or run drift-sim drift.toml directly
drift analyze --input output/dust_output.h5 --output analysis/
```

`--emses-dir` also accepts a runops run directory containing `input/plasma.toml` and
field diagnostics under `work/latest/`.
`drift init --level` selects the fidelity. The `drift.toml` files of different
levels differ only in a few `[pipeline]` lines.

| level | fields | charging | release | external computation |
|---|---|---|---|---|
| 0 | uniform | fixed | numerical model | none |
| 1 | MPIEMSES3D | analytic OML | numerical model | EMSES only |
| 2 | MPIEMSES3D | vdist | numerical model | EMSES + vdist |
| 3 | MPIEMSES3D | vdist | BEACH | EMSES + vdist + BEACH |

To trace dust from a localized source, select `rate_model = "gaussian_xy"` in
`release_kernel.toml` and specify its center and widths in metres. Levels 0–2
use the same source model. A [worked example](docs/usage.md#局所放出から再着地分布を求める)
compares the release and landing footprints under lunar gravity.

Levels 2 and 3 need external jobs: run `drift submit` after `drift prepare`, then
`drift build` (or `drift prepare` again) once the jobs finish. `drift status`
shows the state and the next command. Low-level steps live under
`drift tool <name>`.

Developer checks:

```bash
fpm test
python -m unittest discover -s tests
python -m drift.cli validate --case all
```

See [docs/usage.md](docs/usage.md) for the workflow (Japanese),
[docs/inputs.md](docs/inputs.md) for input parameters,
[docs/charging_models.md](docs/charging_models.md) for the charging models, and
[docs/physics.md](docs/physics.md) for the physics models.

## Running under runops

In a [runops](https://github.com/Nkzono99/runops) 2.13+ project, the DRIFT adapter
(`drift/runops_adapter.py`) is found through the `runops.adapters` entry point. One run is
one `drift-sim input/drift.toml`. Make the products with `drift prepare` in a DRIFT
workspace and refer to them by absolute path from the case's `drift.toml`. `pip install`
does not build drift-sim, so point runops at a built binary:

```toml
# runops.toml
[simulators.drift]
adapter = "drift"
package = "drift-simulator @ git+https://github.com/Nkzono99/DRIFT@v0.2.0"
resolver_mode = "local_executable"
executable = "/path/to/drift-sim"
```

With runops 2.14+, `runo init drift` writes this package, `resolver_mode = "local_executable"`
and `executable = "drift-sim"` from the simulator index
([runops-index](https://github.com/Nkzono99/runops-index)); set the executable to the path of
your drift-sim build (or leave it if drift-sim is on `PATH`). `runo submit` refuses a run whose
executable is the `drift` Python CLI (what `runo init drift` writes with runops 2.13) or whose
MPI ranks differ from the product of `[parallel] nodes`. drift-sim cannot
restart, so `runo new --continue` is not available. See
[docs/usage.md](docs/usage.md#runops-で実行する) (Japanese) for the steps and what each
adapter hook does.

## License

DRIFT is distributed under the [Apache License 2.0](LICENSE).

The required Fortran dependency [ohhelp2](https://github.com/Nkzono99/ohhelp2), fetched by `fpm`,
contains code derived from the original OhHelp, and that code is subject to OhHelp's
non-commercial-use terms. Check those terms (ohhelp2's `NOTICE.md`) when building or
distributing `drift-sim`.
