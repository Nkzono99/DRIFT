# Validation Plan

The validation cases are listed in [../SPEC.md](../SPEC.md#14-検証項目).

Initial targets:

- Uniform electric field plus gravity trajectory against the analytic solution
  (`python -m drift.cli validate --case uniform_field`).
- Charging equilibrium from analytic OML-like lookup tables.
- Charge relaxation against the analytic one-step exponential update.
- Release-kernel sampling probabilities.
- Flux conservation for steady sources.
- Accumulation map conservation against the impact diagnostics.

Implemented CLI validation cases:

```bash
python -m drift.cli validate --case all
python -m drift.cli validate --case release_sampling
python -m drift.cli validate --case surface_collision
python -m drift.cli validate --case charge_relaxation
python -m drift.cli validate --case source_scaling
python -m drift.cli validate --case flux_conservation
python -m drift.cli validate --case accumulation_map
```
