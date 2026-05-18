# Validation Plan

The validation cases are listed in [../SPEC.md](../SPEC.md#14-検証項目).

Initial targets:

- Uniform electric field plus gravity trajectory against the analytic solution
  (`python -m drift.cli validate --case uniform_field`).
- Charging equilibrium from analytic OML-like lookup tables.
- Release-kernel sampling probabilities.
- Flux conservation for steady sources.
