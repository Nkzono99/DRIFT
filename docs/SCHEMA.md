# Schema Notes

DRIFT reads and writes canonical HDF5 products described in [../SPEC.md](../SPEC.md).
Draft machine-readable schema notes live in [`../schemas`](../schemas).
User-facing output descriptions are in [output_data.md](output_data.md).

Initial schema targets:

- [`field_snapshot.h5`](../schemas/field_snapshot.schema.yaml)
- [`charging_lut.h5`](../schemas/charging_lut.schema.yaml)
- [`release_kernels.h5`](../schemas/release_kernels.schema.yaml)
- [`beach_charge_history.h5`](../schemas/beach_charge_history.schema.yaml)
- [`dust_output.h5`](../schemas/dust_output.schema.yaml) with groups `/particles`, `/trajectory`,
  `/grid_accumulation`, `/dust_density`, `/dust_flux`,
  `/dust_charge_flux`, `/dust_volume_flux`, optional `/records`, and `/diagnostics`
- split SPEC products: `dust_trajectories.h5`, `dust_flux.h5`,
  `accumulation_map.h5`, and `drift_diagnostics.h5`

The schema files are draft YAML contracts. `python -m drift.cli validate --case hdf5_schema`
creates synthetic input products, including a BEACH charge-history product, plus combined
and split dust output products. It then checks required groups, datasets, attributes, and
basic shape consistency with the lightweight runtime validators in `drift.io.hdf5_schema`.
`field_snapshot.h5` requires `Ex/Ey/Ez`; optional `Bx/By/Bz` may be present together and
default to zero magnetic field when omitted.
`dust_output.h5` `/particles/status` is validated against the SPEC status vocabulary:
`active`, `escaped`, `impacted`, `stuck`, `terminated`, and `failed`.
The current stick-only Fortran runner emits `stuck` for surface attachment.
`impacted` is reserved for non-sticking impact/rebound models and external
products that need to represent an impact event separately from attachment.

Canonical validators require root metadata attributes:

- `schema`: canonical schema identifier such as `drift.field_snapshot`
- `schema_version`: draft schema version, currently `0.1.0-dev`
- `schema_status`: currently `draft`
- `product`: product filename such as `dust_flux.h5`
- `unit_system`: `SI`

Major numeric datasets also carry a `unit` attribute. Count-like output quantities are
weighted by superparticle source rate where applicable, so `*_count` products in the
steady-source output use rate units such as `1/s`.
Each `/records/record_######/step` dataset stores one flushed simulation step. Record
grid datasets mirror the final grid dataset shape; surface accumulation is represented
on the grid and can be interpolated to visualization meshes.
Combined dust output stores the dust output grid cell centers in `/grid/x`, `/grid/y`,
and `/grid/z`.
