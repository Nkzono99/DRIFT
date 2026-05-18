# Schema Notes

DRIFT reads and writes canonical HDF5 products described in [../SPEC.md](../SPEC.md).
Draft machine-readable schema notes live in [`../schemas`](../schemas).

Initial schema targets:

- [`field_snapshot.h5`](../schemas/field_snapshot.schema.yaml)
- [`charging_lut.h5`](../schemas/charging_lut.schema.yaml)
- [`release_kernel.h5`](../schemas/release_kernel.schema.yaml)
- [`beach_charge_history.h5`](../schemas/beach_charge_history.schema.yaml)
- [`dust_output.h5`](../schemas/dust_output.schema.yaml) with groups `/particles`, `/trajectory`,
  `/surface_accumulation`, `/dust_density`, `/dust_flux`,
  `/dust_charge_flux`, `/dust_volume_flux`, and `/diagnostics`
- split SPEC products: `dust_trajectories.h5`, `dust_flux.h5`,
  `accumulation_map.h5`, and `drift_diagnostics.h5`

The schema files are draft YAML contracts. `python -m drift.cli validate --case hdf5_schema`
creates synthetic input products, including a BEACH charge-history product, plus combined
and split dust output products. It then checks required groups, datasets, attributes, and
basic shape consistency with the lightweight runtime validators in `drift.io.hdf5_schema`.
