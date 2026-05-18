# Schema Notes

DRIFT reads and writes canonical HDF5 products described in [../SPEC.md](../SPEC.md).
Draft machine-readable schema notes live in [`../schemas`](../schemas).

Initial schema targets:

- `field_snapshot.h5`
- `charging_lut.h5`
- `release_kernel.h5`
- `dust_output.h5` with groups `/particles`, `/trajectory`,
  `/surface_accumulation`, `/dust_density`, `/dust_flux`, and `/diagnostics`
