from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np

from .fixtures import flat_surface as _flat_surface
from .fixtures import write_synthetic_dust_output as _write_synthetic_dust_output

from drift.io.beach_history import BeachChargeHistory
from drift.io.charging_lut import ChargingLUT
from drift.io.field_snapshot import FieldSnapshot
from drift.io.hdf5_schema import (
    validate_beach_charge_history_schema,
    validate_charging_lut_schema,
    validate_dust_output_schema,
    validate_field_snapshot_schema,
    validate_release_kernels_schema,
)
from drift.io.release_kernel import DistributionSpec
from drift.io.release_kernel import ReleaseKernels


def validate_hdf5_schema() -> None:
    field = FieldSnapshot.from_arrays(
        x=[0.0, 1.0],
        y=[0.0, 1.0],
        z=[0.0, 1.0],
        phi=np.zeros((2, 2, 2), dtype=np.float64),
        electric_x=np.ones((2, 2, 2), dtype=np.float64),
        electric_y=np.zeros((2, 2, 2), dtype=np.float64),
        electric_z=np.zeros((2, 2, 2), dtype=np.float64),
        surface=_flat_surface(),
        space_charge_density=np.zeros((2, 2, 2), dtype=np.float64),
        accumulated_charge_density=np.zeros((2, 2, 2), dtype=np.float64),
        electric_x_offset=[0.5, 0.0, 0.0],
        electric_y_offset=[0.0, 0.5, 0.0],
        electric_z_offset=[0.0, 0.0, 0.5],
        periodic_axes=[1, 0, 0],
    )
    lut = ChargingLUT.from_arrays(
        psi_grid=[-1.0, 0.0, 1.0],
        j_e=np.zeros((8, 3), dtype=np.float64),
        j_i=np.zeros((8, 3), dtype=np.float64),
        tau_q=np.ones((8, 1), dtype=np.float64),
        psi_eq=np.zeros((8, 1), dtype=np.float64),
        statistical_error=np.zeros((8, 3), dtype=np.float64),
    )
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        field_path = tmp_path / "field_snapshot.h5"
        lut_path = tmp_path / "charging_lut.h5"
        release_path = tmp_path / "release_kernels.h5"
        beach_path = tmp_path / "beach_charge_history.h5"
        dust_output_path = tmp_path / "dust_output.h5"
        field.write(field_path)
        lut.write(lut_path)
        BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0],
                ],
                dtype=np.float64,
            ),
            element_connectivity=np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64),
            element_area=np.array([0.5, 0.5], dtype=np.float64),
            object_id=np.array([0, 1], dtype=np.int64),
            q_mesh=np.array([[1.0e-16, 2.0e-16], [1.5e-16, 2.5e-16]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            object_name=np.asarray([b"bed", b"target"]),
            target_flag=np.asarray([0, 1], dtype=np.int8),
            selected_snapshot_ids=np.array([0, 1], dtype=np.int64),
        ).write(beach_path)
        ReleaseKernels.from_arrays(
            face_id=[0, 1],
            source_position=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            source_normal=[[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]],
            source_area=[1.0, 1.0],
            size_bin=[0],
            j_emit=np.ones((2, 1), dtype=np.float64),
            launch_height=np.ones((2, 1), dtype=np.float64),
            radius=[1.0e-6],
            velocity=DistributionSpec(
                representation="histogram",
                values={
                    "bin_edges": np.array([0.0, 1.0, 2.0], dtype=np.float64),
                    "pdf": np.array([0.25, 0.75], dtype=np.float64),
                },
                attrs={},
            ),
            diagnostics={
                "J_emit_charging_weight": np.ones((2, 1), dtype=np.float64),
                "v0_samples": np.ones((4, 1), dtype=np.float64),
            },
        ).write(release_path)
        validate_field_snapshot_schema(field_path)
        validate_charging_lut_schema(lut_path)
        validate_beach_charge_history_schema(beach_path)
        validate_release_kernels_schema(release_path)

        _write_synthetic_dust_output(dust_output_path)
        validate_dust_output_schema(dust_output_path)
        dust_output_without_trajectory_path = tmp_path / "dust_output_without_trajectory.h5"
        _write_synthetic_dust_output(dust_output_without_trajectory_path, include_trajectory=False)
        validate_dust_output_schema(dust_output_without_trajectory_path)


__all__ = ["validate_hdf5_schema"]
