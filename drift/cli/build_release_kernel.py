from __future__ import annotations

from typing import Any, Optional

import numpy as np

from drift.cli.run import _load_toml, _section
from drift.io.beach_history import BeachChargeHistory
from drift.io.field_snapshot import FieldSnapshot
from drift.io.release_kernel import DistributionSpec, ReleaseKernel
from drift.launch.adhesion import AdhesionModel, adhesion_diagnostics


def build_simple_release_kernel(
    *,
    field_path: str,
    config_path: str,
    output_path: str,
    beach_path: Optional[str] = None,
    charging_lut_path: Optional[str] = None,
) -> None:
    config = _load_toml(config_path)
    field = FieldSnapshot.read(field_path)
    if field.surface.nfaces == 0:
        raise ValueError("field_snapshot surface is required to build a release kernel")

    source = _section(config, "source")
    dust = _section(config, "dust")
    launch = _section(config, "launch")
    beach = _section(config, "beach_postprocess")
    adhesion = _section(config, "adhesion")

    radii = np.asarray(dust.get("size_bins", [1.0e-6]), dtype=np.float64)
    radius_edges = dust.get("radius_edges")
    radius_sampling = str(dust.get("radius_sampling", "bin_center"))
    size_bin = np.arange(radii.size, dtype=np.int64)
    face_id = np.arange(field.surface.nfaces, dtype=np.int64)
    j0 = float(source.get("J0", 1.0))
    j_emit = np.full((face_id.size, size_bin.size), j0, dtype=np.float64)
    source_weight = np.ones_like(j_emit)
    launch_height_factor = float(beach.get("launch_height_factor", launch.get("height_factor", 10.0)))
    launch_height = np.tile((launch_height_factor * radii)[None, :], (face_id.size, 1))
    speed = float(launch.get("speed", 0.0))
    charge = float(launch.get("charge", 0.0))
    diagnostics = _beach_diagnostics(beach_path, beach)
    diagnostics.update(adhesion_diagnostics(AdhesionModel.from_config(adhesion), radii, field.surface.nfaces))

    kernel = ReleaseKernel.from_arrays(
        face_id=face_id,
        size_bin=size_bin,
        j_emit=j_emit,
        source_weight=source_weight,
        launch_height=launch_height,
        radius=radii,
        radius_edges=radius_edges,
        radius_sampling=radius_sampling,
        velocity=DistributionSpec.constant(speed),
        direction=DistributionSpec(representation="surface_normal", values={}, attrs={}),
        charge=DistributionSpec.constant(charge),
        diagnostics=diagnostics,
    )
    kernel.write(output_path)


def _beach_diagnostics(beach_path: Optional[str], config: dict[str, object]) -> dict[str, np.ndarray]:
    if beach_path is None:
        return {}
    history = BeachChargeHistory.read(beach_path)
    object_id = config.get("target_object_id")
    charge = history.target_charge(object_id=None if object_id is None else int(object_id))
    return {
        "t": history.time,
        "Q_target": charge,
    }


def main(args: Any) -> int:
    build_simple_release_kernel(
        field_path=args.field,
        config_path=args.config,
        output_path=args.output,
        beach_path=args.beach,
        charging_lut_path=args.charging_lut,
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["build_simple_release_kernel", "main"]
