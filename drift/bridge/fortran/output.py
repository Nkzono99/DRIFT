from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any

import numpy as np

from drift.io.metadata import (
    DUST_DIAGNOSTICS_UNITS,
    DUST_FLUX_UNITS,
    DUST_OUTPUT_UNITS,
    DUST_TRAJECTORY_UNITS,
    SURFACE_ACCUMULATION_UNITS,
    annotate_units,
    write_product_metadata,
)


ESCAPE_BOUNDARY_NAMES = np.asarray(
    ["x_min", "x_max", "y_min", "y_max", "z_min", "z_max", "unknown"],
    dtype=object,
)
MEAN_DIAGNOSTICS = {
    "mean_flight_time",
    "mean_flight_distance",
    "mean_charge",
    "mean_velocity",
}


def _require_h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for DRIFT HDF5 products") from exc
    return h5py


def convert_fortran_output(*, input_directory: str, output_path: str, layout: str = "split") -> None:
    source = Path(input_directory)
    output = Path(output_path)
    layout = layout.lower()
    if layout == "auto":
        layout = "split" if output.suffix == "" else "combined"
    direct_hdf5 = _direct_hdf5_output(source)
    if direct_hdf5 is not None:
        _copy_or_split_direct_hdf5(direct_hdf5, output, layout)
        return
    if layout == "split":
        output.mkdir(parents=True, exist_ok=True)
        _write_split(source, output)
    elif layout == "combined":
        output.parent.mkdir(parents=True, exist_ok=True)
        _write_combined(source, output)
    else:
        raise ValueError("layout must be 'auto', 'split', or 'combined'")


def _direct_hdf5_output(source: Path) -> Path | None:
    candidate = source / "dust_output.h5"
    return candidate if candidate.exists() else None


def _copy_or_split_direct_hdf5(source: Path, output: Path, layout: str) -> None:
    if layout == "combined":
        output.parent.mkdir(parents=True, exist_ok=True)
        if output.exists() and output.samefile(source):
            return
        shutil.copyfile(source, output)
        return
    if layout != "split":
        raise ValueError("layout must be 'auto', 'split', or 'combined'")
    _split_direct_hdf5(source, output)


def _split_direct_hdf5(source: Path, output: Path) -> None:
    h5py = _require_h5py()
    output.mkdir(parents=True, exist_ok=True)
    with h5py.File(source, "r") as src:
        with h5py.File(output / "dust_trajectories.h5", "w") as dst:
            write_product_metadata(dst, schema="drift.dust_output", product="dust_trajectories.h5")
            _copy_hdf5_item(src, dst, "particles")
            _copy_hdf5_item(src, dst, "trajectory")
            annotate_units(dst, DUST_TRAJECTORY_UNITS)
        with h5py.File(output / "dust_flux.h5", "w") as dst:
            write_product_metadata(dst, schema="drift.dust_output", product="dust_flux.h5")
            for name in ["dust_density", "dust_flux", "dust_charge_flux", "dust_volume_flux"]:
                _copy_hdf5_item(src, dst, name)
            if "records" in src:
                records = dst.create_group("records")
                _copy_hdf5_item(src["records"], records, "step")
                for name in ["dust_density", "dust_flux", "dust_charge_flux", "dust_volume_flux"]:
                    _copy_hdf5_item(src["records"], records, name)
            annotate_units(dst, DUST_OUTPUT_UNITS)
        with h5py.File(output / "accumulation_map.h5", "w") as dst:
            write_product_metadata(dst, schema="drift.dust_output", product="accumulation_map.h5")
            _copy_hdf5_item(src, dst, "surface_accumulation")
            if "records" in src and "surface_accumulation" in src["records"]:
                records = dst.create_group("records")
                _copy_hdf5_item(src["records"], records, "step")
                _copy_hdf5_item(src["records"], records, "surface_accumulation")
            annotate_units(dst, DUST_OUTPUT_UNITS)
        with h5py.File(output / "drift_diagnostics.h5", "w") as dst:
            write_product_metadata(dst, schema="drift.dust_output", product="drift_diagnostics.h5")
            _copy_hdf5_item(src, dst, "diagnostics")
            annotate_units(dst, DUST_DIAGNOSTICS_UNITS)


def _copy_hdf5_item(source: Any, dest: Any, name: str) -> None:
    if name in source:
        source.copy(name, dest)


def _write_split(source: Path, output: Path) -> None:
    h5py = _require_h5py()
    sources = _input_directories(source)
    trajectory = _read_csv_from_sources(sources, "dust_trajectories.csv")
    with h5py.File(output / "dust_trajectories.h5", "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="dust_trajectories.h5")
        _write_particles(handle.create_group("particles"), trajectory)
        _write_trajectory(handle.create_group("trajectory"), trajectory)
        annotate_units(handle, DUST_TRAJECTORY_UNITS)
    with h5py.File(output / "dust_flux.h5", "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="dust_flux.h5")
        _write_flux(handle, sources)
        annotate_units(handle, DUST_FLUX_UNITS)
    with h5py.File(output / "accumulation_map.h5", "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="accumulation_map.h5")
        _write_accumulation(handle.create_group("surface_accumulation"), sources)
        annotate_units(handle, SURFACE_ACCUMULATION_UNITS)
    with h5py.File(output / "drift_diagnostics.h5", "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="drift_diagnostics.h5")
        _write_diagnostics(handle.create_group("diagnostics"), sources)
        annotate_units(handle, DUST_DIAGNOSTICS_UNITS)


def _write_combined(source: Path, output: Path) -> None:
    h5py = _require_h5py()
    sources = _input_directories(source)
    trajectory = _read_csv_from_sources(sources, "dust_trajectories.csv")
    with h5py.File(output, "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="dust_output.h5")
        _write_particles(handle.create_group("particles"), trajectory)
        _write_trajectory(handle.create_group("trajectory"), trajectory)
        _write_flux(handle, sources)
        _write_accumulation(handle.create_group("surface_accumulation"), sources)
        _write_diagnostics(handle.create_group("diagnostics"), sources)
        annotate_units(handle, DUST_OUTPUT_UNITS)


def _input_directories(source: Path) -> list[Path]:
    if (source / "dust_trajectories.csv").exists():
        return [source]
    rank_dirs = sorted(
        path
        for path in source.glob("rank_*")
        if path.is_dir() and (path / "dust_trajectories.csv").exists()
    )
    if rank_dirs:
        return rank_dirs
    return [source]


def _read_csv(path: Path) -> np.ndarray:
    if not path.exists():
        return np.empty(0, dtype=[])
    data = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding=None)
    if data.shape == ():
        data = data.reshape(1)
    return data


def _read_csv_from_sources(sources: list[Path], filename: str) -> np.ndarray:
    arrays = [_read_csv(source / filename) for source in sources]
    arrays = [array for array in arrays if array.size > 0]
    if not arrays:
        return np.empty(0, dtype=[])
    if len(arrays) == 1:
        return arrays[0]
    return np.concatenate(arrays)


def _column(data: np.ndarray, name: str, default: float = 0.0) -> np.ndarray:
    if data.dtype.names is None or name not in data.dtype.names:
        return np.full(data.shape[0], default, dtype=np.float64)
    return np.asarray(data[name])


def _write_particles(group: Any, data: np.ndarray) -> None:
    h5py = _require_h5py()
    string_dtype = h5py.string_dtype(encoding="utf-8")
    ids = _unique_particle_ids(data)
    group.create_dataset("particle_id", data=ids)
    group.create_dataset("weight", data=_first_by_particle(data, ids, "weight"))
    group.create_dataset("size", data=_first_by_particle(data, ids, "radius"))
    group.create_dataset("mass", data=_first_by_particle(data, ids, "mass"))
    group.create_dataset("source_face", data=_first_by_particle(data, ids, "source_face").astype(np.int64))
    group.create_dataset("source_time", data=_first_by_particle(data, ids, "source_time"))
    status = [_status_name(int(_last_by_particle(data, pid, "status"))) for pid in ids]
    group.create_dataset("status", data=np.asarray(status, dtype=object), dtype=string_dtype)


def _write_trajectory(group: Any, data: np.ndarray) -> None:
    ids = _unique_particle_ids(data)
    records = [_records_for_particle(data, pid) for pid in ids]
    max_records = max((record.shape[0] for record in records), default=0)
    group.create_dataset("record_count", data=np.asarray([r.shape[0] for r in records], dtype=np.int64))
    for name in ["t", "x", "y", "z", "vx", "vy", "vz", "Q"]:
        group.create_dataset(name, data=_padded(records, name, max_records))
    group.create_dataset("psi", data=_padded(records, "psi", max_records, default=np.nan))
    group.create_dataset("cell_id", data=_padded_int(records, "cell_id", max_records, default=-1))


def _write_flux(handle: Any, sources: list[Path]) -> None:
    data = _read_csv_from_sources(sources, "dust_flux.csv")
    shape = _grid_shape(data)
    density = handle.create_group("dust_density")
    flux = handle.create_group("dust_flux")
    charge_flux = handle.create_group("dust_charge_flux")
    volume_flux = handle.create_group("dust_volume_flux")
    density.create_dataset("n_d", data=_grid_data(data, shape, "n_d"))
    density.create_dataset("rho_q", data=_grid_data(data, shape, "rho_q"))
    density.create_dataset("solid_volume_fraction", data=_grid_data(data, shape, "solid_volume_fraction"))
    flux.create_dataset("Gamma_x", data=_grid_data(data, shape, "Gamma_x"))
    flux.create_dataset("Gamma_y", data=_grid_data(data, shape, "Gamma_y"))
    flux.create_dataset("Gamma_z", data=_grid_data(data, shape, "Gamma_z"))
    charge_flux.create_dataset("Jx", data=_grid_data(data, shape, "Jx"))
    charge_flux.create_dataset("Jy", data=_grid_data(data, shape, "Jy"))
    charge_flux.create_dataset("Jz", data=_grid_data(data, shape, "Jz"))
    volume_flux.create_dataset("Vx", data=_grid_data(data, shape, "Vx"))
    volume_flux.create_dataset("Vy", data=_grid_data(data, shape, "Vy"))
    volume_flux.create_dataset("Vz", data=_grid_data(data, shape, "Vz"))


def _write_accumulation(group: Any, sources: list[Path]) -> None:
    generated = _read_csv_from_sources(sources, "generated_dust.csv")
    accumulation = _read_csv_from_sources(sources, "accumulation_map.csv")
    source_sink = _read_csv_from_sources(sources, "source_to_sink_matrix.csv")
    for name in [
        "generated_count",
        "generated_flux",
        "generated_charge",
        "generated_charge_flux",
        "generated_volume",
        "generated_volume_flux",
    ]:
        group.create_dataset(name, data=_generated_matrix(generated, name))
    for name in [
        "impact_count",
        "impact_flux",
        "impact_charge",
        "impact_charge_flux",
        "impact_volume",
        "impact_volume_flux",
        "sticking_count",
        "sticking_flux",
        "sticking_charge",
        "sticking_charge_flux",
        "sticking_volume",
        "sticking_volume_flux",
    ]:
        group.create_dataset(name, data=_accumulation_matrix(accumulation, name))
    impact_count = _accumulation_matrix(accumulation, "impact_count")
    group.create_dataset(
        "mean_impact_velocity",
        data=_accumulation_matrix(accumulation, "mean_impact_velocity", like=impact_count),
    )
    group.create_dataset(
        "mean_impact_charge",
        data=_accumulation_matrix(accumulation, "mean_impact_charge", like=impact_count),
    )
    group.create_dataset("source_to_sink_matrix", data=_source_sink_matrix(source_sink, impact_count.shape[0]))


def _write_diagnostics(group: Any, sources: list[Path]) -> None:
    h5py = _require_h5py()
    string_dtype = h5py.string_dtype(encoding="utf-8")
    values = _read_diagnostics_from_sources(sources)
    group.create_dataset("escape_boundary_name", data=ESCAPE_BOUNDARY_NAMES, dtype=string_dtype)
    for name, value in values.items():
        group.create_dataset(name, data=value)


def _unique_particle_ids(data: np.ndarray) -> np.ndarray:
    if data.size == 0:
        return np.empty(0, dtype=np.int64)
    return np.unique(np.asarray(data["particle_id"], dtype=np.int64))


def _records_for_particle(data: np.ndarray, particle_id: int) -> np.ndarray:
    records = data[np.asarray(data["particle_id"], dtype=np.int64) == int(particle_id)]
    if "step" in records.dtype.names:
        records = records[np.argsort(records["step"])]
    return records


def _first_by_particle(data: np.ndarray, ids: np.ndarray, name: str) -> np.ndarray:
    return np.asarray([_column(_records_for_particle(data, pid), name)[0] for pid in ids], dtype=np.float64)


def _last_by_particle(data: np.ndarray, particle_id: int, name: str) -> float:
    values = _column(_records_for_particle(data, particle_id), name)
    return float(values[-1]) if values.size else 0.0


def _padded(records: list[np.ndarray], name: str, max_records: int, *, default: float = np.nan) -> np.ndarray:
    out = np.full((len(records), max_records), default, dtype=np.float64)
    for index, record in enumerate(records):
        if record.dtype.names is None or name not in record.dtype.names:
            continue
        values = _column(record, name)
        out[index, : values.size] = values
    return out


def _padded_int(records: list[np.ndarray], name: str, max_records: int, *, default: int) -> np.ndarray:
    out = np.full((len(records), max_records), default, dtype=np.int64)
    for index, record in enumerate(records):
        if record.dtype.names is None or name not in record.dtype.names:
            continue
        values = np.asarray(record[name], dtype=np.int64)
        out[index, : values.size] = values
    return out


def _grid_shape(data: np.ndarray) -> tuple[int, ...]:
    if data.size == 0 or data.dtype.names is None:
        return (0, 0, 0)
    shape = (int(np.max(data["i"])), int(np.max(data["j"])), int(np.max(data["k"])))
    if "size_bin" in data.dtype.names:
        return shape + (int(np.max(data["size_bin"])) + 1,)
    return shape


def _grid_data(data: np.ndarray, shape: tuple[int, ...], name: str) -> np.ndarray:
    out = np.zeros(shape, dtype=np.float64)
    if data.size == 0 or name not in (data.dtype.names or ()):
        return out
    for row in data:
        index = (int(row["i"]) - 1, int(row["j"]) - 1, int(row["k"]) - 1)
        if "size_bin" in data.dtype.names:
            index = index + (int(row["size_bin"]),)
        out[index] += float(row[name])
    return out


def _generated_matrix(data: np.ndarray, name: str) -> np.ndarray:
    if data.size == 0 or data.dtype.names is None or name not in data.dtype.names:
        return np.zeros((0, 0), dtype=np.float64)
    nface = int(np.max(data["source_face"])) + 1
    nsize = int(np.max(data["size_bin"])) + 1
    out = np.zeros((nface, nsize), dtype=np.float64)
    for row in data:
        out[int(row["source_face"]), int(row["size_bin"])] += float(row[name])
    return out


def _accumulation_matrix(data: np.ndarray, name: str, like: np.ndarray | None = None) -> np.ndarray:
    if data.size == 0 or data.dtype.names is None or name not in data.dtype.names:
        if like is not None:
            return np.zeros_like(like, dtype=np.float64)
        return np.zeros((0, 0), dtype=np.float64)
    if "size_bin" not in data.dtype.names:
        return np.asarray(data[name], dtype=np.float64)[:, None]

    face_ids = np.asarray(data["face_id"], dtype=np.int64)
    size_bins = np.asarray(data["size_bin"], dtype=np.int64)
    nface = int(np.max(face_ids)) + 1 if face_ids.size else 0
    nsize = int(np.max(size_bins)) + 1 if size_bins.size else 0
    out = np.zeros((nface, nsize), dtype=np.float64)
    for row in data:
        face = int(row["face_id"])
        size = int(row["size_bin"])
        if face >= 0 and size >= 0:
            out[face, size] += float(row[name])
    return out


def _source_sink_matrix(data: np.ndarray, nface: int) -> np.ndarray:
    if data.size == 0 or data.dtype.names is None:
        return np.zeros((0, nface), dtype=np.float64)
    required = {"source_face", "sink_face", "count"}
    if not required.issubset(set(data.dtype.names)):
        return np.zeros((0, nface), dtype=np.float64)
    source_faces = np.asarray(data["source_face"], dtype=np.int64)
    sink_faces = np.asarray(data["sink_face"], dtype=np.int64)
    nsource = int(np.max(source_faces)) + 1 if source_faces.size else 0
    nsink = max(nface, int(np.max(sink_faces)) + 1 if sink_faces.size else 0)
    out = np.zeros((nsource, nsink), dtype=np.float64)
    for row in data:
        source = int(row["source_face"])
        sink = int(row["sink_face"])
        if source >= 0 and sink >= 0:
            out[source, sink] += float(row["count"])
    return out


def _read_diagnostics_from_sources(sources: list[Path]) -> dict[str, np.ndarray | float]:
    values: dict[str, np.ndarray | float] = {}
    mean_numerators = {key: 0.0 for key in MEAN_DIAGNOSTICS}
    mean_denominators = {key: 0.0 for key in MEAN_DIAGNOSTICS}
    for source in sources:
        rank_values = _read_diagnostics(source / "drift_diagnostics.txt")
        rank_weight = float(rank_values.get("total_emission_rate", rank_values.get("particle_count", 0.0)))
        for key, value in rank_values.items():
            if isinstance(value, np.ndarray):
                values[key] = np.asarray(values.get(key, np.zeros_like(value)), dtype=np.float64) + value
            elif key in MEAN_DIAGNOSTICS:
                if rank_weight > 0.0:
                    mean_numerators[key] += float(value) * rank_weight
                    mean_denominators[key] += rank_weight
            else:
                values[key] = float(values.get(key, 0.0)) + float(value)
    for key in MEAN_DIAGNOSTICS:
        if mean_denominators[key] > 0.0:
            values[key] = mean_numerators[key] / mean_denominators[key]
    for key in [
        "total_emission_rate",
        "total_impact_rate",
        "total_escape_rate",
        "active_rate",
        "particle_conservation_error",
        *sorted(MEAN_DIAGNOSTICS),
    ]:
        values.setdefault(key, 0.0)
    values.setdefault("escape_boundary_count", np.zeros(ESCAPE_BOUNDARY_NAMES.size, dtype=np.float64))
    values.setdefault("escape_boundary_charge", np.zeros(ESCAPE_BOUNDARY_NAMES.size, dtype=np.float64))
    return values


def _read_diagnostics(path: Path) -> dict[str, np.ndarray | float]:
    values: dict[str, np.ndarray | float] = {}
    if not path.exists():
        return values
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" not in line:
            continue
        key, raw = line.split("=", 1)
        numbers = _numbers_from_diagnostic(raw)
        if key in {"escape_boundary_count", "escape_boundary_charge"}:
            values[key] = _escape_boundary_values(numbers)
        elif numbers:
            values[key] = float(numbers[0])
    return values


def _numbers_from_diagnostic(raw: str) -> list[float]:
    numbers = []
    for token in raw.replace(",", " ").split():
        try:
            numbers.append(float(token))
        except ValueError:
            pass
    return numbers


def _escape_boundary_values(numbers: list[float]) -> np.ndarray:
    values = np.zeros(ESCAPE_BOUNDARY_NAMES.size, dtype=np.float64)
    count = min(len(numbers), ESCAPE_BOUNDARY_NAMES.size)
    if count:
        values[:count] = np.asarray(numbers[:count], dtype=np.float64)
    return values


def _status_name(status: int) -> str:
    return {0: "active", 1: "escaped", 2: "stuck"}.get(int(status), "failed")


def main(args: Any) -> int:
    convert_fortran_output(
        input_directory=args.input_directory,
        output_path=args.output,
        layout=args.layout,
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["convert_fortran_output", "main"]
