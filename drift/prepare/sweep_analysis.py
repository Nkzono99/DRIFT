"""Cross-case scalar diagnostics using the public DRIFT output reader."""
from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np

from drift import Drift
from .state import file_fingerprint, read_json, write_json

_DIAGNOSTICS = ("total_emission_rate", "total_impact_rate", "total_escape_rate", "active_rate",
                "mean_flight_time", "mean_flight_distance", "mean_charge")


def analyze_sweep(sweep) -> dict:
    from .sweep import _write_csv

    cases, manifest, problems = sweep.plan()
    if problems or manifest != sweep.manifest or any(not case["fresh"] for case in cases):
        raise ValueError("sweep cases or shared products are missing/stale; run drift sweep prepare first")
    records, outputs = [], {}
    for case in cases:
        if case["status"] != "done":
            continue
        path = case["directory"] / "output/dust_output.h5"
        try:
            result = Drift(path)
            diagnostics = {name: math.nan for name in _DIAGNOSTICS}
            for name, value in result.diagnostics().items():
                array = np.asarray(value)
                if array.size == 1 and np.issubdtype(array.dtype, np.number):
                    diagnostics[name] = float(array.reshape(-1)[0])
            totals = result.grid_accumulation_totals()
            diagnostics.update({"grid_accumulation/" + key: value for key, value in totals.items()})
            diagnostics.update(result.flux_totals())
            count = totals.get("impact_count", 0.)
            diagnostics["mean_impact_speed"] = totals.get("impact_speed_moment", 0.) / count if count else math.nan
            diagnostics["mean_impact_charge"] = totals.get("impact_charge", 0.) / count if count else math.nan
        except (OSError, ValueError, KeyError) as exc:
            raise ValueError(f"{case['id']}: cannot analyze {path}: {exc}") from exc
        records.append({"id": case["id"], "parameters": case["parameters"], "diagnostics": diagnostics})
        outputs[str(path)] = file_fingerprint(path)
    if not records:
        raise ValueError("no finished sweep cases to analyze; run drift sweep submit, then drift sweep status")
    parameters = sorted(sweep.parameters)
    diagnostics = sorted({key for record in records for key in record["diagnostics"]})
    _write_csv(sweep.root / "summary.csv", records, parameters, diagnostics)
    figure_dir = sweep.root / "figures"
    # Remove only figures created by this command when a parameter is removed.
    previous = read_json(sweep.root / "analysis.json")
    for filename in previous.get("figures", []):
        if Path(filename).name == filename:
            (figure_dir / filename).unlink(missing_ok=True)
    figure_dir.mkdir(exist_ok=True)
    figures = []
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    groups = (("rates [s^-1]", _DIAGNOSTICS[:4]),
              ("mean flight", ("mean_flight_time", "mean_flight_distance")),
              ("mean charge [C]", ("mean_charge", "mean_impact_charge")),
              ("deposition", ("grid_accumulation/impact_count", "grid_accumulation/impact_volume", "mean_impact_speed")))
    for parameter in parameters:
        if not all(type(record["parameters"][parameter]) in {int, float} for record in records):
            continue
        x = [record["parameters"][parameter] for record in records]
        figure, axes = plt.subplots(2, 2, figsize=(11, 7), constrained_layout=True)
        for axis, (title, names) in zip(axes.flat, groups):
            for name in names:
                y = [record["diagnostics"].get(name, math.nan) for record in records]
                if any(math.isfinite(value) for value in y):
                    axis.scatter(x, y, label=name.rsplit("/", 1)[-1], s=24)
            axis.set(title=title, xlabel=parameter)
            axis.grid(alpha=0.25)
            if axis.collections:
                axis.legend(fontsize=7)
        figure.suptitle(f"{sweep.settings['name']}: {len(records)} finished cases (other parameters may vary)")
        filename = re.sub(r"[^A-Za-z0-9_-]", "_", parameter) + ".png"
        figure.savefig(figure_dir / filename, dpi=120)
        plt.close(figure)
        figures.append(filename)
    write_json(sweep.root / "analysis.json", {"sweep": manifest, "outputs": outputs, "figures": figures})
    return {"finished": len(records), "skipped": len(cases) - len(records),
            "summary": str(sweep.root / "summary.csv"), "figures": figures}
