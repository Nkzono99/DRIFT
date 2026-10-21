from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import numpy as np

from drift.charging.current_balance import (
    AUTO_PSI_POINTS,
    auto_psi_grid,
    equilibrium_from_current_density,
    equilibrium_summary,
    equilibrium_warning,
)
from drift.cli.inspect.charging_lut import inspect_charging_lut
from drift.io.charging_lut import ChargingLUT, read_equilibrium_summary


class EquilibriumStatusTests(unittest.TestCase):
    def test_status_codes_cover_all_cases(self):
        psi = np.array([-2., -1., 0., 1., 2.])
        values = np.array([
            [2., 1., 0., -1., -2.],     # exact zero -> root
            [1., 2., 3., 4., 5.],       # positive everywhere -> above grid
            [-1., 1., -1., 1., -1.],    # several sign changes
            [-3., -2., -1., -.5, -.1],  # negative everywhere -> below grid
            [0., 0., 0., 0., 0.],       # nothing reaches the node
            [2., 1., -.5, -1., -2.],    # interpolated root
        ])
        roots, status = equilibrium_from_current_density(psi, values)
        np.testing.assert_array_equal(status, [0, 1, 2, 3, 4, 0])
        np.testing.assert_allclose(roots, [0., -2., -.5, 2., 0., -1. / 3.])

    def test_no_current_psi_is_zero_clipped_to_grid(self):
        roots, status = equilibrium_from_current_density(np.array([1., 2., 3.]), np.zeros((1, 3)))
        self.assertEqual(status[0], 4)
        self.assertEqual(roots[0], 1.)

    def test_auto_grid_spans_twelve_kt_of_hottest_species(self):
        psi = auto_psi_grid([2., 10.])
        self.assertEqual(psi.size, AUTO_PSI_POINTS)
        self.assertAlmostEqual(psi[0], -120.)
        self.assertAlmostEqual(psi[-1], 120.)
        with self.assertRaises(ValueError):
            auto_psi_grid([])

    def test_summary_and_warning(self):
        summary = equilibrium_summary([0, 0, 1, 3, 4, 4])
        self.assertEqual(summary, {"root": 2, "above_grid": 1, "multiple": 0, "below_grid": 1, "no_current": 2})
        warning = equilibrium_warning(summary, label="lut", charging_mode="equilibrium")
        self.assertIn("4/6 nodes", warning)
        self.assertIn("widen psi_grid", warning)
        self.assertIn("current_balance", warning)
        transient = equilibrium_warning(summary, label="lut", charging_mode="current_balance")
        self.assertNotIn('mode = "current_balance"', transient)
        self.assertIsNone(equilibrium_warning(equilibrium_summary([0, 0]), label="lut"))

    def test_summary_attr_round_trip_and_inspect(self):
        psi = np.array([-1., 0., 1.])
        j = np.array([[1., 0., -1.], [-1., -2., -3.]])
        roots, status = equilibrium_from_current_density(psi, j)
        lut = ChargingLUT.from_arrays(psi_grid=psi, j_e=np.minimum(j, 0), j_i=np.maximum(j, 0), j_total=j,
                                      psi_eq=roots, equilibrium_status=status)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "charging_lut.h5"
            lut.write(path)
            self.assertEqual(read_equilibrium_summary(path)["below_grid"], 1)
            summary = inspect_charging_lut(input_path=str(path))
        self.assertEqual(summary["equilibrium_summary"]["root"], 1)
        self.assertIn("below_grid=1", summary["equilibrium_warning"])

    def test_dense_lut_roots_follow_interpolated_current(self):
        from drift.prepare.vdist.lut_interpolation import _LutInterpolationArrays, _lut_from_interpolated_arrays

        psi = np.array([-2., 0., 2.])
        sparse = ChargingLUT.from_arrays(psi_grid=psi, j_e=np.zeros((1, 3)), j_i=np.zeros((1, 3)),
                                         psi_eq=np.array([9.]), equilibrium_status=np.array([0]))
        total = np.array([[1., -1., -3.], [-1., -2., -3.]])
        arrays = _LutInterpolationArrays(j_e=np.minimum(total, 0), j_i=np.maximum(total, 0), j_photo=None,
                                         j_total=total, tau_q=None, psi_eq=np.array([9., 9.]),
                                         equilibrium_status=np.array([0, 0], dtype=np.int32),
                                         solver_status=None, statistical_error=None)
        dense = _lut_from_interpolated_arrays(sparse, arrays)
        np.testing.assert_allclose(dense.psi_eq, [-1., -2.])
        np.testing.assert_array_equal(dense.equilibrium_status, [0, 3])

    def test_status_rendering_shows_counts_and_warning(self):
        from drift.prepare.state_workflow import render_status

        report = {"pipeline": {"fields": "uniform", "charging": "oml_maxwell", "release": "model", "level": 1},
                  "products": [{"path": "products/charging_lut.h5", "exists": True, "freshness": "fresh",
                                "equilibrium": {"root": 3, "above_grid": 0, "multiple": 0, "below_grid": 1,
                                                "no_current": 0},
                                "equilibrium_warning": "charging_lut.h5: 1/4 nodes"}],
                  "jobs": [], "steps": [], "pending": 0, "next_command": "drift run"}
        text = render_status(report)
        self.assertIn("equilibrium: root=3, below_grid=1", text)
        self.assertIn("warning: charging_lut.h5: 1/4 nodes", text)


if __name__ == "__main__":
    unittest.main()
