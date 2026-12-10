from __future__ import annotations

from dataclasses import FrozenInstanceError
import json
from pathlib import Path
import tempfile
import tomllib
import unittest

import h5py
import numpy as np
from scipy.special import erf
from scipy.optimize import brentq

from drift.charging.current_balance import equilibrium_from_current_density
from drift.charging.oml import maxwell_oml_current_density as current
from drift.charging.photoemission import ELEMENTARY_CHARGE as E, escape_probability
from drift.charging.raycast_photoemission import PhotoelectronRaycastModel
from drift.cli import build_parser, main as cli_main
from drift.io.charging_lut import ChargingLUT, EPSILON_0
from drift.io.emses_units import EmsesUnitSystem
from drift.io.field_snapshot import FieldSnapshot
from drift.io.hdf5_schema import validate_charging_lut_schema, validate_release_kernels_schema
from drift.io.release_kernel import ReleaseKernels
from drift.prepare.oml_maxwell import build_oml_maxwell_luts, _interpolate_species
from drift.prepare.oml_species import resolve_oml_species
from drift.prepare.pipeline import PipelineDeclaration
from drift.prepare.release.kernel import build_simple_release_kernel
from drift.prepare.release.kernel import _release_equilibrium_charge
from drift.surface.geometry import SurfaceMesh

ME = 9.1093837015e-31
MI = 1.67262192369e-27


def field_fixture():
    surface = SurfaceMesh.from_arrays(vertices=[[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0]],
        faces=[[0, 1, 2], [0, 2, 3]], surface_phi=[-2, -4], illumination_flag=[1, 0],
        solar_incidence_angle=[np.pi / 3, 2 * np.pi / 3])
    shape = (3, 2, 2)
    return FieldSnapshot.from_arrays(x=[0, 1, 2], y=[0, 2], z=[0, 2],
        phi=np.arange(np.prod(shape)).reshape(shape) * 0.1,
        electric_x=np.zeros(shape), electric_y=np.zeros(shape), electric_z=np.zeros(shape), surface=surface)


def manual_config(extra=""):
    return '''[fields]
field_snapshot = "field.h5"
[pipeline]
charging = "oml_maxwell"
[oml]
species_mode = "manual"
''' + extra + '''
[[oml.species]]
name = "electron"
charge = -1.602176634e-19
mass = 9.1093837015e-31
density = 1e6
temperature_ev = 2.0
[[oml.species]]
name = "ion"
charge = 1.602176634e-19
mass = 1.67262192369e-27
density = 1e6
temperature_ev = 0.1
'''


class PipelineTests(unittest.TestCase):
    def test_inference_and_explicit(self):
        declaration = PipelineDeclaration.from_config({})
        self.assertEqual((declaration.fields, declaration.charging, declaration.release), ("uniform", "fixed", "model"))
        with self.assertRaises(FrozenInstanceError):
            declaration.level = 1
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "release.h5"
            config = dict(fields={"field_snapshot": "field.h5"}, charging={"mode": "equilibrium", "charging_lut": "lut.h5"},
                          source={"release_kernels": str(path)})
            self.assertEqual(PipelineDeclaration.from_config(config).release, "model")
            path.touch()
            self.assertEqual(PipelineDeclaration.from_config(config), PipelineDeclaration("file", "file", "file"))
            config["fields"]["emses_output_directory"] = "case"
            del config["charging"]["charging_lut"]
            self.assertEqual(PipelineDeclaration.from_config(config).charging, "vdist")
            self.assertEqual(PipelineDeclaration.from_config(config).fields, "mpiemses")
        self.assertEqual(PipelineDeclaration.from_config({"charging": {"charging_lut": "x"}}).charging, "fixed")
        self.assertEqual(PipelineDeclaration.from_config({"charging": {"mode": "explicit"}}).charging, "fixed")
        self.assertEqual(PipelineDeclaration.from_config({"pipeline": {"charging": "oml_maxwell"}, "charging": {"mode": "fixed"}}).charging,
                         "oml_maxwell")

    def test_invalid_declarations(self):
        for key, value in [("fields", "bad"), ("charging", "bad"), ("release", "bad"),
                           ("level", True), ("level", 4), ("level", 1.0), ("unknown", 1)]:
            with self.subTest(key=key, value=value), self.assertRaisesRegex(ValueError, "pipeline"):
                PipelineDeclaration.from_config({"pipeline": {key: value}})
        for mode in ("equilibrium", "relaxation", "current_balance", "stochastic"):
            with self.assertRaisesRegex(ValueError, "conflicts"):
                PipelineDeclaration.from_config({"pipeline": {"charging": "fixed"}, "charging": {"mode": mode}})


class OmlPhysicsTests(unittest.TestCase):
    def test_photoelectron_escape_at_large_negative_potential(self):
        with np.errstate(over="raise"):
            actual = escape_probability(np.array([-1600., 0., 2.2]), 2.2)
        np.testing.assert_allclose(actual, [1., 1., np.exp(-1.)])

    def test_isotropic_analytic_both_signs(self):
        chi = np.array([-12., -2., -0.1, 0., 0.1, 2., 12.])
        for charge, mass in [(-E, ME), (E, MI)]:
            vt = np.sqrt(2 * E * 3.0 / mass)
            expected = charge * 2e6 * (2 * vt / np.sqrt(np.pi)) * np.where(chi > 0, np.exp(-chi), 1 - chi)
            actual = current(charge=charge, mass=mass, density=2e6, thermal_speed=vt, psi=chi * E * 3 / charge)
            np.testing.assert_allclose(actual, expected, rtol=1e-4, atol=0)

    def test_drifting_mean_speed_and_zero_drift_limit(self):
        vt = 1e5
        for mach in [0, 1e-10, 1e-5, .1, 1, 5, 50, 1000]:
            expected = 2 * vt / np.sqrt(np.pi) if mach < 1e-4 else vt * (
                np.exp(-mach**2) / np.sqrt(np.pi) + (mach + 1 / (2 * mach)) * erf(mach))
            actual = current(charge=-E, mass=ME, density=1e6, thermal_speed=vt, drift_speed=mach * vt)
            self.assertAlmostEqual(float(actual) / (-E * 1e6 * expected), 1., delta=1e-4)

    def test_delta_shift_and_accessibility(self):
        for charge in [-E, E]:
            vt = np.sqrt(2 * E * 2 / ME)
            # Capture threshold dominates accessibility when both Delta and psi repel.
            parameters = dict(charge=charge, mass=ME, density=1e6, thermal_speed=vt)
            delta, psi = np.sign(charge) * 1.5, np.sign(charge) * 2.5
            np.testing.assert_allclose(current(**parameters, delta=delta, psi=psi),
                                       current(**parameters, psi=psi + delta), rtol=1e-4, atol=0)
            # An attractive dust cannot restore particles already excluded by the background barrier.
            self.assertLess(abs(current(**parameters, delta=delta, psi=-2 * delta)),
                            abs(current(**parameters, psi=-delta)))

    def test_equilibrium_status_and_stable_root(self):
        psi = np.array([-2., -1., 0., 1., 2.])
        values = [[2, 1, 0, -1, -2], [1, 2, 3, 4, 5], [-1, 1, -1, 1, -1], [2, 1, -.5, -1, -2]]
        roots, status = equilibrium_from_current_density(psi, np.asarray(values))
        np.testing.assert_allclose(roots, [0, -2, -.5, -1 / 3])
        np.testing.assert_array_equal(status, [0, 1, 2, 0])

    def test_interpolation_delta_grid(self):
        field = field_fixture()
        mapping = tomllib.loads(manual_config())["oml"]
        row = resolve_oml_species(mapping, None, field)[0]
        potential = np.linspace(0., 1., 4201)
        psi = np.array([-3., 0., 3.])
        result = _interpolate_species(row, potential, psi)
        direct = current(charge=row.charge, mass=row.mass, density=row.density, thermal_speed=row.thermal_speed,
                         delta=potential[:, None] - row.reference_phi, psi=psi[None, :])
        np.testing.assert_allclose(result, direct, rtol=1e-4, atol=0)


class OmlProductTests(unittest.TestCase):
    def test_auto_normalized_species_groups_emission_and_overrides(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "plasma.toml"
            path.write_text('''[meta.unit_conversion]
dx=0.5
to_c=1000.0
[species_groups.ambient]
wp=0.1
path=0.02
peth=0.03
vdri=0.04
[[species]]
label="electron"
group_id="ambient"
qm=-1.0
[[species]]
label="ion"
group_id="ambient"
qm=0.001
[[species]]
label="photoelectron"
qm=-1.0
path=0.01
peth=0.01
nflag_emit=2
curf=0.001
''')
            field = field_fixture()
            rows = resolve_oml_species({}, path, field)
            units = EmsesUnitSystem.from_toml_file(path)
            self.assertEqual(len(rows), 3)
            selected = resolve_oml_species({"species": [{"species_index": 2, "enabled": False}]}, path, field)
            self.assertEqual([row.name for row in selected], ["electron", "ion"])
            with self.assertRaisesRegex(ValueError, "unknown EMSES species_index"):
                resolve_oml_species({"species": [{"species_index": 9, "enabled": False}]}, path, field)
            self.assertFalse(path.with_suffix(".inp").exists())
            self.assertEqual(rows[0].charge, -E)
            self.assertAlmostEqual(rows[1].mass / rows[0].mass, 1000.)
            self.assertAlmostEqual(rows[0].density / (EPSILON_0 * rows[0].mass * (.1 / units.time)**2 / E**2), 1.)
            self.assertAlmostEqual(rows[0].thermal_speed / units.velocity, np.sqrt(2 * (.02**2 + 2 * .03**2) / 3))
            self.assertAlmostEqual(rows[0].drift_speed / units.velocity, .04)
            photo = rows[2]
            self.assertAlmostEqual(photo.density / (.001 * units.current_density * np.sqrt(np.pi) / (E * photo.thermal_speed)), 1.)
            self.assertEqual(photo.reference_phi, -3.)
            self.assertEqual(rows[0].reference_phi, float(field.phi[:, :, -1].mean()))
            overridden = resolve_oml_species({"reference": "z_lower", "species": [
                {"name": "ion", "enabled": False}, {"name": "renamed", "species_index": 0, "density": 2.,
                "temperature_ev": 4., "reference": 1.5}]}, path, field)
            self.assertEqual(len(overridden), 2)
            self.assertEqual(overridden[0].name, "renamed")
            self.assertAlmostEqual(overridden[0].temperature_ev, 4.)
            self.assertEqual(overridden[0].reference_phi, 1.5)
            self.assertEqual(overridden[0].density, 2.)
            photo_override = resolve_oml_species({"species": [dict(name="photoelectron",
                thermal_speed=2 * photo.thermal_speed)]}, path, field)[2]
            self.assertAlmostEqual(photo_override.density / photo.density, .5)

    def test_auto_physical_metadata_and_groups(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "plasma.toml"
            path.write_text('''[meta.physical]
density_m3=1e6
[meta.physical.species_groups.e]
mass_ratio=1.0
qm_sign=-1
temperature_eV=2.0
drift_velocity_m_s=[3.0,4.0,0.0]
[[meta.physical.species]]
group_id="e"
[[species]]
label="electron"
''')
            species = resolve_oml_species({}, path, field_fixture())[0]
            self.assertEqual(species.mass, ME)
            self.assertEqual(species.density, 1e6)
            self.assertEqual(species.drift_speed, 5.)
            self.assertAlmostEqual(species.temperature_ev, 2.)

    def test_build_order_schema_provenance_and_cli(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            field = field_fixture()
            field.write(root / "field.h5")
            config = root / "drift.toml"
            config.write_text(manual_config())
            paths = build_oml_maxwell_luts(config)
            self.assertEqual([p.name for p in paths], ["charging_lut.h5", "surface_charging_lut.h5"])
            rows = resolve_oml_species(tomllib.loads(config.read_text())["oml"], None, field)
            for target, path in zip(["grid", "surface"], paths):
                validate_charging_lut_schema(path)
                lut = ChargingLUT.read(path)
                self.assertIsNone(lut.tau_q)
                self.assertEqual(len(lut.psi_grid), 257)
                self.assertEqual(lut.psi_grid[0], -24.)
                potential = field.phi.ravel(order="F") if target == "grid" else field.phi_at_many(field.surface.face_center)
                expected = _interpolate_species(rows[0], potential, lut.psi_grid)
                np.testing.assert_allclose(lut.electron_current_density, expected)
                with h5py.File(path) as handle:
                    self.assertEqual(handle.attrs["model"], "oml_maxwell")
                    self.assertEqual(json.loads(handle.attrs["species_json"])[0]["reference_phi"], rows[0].reference_phi)
            args = build_parser().parse_args(["build-oml-charging-lut", "--config", str(config), "--targets", "surface"])
            self.assertEqual(args.targets, "surface")
            self.assertEqual(cli_main(["build-oml-charging-lut", "--config", str(config), "--targets", "surface"]), 0)

    def test_equilibrium_matches_independent_analytic_root(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            field_fixture().write(root / "field.h5")
            config = root / "drift.toml"
            config.write_text(manual_config('psi_grid = [' + ','.join(map(str, np.linspace(-8, 2, 1001))) + ']\n')
                              .replace('temperature_ev = 0.1', 'temperature_ev = 2.0')
                              .replace('[[oml.species]]', '[[oml.species]]\nreference=0.0'))
            path = build_oml_maxwell_luts(config, targets="grid")[0]
            lut = ChargingLUT.read(path)
            def analytic(psi):
                return -np.sqrt(1 / ME) * np.exp(psi / 2.) + np.sqrt(1 / MI) * (1 - psi / 2.)
            expected = brentq(analytic, -8, 0)
            # Node zero has Delta=0; other nodes retain their accessibility constraint.
            self.assertAlmostEqual(lut.psi_eq[0], expected, delta=1e-4)
            self.assertEqual(lut.equilibrium_status[0], 0)

    def test_dust_photoemission_uniform_none_and_raycast(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            field_fixture().write(root / "field.h5")
            config = root / "drift.toml"
            for mode in ["none", "uniform", "raycast"]:
                config.write_text(manual_config(f'dust_photoemission="{mode}"\n') + '''
[photoemission]
current_density=1e-5
ray_zenith_angle_deg=0.0
ray_azimuth_angle_deg=0.0
''')
                path = build_oml_maxwell_luts(config, targets="surface")[0]
                lut = ChargingLUT.read(path)
                expected = np.zeros_like(lut.psi_grid) if mode == "none" else 1e-5 * escape_probability(lut.psi_grid, 2.)
                np.testing.assert_allclose(lut.photoelectron_current_density, np.tile(expected, (2, 1)))

    def test_bad_psi_and_disabled_species(self):
        with self.assertRaisesRegex(ValueError, "at least one"):
            resolve_oml_species({"species_mode": "manual", "species": [{"name": "off", "enabled": False}]}, None, field_fixture())
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            field_fixture().write(root / "field.h5")
            config = root / "drift.toml"
            config.write_text(manual_config('psi_grid=[1,0]\n'))
            with self.assertRaisesRegex(ValueError, "strictly increasing"):
                build_oml_maxwell_luts(config)

    def test_default_photoemission_requires_known_sun_direction(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            field_fixture().write(root / "field.h5")
            (root / "plasma.toml").write_text('[[species]]\nqm=-1.0\n')
            config = root / "drift.toml"
            text = manual_config().replace('field_snapshot = "field.h5"',
                                           'field_snapshot = "field.h5"\nplasma_toml="plasma.toml"')
            config.write_text(text + '\n[photoemission]\ncurrent_density=1e-5\n')
            path = build_oml_maxwell_luts(config, targets="surface")[0]
            np.testing.assert_array_equal(ChargingLUT.read(path).photoelectron_current_density, 0.)
            with h5py.File(path) as handle:
                self.assertEqual(handle.attrs["dust_photoemission"], "none")
            config.write_text(text.replace('[oml]', '[oml]\ndust_photoemission="raycast"')
                              + '\n[photoemission]\ncurrent_density=1e-5\n')
            with self.assertRaisesRegex(ValueError, "sun direction"):
                build_oml_maxwell_luts(config, targets="surface")

    def test_incomplete_auto_species_can_be_disabled_or_overridden(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "plasma.toml"
            path.write_text('[[species]]\nlabel="custom"\n[[species]]\nlabel="unused"\n')
            rows = resolve_oml_species({"species": [dict(name="unused", enabled=False),
                dict(name="custom", charge=-E, mass=ME, density=1e6, temperature_ev=2.)]}, path, field_fixture())
            self.assertEqual(len(rows), 1)
            self.assertAlmostEqual(rows[0].temperature_ev, 2.)


class RaycastBatchTests(unittest.TestCase):
    def test_scalar_matches_batch_with_shadow_and_ignore(self):
        ground = field_fixture().surface
        wall = np.array([[1, -1, 0], [1, 3, 0], [1, 3, 3], [1, -1, 3]])
        for copies in [1, 16]:
            surface = SurfaceMesh.from_arrays(vertices=np.vstack([ground.vertices, wall]),
                faces=np.tile(np.vstack([ground.faces, [[4, 5, 6], [4, 6, 7]]]), (copies, 1)))
            model = PhotoelectronRaycastModel(1., np.array([1., .1, .3]))
            points = np.array([[0, 1, .5], [1.5, 1, .5], [0, 0, 4], [-1, 1, 1], [4, 4, 4.]])
            expected = [model.is_illuminated(point, surface) for point in points]
            self.assertIn(False, expected)
            self.assertIn(True, expected)
            np.testing.assert_array_equal(model.is_illuminated_many(points, surface), expected)
            ignored = np.arange(surface.nfaces)
            expected = [model.is_illuminated(point, surface, ignore_face=int(face))
                        for point, face in zip(surface.face_center, ignored)]
            np.testing.assert_array_equal(model.is_illuminated_many(surface.face_center, surface, ignore_faces=ignored), expected)
            self.assertEqual(model.is_illuminated_many(np.empty((0, 3)), surface).size, 0)


class ReleaseExtensionTests(unittest.TestCase):
    def _build(self, root, *, charge_model='surface_equilibrium', rate_model="uniform", source_options="", lut=True):
        field = field_fixture()
        field.write(root / "field.h5")
        ChargingLUT.from_arrays(psi_grid=[-5, 0, 5], j_e=[[-1, -2, -3]] * 2,
                               j_i=[[1, 1, 1]] * 2, psi_eq=[-2, 3]).write(root / "lut.h5")
        config = root / "release.toml"
        config.write_text(f'''[dust]
size_bins=[1e-6,3e-6]
radius_edges=[0.5e-6,2e-6,4e-6]
radius_sampling="log_uniform"
[source]
flux=7.0
rate_model="{rate_model}"
{source_options}
[source_geometry]
method="area_stratified"
[launch]
charge_model="{charge_model}"
charge=2e-16
use_beach_q_crit_charge=true
charge_distribution="normal"
charge_mean=4e-16
charge_std=0.0
''')
        build_simple_release_kernel(field_path=str(root / "field.h5"), config_path=str(config),
            output_path=str(root / "release.h5"), charging_lut_path=str(root / "lut.h5") if lut else None)
        validate_release_kernels_schema(root / "release.h5")
        return ReleaseKernels.read(root / "release.h5")

    def test_surface_charge_roundtrip_and_sampled_radius(self):
        with tempfile.TemporaryDirectory() as directory:
            kernel = self._build(Path(directory))
            np.testing.assert_allclose(kernel.representative_surface_potential, [[-2, -2], [3, 3]])
            np.testing.assert_allclose(kernel.representative_charge / (4 * np.pi * EPSILON_0 * kernel.radius[None, :]),
                                       kernel.representative_surface_potential)
            batch = kernel.sample_launches(n_particles=50, rng=np.random.default_rng(123), dust_density=3000.)
            expected = np.where(batch.source_face == 0, -2., 3.)
            np.testing.assert_allclose(batch.charge / (4 * np.pi * EPSILON_0 * batch.radius), expected)
            self.assertTrue(np.any(~np.isin(batch.radius, kernel.radius)))

    def test_requires_surface_lut(self):
        with tempfile.TemporaryDirectory() as directory, self.assertRaisesRegex(ValueError, "requires --charging-lut"):
            self._build(Path(directory), lut=False)

    def test_grid_lut_is_rejected_and_optional_dataset_validated(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self._build(root)
            with h5py.File(root / "lut.h5", "a") as handle:
                handle.attrs["target_kind"] = "grid"
            with self.assertRaisesRegex(ValueError, "not a grid LUT"):
                _release_equilibrium_charge(field_fixture(), str(root / "lut.h5"), np.array([0, 1]),
                                            np.array([1e-6]), np.array([0]), require_surface=True)
            with h5py.File(root / "release.h5", "a") as handle:
                del handle["representatives/charge/surface_potential"]
                handle.create_dataset("representatives/charge/surface_potential", data=np.zeros((3, 2)))
            with self.assertRaisesRegex(ValueError, "surface_potential"):
                validate_release_kernels_schema(root / "release.h5")

    def test_fixed_distribution_and_legacy_value(self):
        with tempfile.TemporaryDirectory() as directory:
            for model, expected in [("fixed", 2e-16), ("distribution", 4e-16)]:
                kernel = self._build(Path(directory), charge_model=model)
                self.assertIsNone(kernel.representative_surface_potential)
                np.testing.assert_allclose(kernel.representative_charge / expected, 1.)

    def test_rate_models_preserve_flux_semantics(self):
        with tempfile.TemporaryDirectory() as directory:
            for model, factors in [("uniform", [1, 1]), ("cos_incidence", [.5, 0]), ("illuminated", [1, 0])]:
                kernel = self._build(Path(directory), rate_model=model)
                np.testing.assert_allclose(kernel.j_emit, np.tile((7 * np.asarray(factors))[:, None], (1, 2)))
                np.testing.assert_allclose(kernel.source_weight, 1.)
                expected = sum(7 * np.asarray(factors) * kernel.source_area) * 2
                self.assertAlmostEqual(kernel.total_source_rate(), expected)
            with self.assertRaisesRegex(ValueError, "rate_model"):
                self._build(Path(directory), rate_model="bad")

    def test_gaussian_peak_widths_and_area_integral(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            kernel = self._build(root, rate_model="gaussian_xy",
                source_options="center_xy=[1.3333333333333333,0.6666666666666666]\nsigma_xy=[0.5,0.25]")
            # First face is at the peak. The second is 2/3 m away on each axis.
            factors = np.array([1., np.exp(-0.5 * ((2/3/.5)**2 + (2/3/.25)**2))])
            np.testing.assert_allclose(kernel.j_emit, np.repeat((7 * factors)[:, None], 2, axis=1))
            self.assertAlmostEqual(kernel.total_source_rate(), 7 * factors.sum() * 2 * 2)
            for options, key in [("", "center_xy"), ("center_xy=[0,0]", "sigma_xy"),
                                 ("center_xy=[0,0]\nsigma_xy=[0,1]", "sigma_xy")]:
                with self.subTest(options=options), self.assertRaisesRegex(ValueError, key):
                    self._build(root, rate_model="gaussian_xy", source_options=options)


if __name__ == "__main__":
    unittest.main()
