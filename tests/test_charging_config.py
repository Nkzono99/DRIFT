"""Charging runtime configuration and pipeline compatibility."""
import json
import math
from pathlib import Path
import tomllib
import unittest

from drift.config import validate_prepare_config
from drift.prepare.pipeline import PipelineDeclaration
from drift.prepare.presets import workspace_templates


class ChargingConfigTests(unittest.TestCase):
    def test_modes_and_schema(self):
        schema = json.loads((Path(__file__).resolve().parents[1] / 'schemas/drift_config.schema.json').read_text())
        options = schema['properties']['charging']['properties']
        for mode in ('fixed', 'explicit', 'equilibrium', 'relaxation', 'current_balance', 'stochastic'):
            with self.subTest(mode=mode):
                self.assertIn(mode, options['mode']['enum'])
                config = {'charging': {'mode': mode, 'stochastic_max_mean_per_substep': 0.25}}
                validate_prepare_config(config)
                self.assertEqual(PipelineDeclaration.from_config(config).charging,
                                 'fixed' if mode in {'fixed', 'explicit'} else 'vdist')
        self.assertEqual(options['stochastic_max_mean_per_substep']['default'], 0.25)
        with self.assertRaisesRegex(ValueError, 'mode'):
            validate_prepare_config({'charging': {'mode': 'current_balanc'}})

    def test_relaxation_time_in_seconds(self):
        for value in (1, 0.01):
            validate_prepare_config({'charging': {'mode': 'relaxation', 'relaxation_time_s': value}})
        for value in (0, -1, math.nan, math.inf, True, '1.0', None):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, 'finite and positive'):
                validate_prepare_config({'charging': {'mode': 'relaxation', 'relaxation_time_s': value}})
        with self.assertRaisesRegex(ValueError, 'requires mode=relaxation'):
            validate_prepare_config({'charging': {'mode': 'current_balance', 'relaxation_time_s': 1}})

    def test_threshold_validation(self):
        for value in (0, -0.2, math.nan, math.inf, True, '0.25', None):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, 'finite and positive'):
                validate_prepare_config({'charging': {'mode': 'stochastic',
                                                     'stochastic_max_mean_per_substep': value}})
        for value in (0.01, 1, 4):
            validate_prepare_config({'charging': {'mode': 'stochastic',
                                                 'stochastic_max_mean_per_substep': value}})

    def test_fixed_pipeline_rejects_all_lut_modes(self):
        for mode in ('equilibrium', 'relaxation', 'current_balance', 'stochastic'):
            with self.subTest(mode=mode), self.assertRaisesRegex(ValueError, 'conflicts'):
                PipelineDeclaration.from_config({'pipeline': {'charging': 'fixed'},
                                                 'charging': {'mode': mode}})

    def test_init_levels_choose_transient_physics(self):
        for level in range(4):
            config = tomllib.loads(workspace_templates(level)[0])
            validate_prepare_config(config)
            self.assertEqual(config['charging']['mode'], 'fixed' if level == 0 else 'current_balance')
