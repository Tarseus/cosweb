import unittest

import numpy as np

from experiments.cosmic_model_revision.transient_early_energy import sound_horizon_ratio
from experiments.cosmic_model_revision.triangle_calibration import (
    bao_shape,
    distance_shape_wcdm,
)
from experiments.hubble_tension.analyze_hubble_tension import _distance_shape


class RevisionTests(unittest.TestCase):
    def test_zero_early_energy_recovers_baseline(self):
        self.assertEqual(sound_horizon_ratio(0.0, 3500.0, 4.5), 1.0)

    def test_more_early_energy_shortens_sound_horizon(self):
        low = sound_horizon_ratio(0.05, 3500.0, 4.5)
        high = sound_horizon_ratio(0.10, 3500.0, 4.5)
        self.assertGreater(low, high)
        self.assertLess(high, 1.0)

    def test_low_z_dh_shape(self):
        z = np.array([0.0])
        value = bao_shape(0.3, z, ["DH_over_rs"])[0]
        self.assertAlmostEqual(value, 299792.458, places=8)

    def test_wcdm_reduces_exactly_to_existing_lcdm_distance(self):
        z_hd = np.array([0.01, 0.1, 0.5, 1.5])
        z_hel = np.array([0.011, 0.102, 0.503, 1.51])
        expected = _distance_shape(z_hd, z_hel, 0.3)
        actual = distance_shape_wcdm(z_hd, z_hel, 0.3, -1.0)
        np.testing.assert_allclose(actual, expected, rtol=0.0, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
