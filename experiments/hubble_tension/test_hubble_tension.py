import math
import unittest

import numpy as np

from experiments.hubble_tension.analyze_hubble_tension import (
    C_KM_S,
    _distance_shape,
    _h0_moments,
    tension_sigma,
)


class HubbleTensionTests(unittest.TestCase):
    def test_tension_uses_difference_covariance(self):
        got = tension_sigma(73.0, 1.0, 67.0, 0.5)
        self.assertAlmostEqual(got, 6.0 / math.sqrt(1.25))

    def test_eta_to_h0_is_nearly_delta_method_for_small_error(self):
        h0 = 73.0
        eta = -5.0 * math.log10(h0)
        eta_sigma = 0.03
        mean, sigma = _h0_moments(eta, eta_sigma**2)
        expected_sigma = math.log(10.0) / 5.0 * h0 * eta_sigma
        self.assertLess(abs(mean - h0), 0.01)
        self.assertAlmostEqual(sigma, expected_sigma, places=3)

    def test_gls_recovers_linear_parameters(self):
        design = np.array([[1.0, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 4.0]])
        theta = np.array([-19.25, -9.32])
        covariance = np.diag([0.04, 0.09, 0.06, 0.08])
        y = design @ theta
        ci = np.linalg.inv(covariance)
        recovered = np.linalg.solve(design.T @ ci @ design, design.T @ ci @ y)
        np.testing.assert_allclose(recovered, theta, rtol=0.0, atol=1e-12)

    def test_distance_integral_against_analytic_einstein_de_sitter_case(self):
        z_hd = np.array([0.01, 0.1, 0.5, 1.5])
        z_hel = z_hd.copy()
        got = _distance_shape(z_hd, z_hel, omega_m=1.0)
        integral = 2.0 * (1.0 - 1.0 / np.sqrt(1.0 + z_hd))
        expected = 5.0 * np.log10(C_KM_S * (1.0 + z_hel) * integral) + 25.0
        np.testing.assert_allclose(got, expected, rtol=0.0, atol=2e-12)


if __name__ == "__main__":
    unittest.main()
