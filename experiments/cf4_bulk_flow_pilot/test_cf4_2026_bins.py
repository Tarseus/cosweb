import importlib.util
from pathlib import Path

import numpy as np

MODULE = Path(__file__).with_name("analyze_cf4_2026_bins.py")
SPEC = importlib.util.spec_from_file_location("nt26", MODULE)
nt26 = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(nt26)


def test_joint_fit_recovers_monopole_and_dipole():
    directions = np.vstack((np.eye(3), -np.eye(3)))
    truth = np.array([25.0, -500.0, 80.0, 120.0])
    velocity = truth[0] + directions @ truth[1:]
    estimate, _ = nt26.joint_fit(directions, velocity, np.full(6, 20.0))
    np.testing.assert_allclose(estimate, truth, atol=1e-10)
