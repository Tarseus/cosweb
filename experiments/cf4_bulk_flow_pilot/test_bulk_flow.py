import importlib.util
from pathlib import Path

import numpy as np

MODULE = Path(__file__).with_name("analyze_bulk_flow.py")
SPEC = importlib.util.spec_from_file_location("bulk", MODULE)
bulk = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(bulk)


def test_constant_velocity_and_periodic_boundary():
    coords = np.array([[9.8, 5, 5], [0.2, 5, 5], [5, 5, 5]], dtype=float)
    velocities = np.tile([12.0, -3.0, 4.0], (3, 1))
    masses = np.ones(3)
    flows, counts = bulk.spherical_bulk_flows(
        coords, velocities, masses, np.array([[0.0, 5, 5]]), np.array([0.5, 5.0]), 10.0
    )
    np.testing.assert_allclose(flows[0], [[12, -3, 4], [12, -3, 4]])
    np.testing.assert_array_equal(counts[0], [2, 3])
