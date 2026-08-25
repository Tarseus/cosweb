import importlib.util
from pathlib import Path

import numpy as np

MODULE = Path(__file__).with_name("analyze_cf4_mle.py")
SPEC = importlib.util.spec_from_file_location("cf4", MODULE)
cf4 = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(cf4)


def test_kaiser_mle_recovers_known_cartesian_flow():
    ra = np.array([0, 90, 0, 180, 270, 0], dtype=float)
    dec = np.array([0, 0, 90, 0, 0, -90], dtype=float)
    truth = np.array([120.0, -80.0, 45.0])
    ar, dr = np.deg2rad(ra), np.deg2rad(dec)
    directions = np.column_stack((np.cos(ar) * np.cos(dr), np.sin(ar) * np.cos(dr), np.sin(dr)))
    radial = directions @ truth
    estimate, _ = cf4.kaiser_mle(ra, dec, radial, np.full(6, 10.0))
    np.testing.assert_allclose(estimate, truth, atol=1e-10)
