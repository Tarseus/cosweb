import numpy as np

from toy_pm import cic_density, lattice, run_case


def test_uniform_lattice_stays_uniform_and_mass_is_conserved():
    p0, p1, rho0, rho1, metrics = run_case(16, 5, 0.05, False, 7, 0.05)
    assert np.allclose(rho0, 1.0)
    assert np.allclose(rho1, 1.0)
    assert metrics[-1, 2] < 1e-14
    assert np.isclose(rho0.sum(), 16**2)
    assert np.isclose(rho1.sum(), 16**2)
    assert np.all((p1 >= 0) & (p1 < 1))


def test_periodic_cic_and_seed_reproducibility():
    p = lattice(8)
    assert np.allclose(cic_density(p, 8), cic_density((p + [1.0, -2.0]) % 1.0, 8))
    a = run_case(16, 3, 0.05, True, 123, 0.05)
    b = run_case(16, 3, 0.05, True, 123, 0.05)
    assert np.array_equal(a[0], b[0])
    assert np.array_equal(a[1], b[1])
