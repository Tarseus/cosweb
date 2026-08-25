#!/usr/bin/env python3
"""Model-independent H0-rd calibration triangle from local public data.

DESI DR2 BAO and uncalibrated Pantheon+ determine H0*rd in flat LambdaCDM.
Combining that product with the independently fitted SH0ES H0 determines the
sound horizon required by the local ladder, without imposing the Planck rd.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy import linalg

WORKSPACE = Path(__file__).resolve().parents[2]
if str(WORKSPACE) not in sys.path:
    sys.path.insert(0, str(WORKSPACE))

from experiments.hubble_tension.analyze_hubble_tension import _distance_shape


C_KM_S = 299792.458
PLANCK_RD = 147.09
PLANCK_RD_SIGMA = 0.26
SHOES_H0 = 73.04281910199185
SHOES_H0_SIGMA = 1.007147851338456


def read_bao(path: Path) -> tuple[np.ndarray, np.ndarray, list[str]]:
    rows = [
        line.split()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    return (
        np.array([float(row[0]) for row in rows]),
        np.array([float(row[1]) for row in rows]),
        [row[2] for row in rows],
    )


def expansion_rate_squared(
    omega_m: float, redshift: np.ndarray | float, w0: float = -1.0
) -> np.ndarray:
    """Dimensionless E(z)^2 for a flat constant-w cosmology."""
    z = np.asarray(redshift)
    return omega_m * (1.0 + z) ** 3 + (1.0 - omega_m) * (1.0 + z) ** (
        3.0 * (1.0 + w0)
    )


def distance_shape_wcdm(
    z_hd: np.ndarray,
    z_hel: np.ndarray,
    omega_m: float,
    w0: float = -1.0,
    n_nodes: int = 48,
) -> np.ndarray:
    """H0-free Pantheon+ distance-modulus term for flat constant-w CDM."""
    nodes, weights = np.polynomial.legendre.leggauss(n_nodes)
    sample_z = 0.5 * z_hd[:, None] * (nodes[None, :] + 1.0)
    inv_e = 1.0 / np.sqrt(expansion_rate_squared(omega_m, sample_z, w0))
    integral = 0.5 * z_hd * (inv_e @ weights)
    return 5.0 * np.log10(C_KM_S * (1.0 + z_hel) * integral) + 25.0


def bao_shape(
    omega_m: float,
    redshifts: np.ndarray,
    quantities: list[str],
    w0: float = -1.0,
) -> np.ndarray:
    """Return BAO observables multiplied by H0*rd."""
    nodes, weights = np.polynomial.legendre.leggauss(64)
    values = []
    for z, quantity in zip(redshifts, quantities):
        integration_z = 0.5 * z * (nodes + 1.0)
        e_nodes = np.sqrt(expansion_rate_squared(omega_m, integration_z, w0))
        integral = 0.5 * z * np.sum(weights / e_nodes)
        e_z = np.sqrt(expansion_rate_squared(omega_m, z, w0))
        dm = C_KM_S * integral
        dh = C_KM_S / e_z
        if quantity == "DM_over_rs":
            value = dm
        elif quantity == "DH_over_rs":
            value = dh
        elif quantity == "DV_over_rs":
            value = (z * dm**2 * dh) ** (1.0 / 3.0)
        else:
            raise ValueError(f"Unsupported BAO quantity: {quantity}")
        values.append(value)
    return np.asarray(values)


def weighted_summary(values: np.ndarray, weights: np.ndarray) -> tuple[float, float]:
    mean = float(np.sum(values * weights))
    sigma = float(np.sqrt(np.sum(weights * (values - mean) ** 2)))
    return mean, sigma


def main() -> None:
    experiment = Path(__file__).resolve().parent
    root = experiment.parents[1]
    output = experiment / "results"
    output.mkdir(parents=True, exist_ok=True)

    sn_path = root / "repositories/sn_data/PantheonPlus/Pantheon+SH0ES.dat"
    sn_cov_path = root / "repositories/sn_data/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov"
    bao_dir = root / "repositories/bao_data/desi_bao_dr2"
    bao_mean_path = bao_dir / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
    bao_cov_path = bao_dir / "desi_gaussian_bao_ALL_GCcomb_cov.txt"

    data = np.genfromtxt(sn_path, names=True, dtype=None, encoding=None)
    covariance = np.loadtxt(sn_cov_path, skiprows=1).reshape(len(data), len(data))
    mask = data["IS_CALIBRATOR"] == 0
    sn = data[mask]
    sn_covariance = covariance[np.ix_(mask, mask)]
    cho = linalg.cho_factor(sn_covariance, lower=True, check_finite=False)
    ones = np.ones(len(sn))
    ci_ones = linalg.cho_solve(cho, ones, check_finite=False)
    intercept_normal = float(ones @ ci_ones)

    redshifts, bao_observed, quantities = read_bao(bao_mean_path)
    bao_covariance = np.loadtxt(bao_cov_path)
    bao_inverse = linalg.inv(bao_covariance, check_finite=False)

    omega_grid = np.linspace(0.20, 0.42, 441)
    product_grid = np.linspace(9000.0, 11000.0, 801)
    sn_chi2 = np.empty(len(omega_grid))
    bao_chi2 = np.empty((len(omega_grid), len(product_grid)))

    for index, omega_m in enumerate(omega_grid):
        y = sn["m_b_corr"] - _distance_shape(sn["zHD"], sn["zHEL"], omega_m)
        ci_y = linalg.cho_solve(cho, y, check_finite=False)
        intercept = float(ones @ ci_y / intercept_normal)
        residual = y - intercept
        sn_chi2[index] = float(
            residual @ linalg.cho_solve(cho, residual, check_finite=False)
        )

        prediction = bao_shape(omega_m, redshifts, quantities)[:, None] / product_grid
        bao_residual = prediction - bao_observed[:, None]
        bao_chi2[index] = np.einsum(
            "ip,ij,jp->p", bao_residual, bao_inverse, bao_residual
        )

    total_chi2 = sn_chi2[:, None] + bao_chi2
    minimum_index = np.unravel_index(np.argmin(total_chi2), total_chi2.shape)
    weights = np.exp(-0.5 * (total_chi2 - total_chi2.min()))
    weights /= weights.sum()
    omega_mesh, product_mesh = np.meshgrid(omega_grid, product_grid, indexing="ij")
    omega_m, omega_m_sigma = weighted_summary(omega_mesh, weights)
    h0_rd, h0_rd_sigma = weighted_summary(product_mesh, weights)

    # Propagate the full non-Gaussian grid posterior through rd=(H0*rd)/H0.
    rng = np.random.default_rng(20260824)
    sample_count = 1_000_000
    flat_indices = rng.choice(weights.size, size=sample_count, p=weights.ravel())
    product_samples = product_grid[flat_indices % len(product_grid)]
    h0_samples = rng.normal(SHOES_H0, SHOES_H0_SIGMA, sample_count)
    rd_samples = product_samples / h0_samples
    rd_q16, rd_median, rd_q84 = np.quantile(rd_samples, [0.16, 0.5, 0.84])
    rd_mean = float(rd_samples.mean())
    rd_sigma = float(rd_samples.std())
    rd_tension = (PLANCK_RD - rd_mean) / np.hypot(PLANCK_RD_SIGMA, rd_sigma)

    result = {
        "fit": "DESI_DR2_BAO_plus_uncalibrated_PantheonPlus_flat_LambdaCDM",
        "n_sn_rows": int(len(sn)),
        "n_bao_observables": int(len(bao_observed)),
        "omega_m": omega_m,
        "omega_m_sigma": omega_m_sigma,
        "h0_times_rd_km_s": h0_rd,
        "h0_times_rd_sigma_km_s": h0_rd_sigma,
        "best_fit_omega_m": float(omega_grid[minimum_index[0]]),
        "best_fit_h0_times_rd_km_s": float(product_grid[minimum_index[1]]),
        "minimum_chi2": float(total_chi2[minimum_index]),
        "shoes_h0": SHOES_H0,
        "shoes_h0_sigma": SHOES_H0_SIGMA,
        "required_rd_mpc": rd_mean,
        "required_rd_sigma_mpc": rd_sigma,
        "required_rd_q16_mpc": float(rd_q16),
        "required_rd_median_mpc": float(rd_median),
        "required_rd_q84_mpc": float(rd_q84),
        "planck_rd_mpc": PLANCK_RD,
        "planck_rd_sigma_mpc": PLANCK_RD_SIGMA,
        "rd_difference_sigma": float(rd_tension),
        "required_fractional_rd_reduction": float(1.0 - rd_mean / PLANCK_RD),
    }
    (output / "triangle_calibration.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )

    os.environ.setdefault("MPLCONFIGDIR", str(output / ".matplotlib"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    posterior = weights / weights.max()
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    ax.contourf(product_grid, omega_grid, posterior, levels=30, cmap="viridis")
    ax.contour(product_grid, omega_grid, posterior, levels=[np.exp(-4.0 / 2), np.exp(-1.0 / 2)], colors="white")
    ax.set_xlabel(r"$H_0 r_d$ [km s$^{-1}$]")
    ax.set_ylabel(r"$\Omega_m$")
    ax.set_title("DESI DR2 BAO + uncalibrated Pantheon+")
    fig.tight_layout()
    fig.savefig(output / "triangle_h0rd_omegam.png", dpi=180)
    plt.close(fig)

    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
