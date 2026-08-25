#!/usr/bin/env python3
"""Background-level screen of minimal transient early-energy corrections.

This is not a CMB validation.  It asks how large a transient component must be
to create the sound-horizon reduction measured by triangle_calibration.py.
Perturbations and the full CMB likelihood are mandatory subsequent tests.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy import integrate, optimize


C_KM_S = 299792.458
PLANCK_RD = 147.09
OMEGA_B_H2 = 0.02237
OMEGA_C_H2 = 0.1200
OMEGA_NU_H2 = 0.00064
OMEGA_GAMMA_H2 = 2.469e-5
N_EFF = 3.046
H = 0.674
Z_DRAG = 1059.94


def sound_horizon_ratio(fraction: float, z_c: float, dilution_power: float) -> float:
    """rd(model)/rd(LCDM) for a smooth frozen-to-diluting component.

    rho_x is constant before a_c and scales as a^-dilution_power afterwards.
    Axion-like EDE with V~[1-cos(phi/f)]^n has an averaged late dilution power
    6n/(n+1); n=3 therefore corresponds to 4.5.
    """
    omega_m_h2 = OMEGA_B_H2 + OMEGA_C_H2 + OMEGA_NU_H2
    omega_r_h2 = OMEGA_GAMMA_H2 * (1.0 + 0.22710731766 * N_EFF)
    omega_lambda_h2 = H**2 - omega_m_h2 - omega_r_h2
    a_c = 1.0 / (1.0 + z_c)
    a_drag = 1.0 / (1.0 + Z_DRAG)
    base_at_c = omega_r_h2 / a_c**4 + omega_m_h2 / a_c**3 + omega_lambda_h2
    rho_x_c = fraction / (1.0 - fraction) * base_at_c if fraction else 0.0

    def integral(f_x: float) -> float:
        def integrand(log_a: float) -> float:
            a = np.exp(log_a)
            base = omega_r_h2 / a**4 + omega_m_h2 / a**3 + omega_lambda_h2
            extra = 2.0 * rho_x_c / (1.0 + (a / a_c) ** dilution_power) if f_x else 0.0
            expansion = 100.0 * np.sqrt(base + extra)
            baryon_loading = 3.0 * OMEGA_B_H2 * a / (4.0 * OMEGA_GAMMA_H2)
            sound_speed = C_KM_S / np.sqrt(3.0 * (1.0 + baryon_loading))
            return sound_speed / (a * expansion)

        return integrate.quad(integrand, np.log(1e-10), np.log(a_drag), epsabs=1e-8)[0]

    model = integral(fraction)
    if fraction == 0.0:
        return 1.0
    saved = rho_x_c
    rho_x_c = 0.0
    baseline = integral(0.0)
    rho_x_c = saved
    return model / baseline


def main() -> None:
    experiment = Path(__file__).resolve().parent
    result_dir = experiment / "results"
    triangle = json.loads((result_dir / "triangle_calibration.json").read_text())
    target_ratio = triangle["required_rd_mpc"] / PLANCK_RD
    target_sigma = triangle["required_rd_sigma_mpc"] / PLANCK_RD

    variants = {
        "axion_like_n3": 4.5,
        "stiff_after_transition": 6.0,
        "matterlike_after_transition": 3.0,
    }
    rows = []
    for name, power in variants.items():
        for z_c in (2000.0, 3000.0, 3500.0, 5000.0, 8000.0):
            fn = lambda fraction: sound_horizon_ratio(fraction, z_c, power) - target_ratio
            required = float(optimize.brentq(fn, 1e-6, 0.45))
            rows.append(
                {
                    "variant": name,
                    "dilution_power": power,
                    "z_c": z_c,
                    "required_f_at_zc": required,
                    "target_rd_ratio": target_ratio,
                    "target_rd_ratio_sigma": target_sigma,
                    "background_only": True,
                }
            )

    path = result_dir / "transient_early_energy_scan.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(path)
    for row in rows:
        if row["variant"] == "axion_like_n3" and row["z_c"] == 3500.0:
            print(json.dumps(row, indent=2))


if __name__ == "__main__":
    main()
