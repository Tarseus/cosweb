#!/usr/bin/env python3
"""Evaluate fixed cosmological points with the official ACT DR6 lens likelihood."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parent
WORKSPACE = EXPERIMENT.parents[1]
LIKE_REPO = WORKSPACE / "repositories/act_dr6_lenslike"
sys.path.insert(0, str(LIKE_REPO))

import act_dr6_lenslike as lenslike


MODELS = {
    "lcdm_pact_lb2_mean": "lcdm_pact_lb2_mean_",
    "ede_pact_lbs_map": "ede_pact_lbs_map_",
    "ede_dark_drag_candidate": "ede_dark_drag_candidate_",
}
T_CMB_K = 2.7255


def class_cmb_cls(path: Path) -> tuple[np.ndarray, ...]:
    """Convert CLASS-format D_ell dimensionless columns to C_ell in uK^2."""
    table = np.loadtxt(path)
    ell = table[:, 0]
    factor = ell * (ell + 1.0) / (2.0 * np.pi)
    temperature_factor = (T_CMB_K * 1e6) ** 2
    tt = table[:, 1] / factor * temperature_factor
    ee = table[:, 2] / factor * temperature_factor
    te = table[:, 3] / factor * temperature_factor
    bb = table[:, 4] / factor * temperature_factor
    return ell, tt, ee, te, bb


def class_convergence_cl(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Convert CLASS-format D_ell^phiphi to unscaled C_ell^kappa-kappa."""
    table = np.loadtxt(path)
    ell = table[:, 0]
    factor = ell * (ell + 1.0) / (2.0 * np.pi)
    cl_phiphi = table[:, 5] / factor
    cl_kappakappa = 0.25 * (ell * (ell + 1.0)) ** 2 * cl_phiphi
    return ell, cl_kappakappa


def main() -> None:
    data_directory = LIKE_REPO / "act_dr6_lenslike/data/v1.2"
    variants = ["act_baseline", "actplanck_baseline"]
    data = {
        variant: lenslike.load_data(
            variant,
            ddir=str(data_directory),
            lens_only=False,
            like_corrections=True,
        )
        for variant in variants
    }
    output_dir = EXPERIMENT / "results/axiclass"
    results: dict[str, dict[str, float]] = {}
    for model, root in MODELS.items():
        ell_kk, cl_kk = class_convergence_cl(output_dir / f"{root}_cl.dat")
        ell_cmb, tt, ee, te, bb = class_cmb_cls(
            output_dir / f"{root}_cl_lensed.dat"
        )
        results[model] = {}
        for variant in variants:
            lnlike = lenslike.generic_lnlike(
                data[variant],
                ell_kk,
                cl_kk,
                ell_cmb,
                tt,
                ee,
                te,
                bb,
            )
            results[model][f"{variant}_chi2"] = float(-2.0 * lnlike)

    baseline = results["lcdm_pact_lb2_mean"]
    for model, values in results.items():
        for variant in variants:
            values[f"delta_{variant}_chi2_vs_lcdm"] = (
                values[f"{variant}_chi2"] - baseline[f"{variant}_chi2"]
            )
    payload = {
        "act_dr6_lenslike_commit": "b386ddbb5821c1216c709f051c9289292f174d30",
        "act_dr6_lenslike_release": "v1.2.1",
        "data_release": "ACT_dr6_likelihood_v1.2 from NASA LAMBDA",
        "lens_only": False,
        "likelihood_corrections": True,
        "shoes_used": False,
        "results": results,
        "normalization_note": "Absolute chi2 has an omitted model-independent Gaussian constant; differences are meaningful.",
    }
    output = EXPERIMENT / "results/act_dr6_lensing_fixed_points.json"
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
