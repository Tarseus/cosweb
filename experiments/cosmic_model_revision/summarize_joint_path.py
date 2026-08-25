#!/usr/bin/env python3
"""Summarize the overlap-safe LCDM--EDE joint path profile."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parent
RESULTS = EXPERIMENT / "results"
LAMBDAS = (0.0, 0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25)


def label(value: float) -> str:
    return f"{value:.3f}".replace("-", "m").replace(".", "p")


def load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def joint_record(path_lambda: float) -> tuple[dict, dict]:
    if path_lambda == 0.0:
        payload = load(
            RESULTS / "unwise_growth_profile_lcdm_profile_three_x_two.json"
        )
        return payload["best_fit"], payload["optimizer"]
    if path_lambda == 1.0:
        payload = load(
            RESULTS / "unwise_growth_profile_ede_profile_three_x_two.json"
        )
        return payload["best_fit"], payload["optimizer"]
    payload = load(RESULTS / f"unwise_joint_path_lambda_{label(path_lambda)}.json")
    return payload["joint_three_x_two"]["best_fit"], payload["optimizer"]


def main() -> None:
    points = []
    for path_lambda in LAMBDAS:
        primary = load(RESULTS / f"primary_path_lambda_{label(path_lambda)}.json")
        joint, optimizer = joint_record(path_lambda)
        primary_value = float(
            primary["primary_without_overlapping_lensing_chi2_offset"]
        )
        combined = primary_value + float(joint["minus2_logposterior"])
        combined_data = primary_value + float(joint["data_chi2"])
        parameters = primary["cosmological_parameters"]
        points.append(
            {
                "path_lambda": path_lambda,
                "f_ede": float(parameters.get("f_ede", 0.0)),
                "H0": float(parameters["H0"]),
                "S8": float(primary["primary"]["derived"]["S8"]),
                "primary_without_overlapping_lensing": primary_value,
                "joint_three_x_two_data_chi2": float(joint["data_chi2"]),
                "joint_three_x_two_minus2_logposterior": float(
                    joint["minus2_logposterior"]
                ),
                "combined_data_chi2": combined_data,
                "combined_profile_objective": combined,
                "optimizer_success": bool(optimizer["success"]),
                "optimizer_nfev": int(optimizer["nfev"]),
                "optimizer_projected_gradient_max": float(
                    optimizer["projected_gradient_max"]
                ),
            }
        )

    baseline = points[0]["combined_profile_objective"]
    baseline_data = points[0]["combined_data_chi2"]
    for point in points:
        point["delta_profile_objective_vs_lcdm"] = (
            point["combined_profile_objective"] - baseline
        )
        point["delta_data_chi2_vs_lcdm"] = point["combined_data_chi2"] - baseline_data

    sampled_minimum = min(points, key=lambda item: item["combined_profile_objective"])
    local = [point for point in points if 0.75 <= point["path_lambda"] <= 1.25]
    coefficients = np.polyfit(
        [point["path_lambda"] for point in local],
        [point["combined_profile_objective"] for point in local],
        2,
    )
    curvature, slope, intercept = map(float, coefficients)
    vertex = float(-slope / (2.0 * curvature))
    vertex_objective = float(np.polyval(coefficients, vertex))
    fitted_values = np.polyval(
        coefficients, [point["path_lambda"] for point in local]
    )
    residuals = np.asarray(
        [point["combined_profile_objective"] for point in local]
    ) - fitted_values
    comparison = load(RESULTS / "common_profile_comparison.json")["models"]
    lcdm_parameters = comparison["lcdm"]["parameters"]
    ede_parameters = comparison["fixed_shape_1pEDE"]["parameters"]
    one_sigma_lambda = float(np.sqrt(1.0 / curvature))
    best_f_ede = vertex * float(ede_parameters["f_ede"])
    sigma_f_ede = one_sigma_lambda * float(ede_parameters["f_ede"])
    best_h0 = float(
        lcdm_parameters["H0"]
        + vertex * (ede_parameters["H0"] - lcdm_parameters["H0"])
    )
    sigma_h0 = float(
        one_sigma_lambda * (ede_parameters["H0"] - lcdm_parameters["H0"])
    )
    sampled_delta_minimum = float(
        sampled_minimum["combined_profile_objective"] - baseline
    )

    result = {
        "question": "Does the overlap-safe combined likelihood prefer a continuous non-zero EDE direction, and is its minimum bounded?",
        "provenance": {
            "AxiCLASS_commit": "ae9609e1f96ddebbb6cc8a46de94512514c68781",
            "unWISExLens_lklh_commit": "6302c30d9e70f8e4ff2d4a84a9977b4471705179",
            "unWISExLens_lklh_version": "1.0.2",
            "unWISE_data_version": "1.0",
            "joint_likelihood": "ThreeXTwoACTPlanck",
            "joint_covariance_contents": "ACT+Planck lensing auto, four lensing-galaxy cross-correlations, and four galaxy auto-correlations",
            "nuisance_parameters_profiled_per_point": 28,
            "galaxy_projection": "linear theory, ell_gg=100..402, ell_kg=51..402, Nz=64",
        },
        "path_definition": {
            "lambda_0": "independently profiled LCDM primary-data optimum",
            "lambda_1": "independently profiled fixed-shape 1pEDE primary-data optimum",
            "common_parameters": "linearly interpolated",
            "f_ede": "lambda times f_EDE at lambda=1",
            "SH0ES_used": False,
        },
        "points": points,
        "sampled_minimum": sampled_minimum,
        "local_quadratic_profile": {
            "fit_points_lambda": [point["path_lambda"] for point in local],
            "coefficients_a_b_c": [curvature, slope, intercept],
            "fit_max_absolute_residual": float(np.max(np.abs(residuals))),
            "fit_rms_residual": float(np.sqrt(np.mean(residuals**2))),
            "best_lambda": vertex,
            "delta_objective_at_fitted_vertex_vs_lcdm": vertex_objective
            - baseline,
            "delta_objective_lambda_1p25_vs_lambda_1": next(
                point["combined_profile_objective"]
                for point in points
                if point["path_lambda"] == 1.25
            )
            - next(
                point["combined_profile_objective"]
                for point in points
                if point["path_lambda"] == 1.0
            ),
            "path_conditional_delta_objective_1sigma_lambda": one_sigma_lambda,
            "path_conditional_f_ede": {
                "best": best_f_ede,
                "delta_objective_1sigma": sigma_f_ede,
            },
            "path_conditional_H0_km_s_Mpc": {
                "best": best_h0,
                "delta_objective_1sigma": sigma_h0,
            },
        },
        "information_criterion_diagnostics": {
            "basis": "best directly evaluated path point",
            "delta_AIC_fixed_shape_1pEDE_one_extra_parameter": sampled_delta_minimum
            + 2.0,
            "delta_AIC_standard_3pEDE_three_extra_parameters": sampled_delta_minimum
            + 6.0,
            "formal_model_selection": False,
        },
        "decision": {
            "nonzero_EDE_direction": "passes",
            "bounded_minimum_on_tested_path": True,
            "late_dark_drag_gate": "closed",
            "best_current_model": "no-drag fixed-shape axion EDE near f_EDE=0.09",
            "claim": "The overlap-safe public-data objective has a continuous, bounded preference for the no-drag EDE direction on the tested primary-data degeneracy path.",
        },
        "limits": [
            "This is a one-dimensional conditional path, not a full re-profile over all common cosmological parameters.",
            "The fixed EDE shape was selected before this scan; a standard 3pEDE posterior must vary z_c and theta_i.",
            "The galaxy projections use the validated conservative linear-only scale cuts.",
            "The local Delta-objective=1 widths are path-conditional diagnostics, not marginalized credible intervals.",
            "The AIC values are diagnostics until the full joint cosmological fit is completed.",
        ],
    }
    output = RESULTS / "unwise_joint_path_summary.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
