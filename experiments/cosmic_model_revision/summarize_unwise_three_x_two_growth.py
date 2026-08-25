#!/usr/bin/env python3
"""Summarize joint 3x2pt growth evidence and replace the overlapping lensing term."""

from __future__ import annotations

import json
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parent
RESULTS = EXPERIMENT / "results"


def load(name: str) -> dict:
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def main() -> None:
    lcdm = load("unwise_growth_profile_lcdm_profile_three_x_two.json")
    ede = load("unwise_growth_profile_ede_profile_three_x_two.json")
    primary = load("common_profile_comparison.json")
    validation = load("unwise_three_x_two_axiclass_validation.json")
    hmcode_lcdm = load("unwise_three_x_two_hmcode_lcdm_profile.json")
    hmcode_ede = load("unwise_three_x_two_hmcode_ede_profile.json")

    lcdm_fit = lcdm["best_fit"]
    ede_fit = ede["best_fit"]
    delta_joint_data = ede_fit["data_chi2"] - lcdm_fit["data_chi2"]
    delta_joint_objective = (
        ede_fit["minus2_logposterior"] - lcdm_fit["minus2_logposterior"]
    )

    primary_lcdm = primary["models"]["lcdm"]
    primary_ede = primary["models"]["fixed_shape_1pEDE"]
    old_lensing_lcdm = primary_lcdm["chi2"]["actplanck_lensing"]
    old_lensing_ede = primary_ede["chi2"]["actplanck_lensing"]
    primary_without_old_lensing_lcdm = (
        primary_lcdm["chi2"]["total_offset"] - old_lensing_lcdm
    )
    primary_without_old_lensing_ede = (
        primary_ede["chi2"]["total_offset"] - old_lensing_ede
    )
    delta_primary_without_old_lensing = (
        primary_without_old_lensing_ede - primary_without_old_lensing_lcdm
    )
    replacement_delta = delta_primary_without_old_lensing + delta_joint_objective
    hmcode_delta_data = hmcode_ede["data_chi2"] - hmcode_lcdm["data_chi2"]

    result = {
        "question": "What happens when the overlapping standalone lensing term is replaced by the official joint ACT+Planck 3x2pt covariance?",
        "adapter_validation": {
            "pass": validation["gate"]["pass"],
            "maximum_bandpower_difference_percent": validation[
                "overall_max_relative_difference_percent"
            ],
        },
        "joint_three_x_two_profile": {
            "lcdm": lcdm_fit,
            "fixed_shape_1pEDE": ede_fit,
            "delta_data_chi2": delta_joint_data,
            "delta_minus2_logposterior_including_nuisance_priors": delta_joint_objective,
        },
        "hmcode_CMB_lensing_sensitivity_at_linear_nuisance_best_fit": {
            "lcdm_data_chi2": hmcode_lcdm["data_chi2"],
            "fixed_shape_1pEDE_data_chi2": hmcode_ede["data_chi2"],
            "delta_data_chi2": hmcode_delta_data,
            "shift_in_delta_relative_to_linear_lensing": hmcode_delta_data
            - delta_joint_data,
            "interpretation": "HMcode weakens but does not reverse the EDE preference; nuisance parameters were not re-profiled in this sensitivity check.",
        },
        "overlap_safe_replacement_diagnostic": {
            "delta_primary_without_old_lensing": delta_primary_without_old_lensing,
            "delta_joint_three_x_two_objective": delta_joint_objective,
            "delta_total_1pEDE_minus_LCDM": replacement_delta,
            "delta_AIC_fixed_shape_1pEDE_minus_LCDM": replacement_delta + 2.0,
            "delta_AIC_standard_3pEDE_minus_LCDM": replacement_delta + 6.0,
        },
        "decision": {
            "fixed_shape_1pEDE": "promoted from AIC tie to a promising joint-fixed-point candidate",
            "late_dark_drag_gate": "closed",
            "reason": "The no-drag EDE point improves rather than worsens the full growth+lensing covariance.",
        },
        "limits_before_claiming_model_selection": [
            "The primary cosmological parameters were optimized with the old standalone lensing likelihood, not re-profiled with the joint 3x2pt likelihood.",
            "Galaxy projections are intentionally linear-only over ell_gg=100..402 and ell_kg=51..402; CLEFT/nonlinear galaxy modeling is disabled.",
            "The HMcode sensitivity run was evaluated at the linear-lensing nuisance optimum rather than fully re-profiled.",
            "The fixed EDE shape is post hoc; standard 3pEDE still needs a genuine joint posterior/evidence calculation.",
            "Therefore the replacement AIC values are diagnostics, not final discovery statistics.",
        ],
    }
    output = RESULTS / "unwise_three_x_two_growth_summary.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
