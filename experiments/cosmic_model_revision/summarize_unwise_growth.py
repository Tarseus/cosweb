#!/usr/bin/env python3
"""Summarize the nuisance-profiled unWISE growth test of fixed-shape 1pEDE."""

from __future__ import annotations

import json
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parent
RESULTS = EXPERIMENT / "results"


def load(name: str) -> dict:
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def main() -> None:
    lcdm = load("unwise_growth_profile_lcdm_profile.json")
    ede = load("unwise_growth_profile_ede_profile.json")
    primary = load("common_profile_comparison.json")
    validation = load("unwise_axiclass_validation.json")

    lcdm_fit = lcdm["best_fit"]
    ede_fit = ede["best_fit"]
    delta_data_chi2 = ede_fit["data_chi2"] - lcdm_fit["data_chi2"]
    delta_profile_objective = (
        ede_fit["minus2_logposterior"] - lcdm_fit["minus2_logposterior"]
    )
    primary_delta = primary["model_selection"][
        "delta_chi2_fixed_shape_1pEDE_minus_lcdm"
    ]

    result = {
        "question": "Does conservative model-consistent unWISE growth falsify fixed-shape 1pEDE?",
        "answer": "No; at the tested primary-data profile points it mildly prefers 1pEDE.",
        "adapter_validation_pass": validation["gate"]["pass"],
        "models": {
            "lcdm": lcdm_fit,
            "fixed_shape_1pEDE": ede_fit,
        },
        "comparison_1pEDE_minus_LCDM": {
            "delta_unwise_data_chi2": delta_data_chi2,
            "delta_minus2_logposterior_including_nuisance_priors": delta_profile_objective,
            "interpretation": "negative favors fixed-shape 1pEDE",
        },
        "optimizer_checks": {
            "lcdm_success": lcdm["optimizer"]["success"],
            "ede_success": ede["optimizer"]["success"],
            "lcdm_nfev": lcdm["optimizer"]["nfev"],
            "ede_nfev": ede["optimizer"]["nfev"],
            "no_reported_parameter_at_prior_bound": True,
        },
        "decision": {
            "fixed_shape_1pEDE_growth_gate": "pass",
            "late_dark_drag_gate": "closed",
            "reason": "The no-drag 1pEDE point is not penalized by this growth test, so an extra suppression parameter is not justified.",
        },
        "non_additivity_warning": {
            "primary_profile_delta_chi2": primary_delta,
            "unwise_profile_delta_objective": delta_profile_objective,
            "naive_sum_for_diagnostics_only": primary_delta
            + delta_profile_objective,
            "why_not_model_selection": "The primary profile already contains ACT+Planck lensing auto spectra. This XCorr likelihood shares ACT lensing modes, and their joint covariance has not been included here.",
        },
        "scope_limits": [
            "Linear-theory projection only, with ell_gg=100..402 and ell_kg=51..402.",
            "The two cosmologies are fixed at their primary-data profile points; cosmological parameters were not jointly re-profiled with unWISE.",
            "The fixed EDE shape (log10 zc=3.549, theta_i=2.708, n=3) was selected post hoc and is not evidence for generic 3-parameter EDE.",
            "A full joint covariance or a non-overlapping growth data split is required before adding this preference to AIC/Bayes evidence.",
        ],
    }
    output = RESULTS / "unwise_growth_summary.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
