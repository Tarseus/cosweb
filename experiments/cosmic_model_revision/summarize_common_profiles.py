#!/usr/bin/env python3
"""Build the decision ledger for the common-parameter profile comparison."""

from __future__ import annotations

import json
import math
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parent
RESULTS = EXPERIMENT / "results"


def load(name: str) -> dict:
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def main() -> None:
    lcdm = load("common_profile_lcdm.json")
    ede_standard = load("common_profile_ede.json")
    ede_high_precision = load("common_profile_ede_high_precision.json")
    triangle = load("triangle_calibration.json")

    lcdm_best = lcdm["best"]
    ede_best = ede_high_precision["best"]
    lcdm_chi2 = lcdm_best["chi2"]["total_offset"]
    ede_chi2 = ede_best["chi2"]["total_offset"]
    delta_chi2 = ede_chi2 - lcdm_chi2

    shoes_h0 = triangle["shoes_h0"]
    shoes_sigma = triangle["shoes_h0_sigma"]
    published_ede_h0 = 71.0
    published_ede_sigma = 1.1
    held_out_tension = abs(published_ede_h0 - shoes_h0) / math.sqrt(
        published_ede_sigma**2 + shoes_sigma**2
    )

    payload = {
        "comparison": "common-parameter profile likelihood",
        "shoes_used_in_fit": False,
        "datasets": [
            "ACT DR6 CMB-lite TT/TE/EE, bin centers 600 <= ell <= 6500",
            "official ACT+Planck baseline CMB lensing v1.2",
            "DESI DR2 BAO",
            "uncalibrated Pantheon+",
            "DESI DR2 BBN omega_b prior",
            "Sroll2-equivalent tau prior",
        ],
        "solvers": {
            "AxiCLASS_commit": "ae9609e1f96ddebbb6cc8a46de94512514c68781",
            "ACT_DR6_lenslike_commit": "b386ddbb5821c1216c709f051c9289292f174d30",
        },
        "models": {
            "lcdm": lcdm_best,
            "fixed_shape_1pEDE": ede_best,
        },
        "numerical_validation": {
            "standard_precision_ede_chi2": ede_standard["best"]["chi2"][
                "total_offset"
            ],
            "high_precision_reprofiled_ede_chi2": ede_chi2,
            "difference": ede_chi2
            - ede_standard["best"]["chi2"]["total_offset"],
            "lcdm_optimizer_success": lcdm["optimizer"]["success"],
            "ede_optimizer_success": ede_high_precision["optimizer"]["success"],
            "caveat": (
                "A max-evaluation stop is not a numerical failure, but any model-selection "
                "difference comparable to the remaining profile tolerance is inconclusive."
            ),
            "likelihood_scope_caveat": (
                "This is a reduced but real public-data profile, not the collaboration's "
                "complete low-ell plus high-ell global likelihood analysis."
            ),
        },
        "model_selection": {
            "delta_chi2_fixed_shape_1pEDE_minus_lcdm": delta_chi2,
            "delta_aic_fixed_shape_1pEDE_minus_lcdm": delta_chi2 + 2.0,
            "delta_aic_standard_3pEDE_minus_lcdm": delta_chi2 + 6.0,
            "interpretation": (
                "A delta AIC near zero is a statistical tie, not evidence for a new model."
            ),
        },
        "held_out_shoes_prediction": {
            "local_profile_best_H0": ede_best["parameters"]["H0"],
            "local_profile_has_posterior_uncertainty": False,
            "published_no_SH0ES_EDE_H0": published_ede_h0,
            "published_no_SH0ES_EDE_H0_sigma": published_ede_sigma,
            "SH0ES_H0": shoes_h0,
            "SH0ES_H0_sigma": shoes_sigma,
            "published_prediction_tension_sigma": held_out_tension,
            "source": "Poulin et al. 2025, arXiv:2505.08051",
        },
        "decision": {
            "minimum_viable_revision": "fixed-shape axion EDE with one free amplitude",
            "status": "predictively successful for H0 but not selected over LambdaCDM",
            "fixed_shape_is_post_hoc": True,
            "standard_3pEDE_is_not_AIC_preferred": delta_chi2 + 6.0 > 0.0,
            "do_not_add_late_drag_yet": True,
            "next_falsification": (
                "Run a model-consistent growth likelihood; fixed-shape EDE predicts "
                f"S8={ede_best['derived']['S8']:.4f}."
            ),
        },
    }
    output = RESULTS / "common_profile_comparison.json"
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
