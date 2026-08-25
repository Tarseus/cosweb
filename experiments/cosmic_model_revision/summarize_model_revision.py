#!/usr/bin/env python3
"""Assemble the strict and conditional model-comparison ledger."""

from __future__ import annotations

import json
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parent


def main() -> None:
    fixed = json.loads(
        (EXPERIMENT / "results/ede_candidate_fixed_points.json").read_text()
    )
    lensing = json.loads(
        (EXPERIMENT / "results/act_dr6_lensing_fixed_points.json").read_text()
    )
    drag = json.loads(
        (EXPERIMENT / "results/dark_drag_lensing_scan.json").read_text()
    )
    candidate = drag["best_with_linear_growth_proxy"]

    models = {}
    for key in ["lcdm_pact_lb2_mean", "ede_pact_lbs_map"]:
        base = fixed["models"][key]
        lens = lensing["results"][key]["actplanck_baseline_chi2"]
        growth_chi2 = base["growth_reference_residuals_sigma_fixed_point"][
            "act_planck_lensing_x_desi_galaxies_linear"
        ] ** 2
        strict = base["reduced_joint_offset"] + lens
        models[key] = {
            "H0": base["H0"],
            "rd_mpc": base["rd_mpc"],
            "S8": base["S8"],
            "strict_public_joint_offset": strict,
            "linear_growth_proxy_chi2": growth_chi2,
            "joint_plus_growth_proxy": strict + growth_chi2,
        }

    models["fixed_shape_ede_plus_dark_drag"] = {
        "H0": 70.98,
        "rd_mpc": candidate["rd_mpc"],
        "S8": candidate["S8"],
        "w0": candidate["w0"],
        "Gamma_DMDE": candidate["Gamma_DMDE"],
        "strict_public_joint_offset": candidate["strict_public_joint_offset"],
        "linear_growth_proxy_chi2": candidate["linear_growth_proxy_chi2"],
        "joint_plus_growth_proxy": candidate["joint_plus_growth_proxy"],
    }
    lcdm = models["lcdm_pact_lb2_mean"]
    ede = models["ede_pact_lbs_map"]
    corrected = models["fixed_shape_ede_plus_dark_drag"]

    def delta(model: dict, key: str) -> float:
        return model[key] - lcdm[key]

    strict_delta_ede = delta(ede, "strict_public_joint_offset")
    strict_delta_corrected = delta(corrected, "strict_public_joint_offset")
    proxy_delta_corrected = delta(corrected, "joint_plus_growth_proxy")
    payload = {
        "shoes_used_in_fit": False,
        "models": models,
        "strict_public_comparison": {
            "datasets": [
                "ACT DR6 primary CMB lite TT/TE/EE",
                "DESI DR2 BAO",
                "uncalibrated Pantheon+",
                "DESI DR2 BBN omega_b prior",
                "official ACT+Planck baseline CMB-lensing likelihood v1.2",
            ],
            "delta_chi2_ede_minus_lcdm": strict_delta_ede,
            "delta_chi2_corrected_minus_lcdm": strict_delta_corrected,
            "delta_chi2_corrected_minus_ede": corrected[
                "strict_public_joint_offset"
            ]
            - ede["strict_public_joint_offset"],
            "delta_aic_fixed_shape_1pEDE_minus_lcdm": strict_delta_ede + 2.0,
            "delta_aic_standard_3pEDE_minus_lcdm": strict_delta_ede + 6.0,
            "delta_aic_theory_fixed_w_2p_corrected_minus_lcdm": strict_delta_corrected
            + 4.0,
            "delta_aic_free_w_3p_corrected_minus_lcdm": strict_delta_corrected
            + 6.0,
            "delta_aic_standard_EDE3_plus_DMDE2_minus_lcdm": strict_delta_corrected
            + 10.0,
        },
        "conditional_growth_screen": {
            "source": "Qu et al. arXiv:2410.10808 compressed LCDM result S8=0.765+/-0.032",
            "model_consistent_likelihood_public": False,
            "delta_chi2_corrected_minus_lcdm": proxy_delta_corrected,
            "delta_aic_theory_fixed_w_2p_corrected_minus_lcdm": proxy_delta_corrected
            + 4.0,
            "best_grid_Gamma_DMDE": corrected["Gamma_DMDE"],
        },
        "decision": {
            "strictly_preferred_model_at_current_fixed_points": "fixed-shape axion EDE without dark drag",
            "conditional_corrected_candidate": "fixed-shape axion EDE + late elastic DM-DE drag, w0=-0.999, Gamma_DMDE=0.6",
            "corrected_candidate_status": "viable and falsifiable, but not AIC-preferred",
            "next_required_step": "profile common cosmological parameters and obtain/rebuild a model-consistent ACT/Planck-lensing x DESI-galaxy likelihood",
        },
    }
    output = EXPERIMENT / "results/model_revision_summary.json"
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
