#!/usr/bin/env python3
"""Create the final, scope-limited model-comparison ledger."""

from __future__ import annotations

import json
from pathlib import Path

from scipy.stats import chi2, norm


HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"


def load(name: str) -> dict:
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def main() -> None:
    lcdm = load("integrated_joint_profile_lcdm.json")["final"]
    validation = load("integrated_joint_objective_validation.json")
    ede_validation = validation["models"]["ede"]
    shape = load("integrated_joint_ede_shape_scan.json")
    common = load("common_profile_comparison.json")["models"]["fixed_shape_1pEDE"]

    ede_q = float(shape["rows"][0]["comparison_objective"])
    lcdm_q = float(lcdm["comparison_objective"])
    delta_q = ede_q - lcdm_q
    ede_data_chi2 = float(-2 * sum(ede_validation["likelihood_loglikes"].values()))
    lcdm_data_chi2 = float(lcdm["data_chi2"])
    delta_data = ede_data_chi2 - lcdm_data_chi2
    p_naive = float(chi2.sf(-delta_data, 3))

    payload = {
        "scope": {
            "data": [
                "ACT DR6 CMB-lite TT/TE/EE ell=600..6500",
                "DESI DR2 BAO",
                "uncalibrated Pantheon+",
                "BBN omega_b prior",
                "tau prior",
                "official ACT+Planck x unWISE ThreeXTwo joint covariance",
            ],
            "shoes_used_in_fit": False,
            "growth_scales": "official conservative linear-scale configuration",
            "comparison": "profile likelihood at validated public-data points; not Bayesian evidence",
        },
        "validation": {
            "split_vs_integrated_max_abs_difference": validation[
                "maximum_absolute_split_vs_integrated_difference"
            ],
            "tolerance": validation["tolerance"],
            "pass": validation["pass"],
            "shape_center_lower_than_all_13_tested_neighbors": shape[
                "center_is_lower_than_all_neighbors"
            ],
        },
        "lcdm": {
            "comparison_objective": lcdm_q,
            "data_chi2": lcdm_data_chi2,
            "H0": lcdm["parameters"]["H0"],
            "Omega_m": lcdm["derived"]["Omega_m"],
            "S8": lcdm["derived"]["S8"],
        },
        "axion_ede_tested_point": {
            "comparison_objective": ede_q,
            "data_chi2": ede_data_chi2,
            "H0": common["parameters"]["H0"],
            "Omega_m": common["derived"]["Omega_m"],
            "S8": common["derived"]["S8"],
            "rd_mpc": common["derived"]["rd_mpc"],
            "fraction_axion_ac": common["parameters"]["f_ede"],
            "log10_axion_ac": shape["rows"][0]["log10_axion_ac"],
            "theta_i": shape["rows"][0]["theta_i"],
            "is_member_of_standard_3pEDE_parameter_space": True,
            "tested_objective_is_upper_bound_on_best_3pEDE_objective": True,
            "reported_improvement_is_lower_bound_on_best_3pEDE_improvement": True,
        },
        "model_comparison": {
            "delta_data_chi2_EDE_minus_LCDM": delta_data,
            "delta_official_prior_penalized_objective_EDE_minus_LCDM": delta_q,
            "delta_AIC_fixed_shape_1pEDE_using_data_only": delta_data + 2,
            "delta_AIC_standard_3pEDE_using_data_only_upper_bound": delta_data + 6,
            "delta_AIC_fixed_shape_1pEDE_with_official_nuisance_priors": delta_q + 2,
            "delta_AIC_standard_3pEDE_with_official_nuisance_priors_upper_bound": delta_q + 6,
            "naive_Wilks_p_for_3_extra_parameters_data_only": p_naive,
            "naive_two_sided_gaussian_equivalent_sigma": float(norm.isf(p_naive / 2)),
            "wilks_caveat": "Not calibrated: f_EDE=0 is a boundary and the two shape parameters are unidentified under LCDM.",
        },
        "decision": {
            "better_fit_on_this_dataset": True,
            "decisive_replacement_for_LCDM": False,
            "status": "promising bounded axion-EDE candidate; standard 3p model is an AIC tie, not a detection",
            "late_dark_drag_needed": False,
            "reason": "The raw likelihood improvement is about six units for three physical parameters; after the ordinary 3p AIC penalty it is approximately zero, while Bayesian evidence and independent predictive validation are absent.",
        },
        "software": {
            "AxiCLASS_commit": "ae9609e1f96ddebbb6cc8a46de94512514c68781",
            "unWISExLens_lklh_commit": "6302c30d9e70f8e4ff2d4a84a9977b4471705179",
            "Cobaya": "3.5.1",
            "SciPy": "1.13.1",
            "NumPy": "1.26.4",
        },
    }
    output = RESULTS / "integrated_joint_model_conclusion.json"
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
