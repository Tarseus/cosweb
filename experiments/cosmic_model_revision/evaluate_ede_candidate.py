#!/usr/bin/env python3
"""Reproducible fixed-point falsification checks for axion EDE.

The points come from primary-source analyses that did not use SH0ES. This
script deliberately does not call them a global fit to our reduced likelihood.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parent
WORKSPACE = EXPERIMENT.parents[1]
if str(WORKSPACE) not in sys.path:
    sys.path.insert(0, str(WORKSPACE))

from experiments.cosmic_model_revision.evaluate_act_lite import (
    load_class_spectra,
    load_likelihood,
    profile_chi2,
)
from experiments.cosmic_model_revision.scan_varying_me import (
    LowZLikelihood,
    rd_from_outputs,
)


OMEGA_NU = 0.06 / 93.14
SHOES_H0 = 73.04281910199185
SHOES_SIGMA = 1.007147851338456
BBN_OMEGA_B = 0.02218
BBN_SIGMA = 0.00055

MODELS = {
    "lcdm_pact_lb2_mean": {
        "H0": 68.43,
        "omega_b": 0.02258,
        "omega_cdm": 0.1174,
        "source": "ACT DR6 arXiv:2503.14452v2 Table 5 P-ACT-LB2 posterior mean",
    },
    "ede_pact_lbs_map": {
        "H0": 70.98,
        "omega_b": 0.02273,
        "omega_cdm": 0.1272,
        "f_ede": 0.0902,
        "log10_zc": 3.549,
        "theta_i": 2.708,
        "source": "Poulin et al. arXiv:2505.08051v2 Table 1 P-ACT-LBS no-SH0ES MAP",
    },
}

GROWTH_REFERENCES = {
    "act_planck_cmb_lensing_plus_bao": {
        "S8": 0.831,
        "sigma": 0.023,
        "source": "Madhavacheril et al. arXiv:2304.05203",
    },
    "act_planck_lensing_x_desi_galaxies_linear": {
        "S8": 0.765,
        "sigma": 0.032,
        "source": "Qu et al. arXiv:2410.10808",
    },
}


def sigma8_from_pk(path: Path) -> float:
    """Integrate CLASS P(k,z=0) with an 8 Mpc/h top-hat window."""
    k, power = np.loadtxt(path, unpack=True)
    x = 8.0 * k
    window = 3.0 * (np.sin(x) - x * np.cos(x)) / x**3
    variance = np.trapezoid(k**3 * power * window**2, x=np.log(k)) / (
        2.0 * np.pi**2
    )
    return float(np.sqrt(variance))


def main() -> None:
    metadata, vector, inverse = load_likelihood(
        EXPERIMENT / "data/v1.0/dr6_data_cmbonly.fits"
    )
    lowz = LowZLikelihood()
    output_dir = EXPERIMENT / "results/axiclass"
    results: dict[str, dict] = {}

    for name, parameters in MODELS.items():
        spectra = load_class_spectra(output_dir / f"{name}__cl_lensed.dat")
        act = profile_chi2(metadata, vector, inverse, spectra)
        rd = rd_from_outputs(output_dir / f"{name}_")
        h = parameters["H0"] / 100.0
        omega_m = (
            parameters["omega_b"] + parameters["omega_cdm"] + OMEGA_NU
        ) / h**2
        lowz_chi2 = lowz.chi2(omega_m, parameters["H0"] * rd)
        sigma8 = sigma8_from_pk(output_dir / f"{name}__pk.dat")
        s8 = sigma8 * math.sqrt(omega_m / 0.3)
        bbn_chi2 = ((parameters["omega_b"] - BBN_OMEGA_B) / BBN_SIGMA) ** 2
        results[name] = {
            **parameters,
            "rd_mpc": rd,
            "H0_rd_km_s": parameters["H0"] * rd,
            "Omega_m": omega_m,
            "sigma8": sigma8,
            "S8": s8,
            "act_chi2": act["chi2"],
            "act_A": act["A_act"],
            "act_P": act["P_act"],
            "lowz_chi2": lowz_chi2,
            "lowz_delta_chi2_from_free_flat_lcdm_min": lowz_chi2
            - lowz.reference_minimum,
            "bbn_chi2": bbn_chi2,
            "reduced_joint_offset": act["chi2"]
            + lowz_chi2
            - lowz.reference_minimum
            + bbn_chi2,
            "growth_reference_residuals_sigma_fixed_point": {
                key: abs(s8 - item["S8"]) / item["sigma"]
                for key, item in GROWTH_REFERENCES.items()
            },
        }

    baseline = results["lcdm_pact_lb2_mean"]
    ede = results["ede_pact_lbs_map"]
    delta_chi2 = ede["reduced_joint_offset"] - baseline["reduced_joint_offset"]
    profile_h0 = 71.0
    profile_h0_sigma = 1.1
    payload = {
        "axiCLASS_commit": subprocess.check_output(
            [
                "git",
                "-C",
                str(WORKSPACE / "repositories/AxiCLASS"),
                "rev-parse",
                "HEAD",
            ],
            text=True,
        ).strip(),
        "shoes_used_in_fit": False,
        "likelihood_scope": [
            "ACT DR6 CMB-only lite TT/TE/EE, 600<=ell<=6500",
            "DESI DR2 BAO",
            "uncalibrated Pantheon+",
            "DESI DR2 standard-BBN omega_b Gaussian prior",
        ],
        "models": results,
        "comparison": {
            "delta_chi2_ede_minus_lcdm": delta_chi2,
            "delta_aic_if_fixed_shape_1pEDE": delta_chi2 + 2.0,
            "delta_aic_for_standard_3pEDE": delta_chi2 + 6.0,
            "published_full_PACT_LBS_delta_chi2_3pEDE": -7.0,
            "published_full_PACT_LBS_delta_aic_3pEDE": -1.0,
        },
        "held_out_SH0ES_prediction_from_published_profile": {
            "H0": profile_h0,
            "H0_sigma": profile_h0_sigma,
            "tension_sigma": abs(profile_h0 - SHOES_H0)
            / math.hypot(profile_h0_sigma, SHOES_SIGMA),
        },
        "growth_references": GROWTH_REFERENCES,
        "bbn_prior": {
            "omega_b": BBN_OMEGA_B,
            "sigma": BBN_SIGMA,
            "source": "DESI DR2 arXiv:2503.14738v3 Eq. 14",
        },
        "fixed_point_not_global_local_fit": True,
        "missing_before_acceptance": [
            "local common-parameter profile for both models",
            "Planck-cut low-ell primary CMB likelihood",
            "ACT+Planck CMB-lensing likelihood",
            "a growth-safe mechanism or a demonstrated acceptable joint growth fit",
        ],
    }
    output = EXPERIMENT / "results/ede_candidate_fixed_points.json"
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
