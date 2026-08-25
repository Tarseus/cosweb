#!/usr/bin/env python3
"""Check nonlinear CMB-lensing sensitivity at the linear-profile nuisance point."""

from __future__ import annotations

import argparse
import json

import numpy as np
from cobaya.model import get_model

from experiments.cosmic_model_revision.run_unwise_solver_point import (
    EXPERIMENT,
    REPOSITORY,
    apply_profile_cosmology,
    build_info,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--cosmology", choices=("lcdm_profile", "ede_profile"), required=True
    )
    args = parser.parse_args()

    profile_path = (
        EXPERIMENT
        / f"results/unwise_growth_profile_{args.cosmology}_three_x_two.json"
    )
    linear_profile = json.loads(profile_path.read_text(encoding="utf-8"))
    info = build_info(
        "axiclass",
        (REPOSITORY / "data/v1.0").resolve(),
        (EXPERIMENT / "results/unused_hmcode_sensitivity").resolve(),
        likelihood="three_x_two",
    )
    info = apply_profile_cosmology(info, args.cosmology)
    info["theory"]["classy"]["extra_args"]["non_linear"] = "hmcode"
    info["params"].update(linear_profile["best_fit_parameters"])
    info.pop("sampler")
    info.pop("output")

    with get_model(info) as model:
        posterior = model.logposterior({})
    result = {
        "cosmology": args.cosmology,
        "nonlinear_CMB_lensing": "AxiCLASS HMcode",
        "galaxy_projection": "still linear-only",
        "nuisance_point": "best fit from the corresponding linear-lensing 3x2pt profile",
        "comparison_rule": "Use data_chi2 for the HMcode sensitivity comparison. The nuisance parameters are fixed here, so Cobaya omits their one-dimensional sampled-prior normalization from logprior.",
        "logposterior": float(posterior.logpost),
        "loglike": float(np.sum(posterior.loglikes)),
        "logprior": float(np.sum(posterior.logpriors)),
        "data_chi2": float(-2.0 * np.sum(posterior.loglikes)),
        "minus2_logposterior": float(-2.0 * posterior.logpost),
    }
    output = (
        EXPERIMENT
        / f"results/unwise_three_x_two_hmcode_{args.cosmology}.json"
    )
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
