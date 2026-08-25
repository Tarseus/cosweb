#!/usr/bin/env python3
"""Validate the single-process joint objective against the split endpoint runs."""

from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
from cobaya.model import get_model


WORKSPACE = Path(__file__).resolve().parents[2]
if str(WORKSPACE) not in sys.path:
    sys.path.insert(0, str(WORKSPACE))

from experiments.cosmic_model_revision.run_unwise_solver_point import (
    EXPERIMENT,
    REPOSITORY,
    apply_profile_cosmology,
    build_info,
)


RESULTS = EXPERIMENT / "results"
CUSTOM_LIKELIHOOD = (
    "experiments.cosmic_model_revision.joint_primary_likelihood.JointPrimaryLite"
)


def endpoint(model_name: str) -> dict:
    cosmology = f"{model_name}_profile"
    info = build_info(
        "axiclass",
        (REPOSITORY / "data/v1.0").resolve(),
        (RESULTS / "unused_integrated_validation").resolve(),
        likelihood="three_x_two",
    )
    info["likelihood"][CUSTOM_LIKELIHOOD] = {
        "data_file": str(
            (EXPERIMENT / "data/v1.0/act_dr6_cmb_lite_ell600_6500.npz").resolve()
        )
    }
    nuisance_profile = json.loads(
        (
            RESULTS
            / f"unwise_growth_profile_{cosmology}_three_x_two.json"
        ).read_text(encoding="utf-8")
    )
    free_nuisance = tuple(nuisance_profile["free_nuisance"])
    for name in free_nuisance:
        info["params"].pop(name)
    info = apply_profile_cosmology(info, cosmology)
    tau = float(info["theory"]["classy"]["extra_args"].pop("tau_reio"))
    info["params"]["tau_reio"] = tau
    # These parameters are consumed by both the primary likelihood and CLASS.
    # Explicit dual assignment prevents Cobaya from assigning them only to the
    # first component that declares the requirement.
    info["theory"]["classy"]["input_params"] = [
        "H0",
        "As",
        "ns",
        "omegabh2",
        "omegach2",
        "tau_reio",
    ]
    info.pop("sampler")
    info.pop("output")

    with get_model(info) as model:
        if set(model.parameterization.sampled_params()) != set(free_nuisance):
            raise RuntimeError(
                f"Validation point has unexpected sampled parameters: "
                f"{model.parameterization.sampled_params()}"
            )
        posterior = model.logposterior(nuisance_profile["best_fit_parameters"])
        likelihood_names = list(model.likelihood)
        loglikes = dict(zip(likelihood_names, map(float, posterior.loglikes)))
        primary = dict(model.likelihood[CUSTOM_LIKELIHOOD].last_components)
        theory_parameters = {
            key: value.item() if isinstance(value, np.generic) else value
            for key, value in model.theory["classy"].classy.pars.items()
        }

    primary_path = json.loads(
        (RESULTS / f"primary_path_lambda_{'0p000' if model_name == 'lcdm' else '1p000'}.json").read_text(
            encoding="utf-8"
        )
    )
    expected_primary = float(
        primary_path["primary_without_overlapping_lensing_chi2_offset"]
    )
    expected = expected_primary + float(
        nuisance_profile["best_fit"]["minus2_logposterior"]
    )
    actual = float(-2.0 * posterior.logpost)
    return {
        "model": model_name,
        "actual_minus2_logposterior": actual,
        "expected_split_minus2_logposterior": expected,
        "difference": actual - expected,
        "primary_components": primary,
        "expected_primary_without_lensing": expected_primary,
        "likelihood_loglikes": loglikes,
        "logprior": float(np.sum(posterior.logpriors)),
        "theory_parameters": theory_parameters,
    }


def main() -> None:
    models = {name: endpoint(name) for name in ("lcdm", "ede")}
    maximum = max(abs(item["difference"]) for item in models.values())
    result = {
        "models": models,
        "maximum_absolute_split_vs_integrated_difference": maximum,
        "tolerance": 0.02,
        "pass": maximum < 0.02,
    }
    output = RESULTS / "integrated_joint_objective_validation.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    if not result["pass"]:
        raise SystemExit("Integrated objective did not reproduce split endpoints")


if __name__ == "__main__":
    main()
