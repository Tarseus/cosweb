#!/usr/bin/env python3
"""Profile official unWISE ACT nuisance parameters at a fixed cosmology."""

from __future__ import annotations

import argparse
import json

import numpy as np
from cobaya.model import get_model
from scipy.optimize import minimize

from experiments.cosmic_model_revision.run_unwise_solver_point import (
    EXPERIMENT,
    REPOSITORY,
    apply_profile_cosmology,
    build_info,
)


def posterior_record(posterior) -> dict:
    return {
        "logposterior": float(posterior.logpost),
        "loglike": float(np.sum(posterior.loglikes)),
        "logprior": float(np.sum(posterior.logpriors)),
        "data_chi2": float(-2.0 * np.sum(posterior.loglikes)),
        "minus2_logposterior": float(-2.0 * posterior.logpost),
        "logprior_components": np.asarray(posterior.logpriors).tolist(),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--cosmology", choices=("lcdm_profile", "ede_profile"), required=True
    )
    parser.add_argument(
        "--likelihood", choices=("xcorr", "three_x_two"), default="xcorr"
    )
    args = parser.parse_args()

    info = build_info(
        "axiclass",
        (REPOSITORY / "data/v1.0").resolve(),
        (EXPERIMENT / "results/unused_growth_profile").resolve(),
        likelihood=args.likelihood,
    )
    instruments = ("ACT",) if args.likelihood == "xcorr" else ("ACT", "Planck")
    free_nuisance = tuple(
        name
        for name in info["params"]
        if any(instrument in name for instrument in instruments)
        and "shift_cleft" not in name
    )
    fixed_start = {name: float(info["params"][name]) for name in free_nuisance}
    for name in free_nuisance:
        info["params"].pop(name)
    info = apply_profile_cosmology(info, args.cosmology)
    info.pop("sampler")
    info.pop("output")

    with get_model(info) as model:
        names = list(model.parameterization.sampled_params())
        if set(names) != set(free_nuisance):
            raise RuntimeError(f"Unexpected sampled parameters: {names}")
        x0 = np.asarray([fixed_start[name] for name in names])
        sampled_info = model.parameterization.sampled_params_info()
        scales = np.asarray([float(sampled_info[name]["proposal"]) for name in names])
        bounds_x = model.prior.bounds(confidence_for_unbounded=0.999999)
        bounds_y = [
            ((lower - center) / scale, (upper - center) / scale)
            for (lower, upper), center, scale in zip(bounds_x, x0, scales)
        ]

        def unpack(y: np.ndarray) -> dict[str, float]:
            x = x0 + scales * y
            return dict(zip(names, x))

        initial = model.logposterior(unpack(np.zeros_like(x0)))

        def objective(y: np.ndarray) -> float:
            value = model.logposterior(unpack(y)).logpost
            return 1.0e100 if not np.isfinite(value) else -float(value)

        fit = minimize(
            objective,
            np.zeros_like(x0),
            method="L-BFGS-B",
            bounds=bounds_y,
            options={"ftol": 1.0e-11, "gtol": 1.0e-6, "maxiter": 1000},
        )
        best_parameters = unpack(fit.x)
        best = model.logposterior(best_parameters)

    result = {
        "cosmology": args.cosmology,
        "likelihood": {
            "xcorr": "unWISExLens_lklh.XCorrACTPlanck v1.0.2/data v1.0",
            "three_x_two": "unWISExLens_lklh.ThreeXTwoACTPlanck v1.0.2/data v1.0",
        }[args.likelihood],
        "projection": {
            "use_linear_theory": True,
            "ell_gg": [100, 402],
            "ell_kg": [51, 402],
            "Nz": 64,
        },
        "free_nuisance": names,
        "initial": posterior_record(initial),
        "best_fit": posterior_record(best),
        "best_fit_parameters": best_parameters,
        "optimizer": {
            "method": "L-BFGS-B",
            "success": bool(fit.success),
            "message": str(fit.message),
            "nfev": int(fit.nfev),
            "nit": int(fit.nit),
            "projected_gradient_max": float(np.max(np.abs(fit.jac))),
        },
    }
    suffix = "" if args.likelihood == "xcorr" else "_three_x_two"
    output = (
        EXPERIMENT
        / f"results/unwise_growth_profile_{args.cosmology}{suffix}.json"
    )
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
