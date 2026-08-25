#!/usr/bin/env python3
"""Profile the official joint 3x2pt likelihood along the LCDM--EDE path.

The path linearly interpolates the six common cosmological parameters between
their independently profiled primary-data optima.  For lambda > 0 it also sets
f_EDE = lambda * f_EDE,best at the fixed EDE shape.  At every requested point
all 28 ACT/Planck unWISE nuisance parameters are re-profiled.

This is deliberately a one-dimensional diagnostic, not a replacement for a
full joint posterior.  It tests whether the overlap-safe combined objective
has an interior preference for non-zero EDE rather than merely comparing two
post-hoc endpoints.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from cobaya.model import get_model
from scipy.optimize import minimize

WORKSPACE = Path(__file__).resolve().parents[2]
if str(WORKSPACE) not in sys.path:
    sys.path.insert(0, str(WORKSPACE))

from experiments.cosmic_model_revision.profile_unwise_growth import posterior_record
from experiments.cosmic_model_revision.run_unwise_solver_point import (
    EXPERIMENT,
    REPOSITORY,
    build_info,
)


RESULTS = EXPERIMENT / "results"
COMPARISON = RESULTS / "common_profile_comparison.json"
COMMON_NAMES = ["H0", "omega_b", "omega_cdm", "ln10_10_As", "n_s", "tau_reio"]
ENDPOINT_FILES = {
    "lcdm": RESULTS / "unwise_growth_profile_lcdm_profile_three_x_two.json",
    "ede": RESULTS / "unwise_growth_profile_ede_profile_three_x_two.json",
}


def path_parameters(path_lambda: float) -> tuple[str, dict[str, float]]:
    comparison = json.loads(COMPARISON.read_text(encoding="utf-8"))["models"]
    lcdm = comparison["lcdm"]["parameters"]
    ede = comparison["fixed_shape_1pEDE"]["parameters"]
    parameters = {
        name: float(lcdm[name] + path_lambda * (ede[name] - lcdm[name]))
        for name in COMMON_NAMES
    }
    if path_lambda > 0.0:
        parameters["f_ede"] = float(path_lambda * ede["f_ede"])
        return "ede", parameters
    return "lcdm", parameters


def apply_path_cosmology(
    info: dict, model_name: str, parameters: dict[str, float]
) -> dict:
    info["params"].update(
        {
            "H0": parameters["H0"],
            "As": math.exp(parameters["ln10_10_As"]) / 1.0e10,
            "ns": parameters["n_s"],
            "omegabh2": parameters["omega_b"],
            "omegach2": parameters["omega_cdm"],
        }
    )
    classy = info["theory"]["classy"]["extra_args"]
    classy.update(
        {
            "YHe": 0.2454,
            "recombination": "HyRec",
            "tau_reio": parameters["tau_reio"],
        }
    )
    if model_name == "ede":
        classy.update(
            {
                "background_Nloga": 200000,
                "scf_potential": "axion",
                "n_axion": 3,
                "log10_axion_ac": -3.549,
                "fraction_axion_ac": parameters["f_ede"],
                "scf_parameters": "2.708,0.0",
                "scf_evolve_as_fluid": "no",
                "scf_evolve_like_axionCAMB": "no",
                "do_shooting": "yes",
                "do_shooting_scf": "yes",
                "scf_has_perturbations": "yes",
                "attractor_ic_scf": "no",
                "loop_over_background_for_closure_relation": "yes",
                "include_scf_in_delta_m": "yes",
                "include_scf_in_delta_cb": "yes",
                "tol_shooting_deltax": 1.0e-4,
                "tol_shooting_deltaF": 1.0e-4,
            }
        )
    return info


def endpoint_nuisance(path_lambda: float) -> dict[str, float]:
    lcdm = json.loads(ENDPOINT_FILES["lcdm"].read_text(encoding="utf-8"))[
        "best_fit_parameters"
    ]
    ede = json.loads(ENDPOINT_FILES["ede"].read_text(encoding="utf-8"))[
        "best_fit_parameters"
    ]
    weight = min(max(path_lambda, 0.0), 1.0)
    return {
        name: float(lcdm[name] + weight * (ede[name] - lcdm[name])) for name in lcdm
    }


def result_path(path_lambda: float) -> Path:
    label = f"{path_lambda:.3f}".replace("-", "m").replace(".", "p")
    return RESULTS / f"unwise_joint_path_lambda_{label}.json"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("path_lambda", type=float)
    parser.add_argument("--maxiter", type=int, default=700)
    parser.add_argument("--ftol", type=float, default=1.0e-11)
    parser.add_argument("--gtol", type=float, default=1.0e-6)
    parser.add_argument("--start-file", type=Path)
    args = parser.parse_args()
    if not 0.0 < args.path_lambda <= 1.5:
        parser.error("path_lambda must be in (0, 1.5]")

    model_name, parameters = path_parameters(args.path_lambda)
    info = build_info(
        "axiclass",
        (REPOSITORY / "data/v1.0").resolve(),
        (RESULTS / "unused_joint_path").resolve(),
        likelihood="three_x_two",
    )
    free_nuisance = tuple(
        name
        for name in info["params"]
        if any(instrument in name for instrument in ("ACT", "Planck"))
        and "shift_cleft" not in name
    )
    for name in free_nuisance:
        info["params"].pop(name)
    info = apply_path_cosmology(info, model_name, parameters)
    info.pop("sampler")
    info.pop("output")

    start = endpoint_nuisance(args.path_lambda)
    if args.start_file:
        supplied = json.loads(args.start_file.read_text(encoding="utf-8"))
        start.update(supplied.get("best_fit_parameters", supplied))

    with get_model(info) as model:
        names = list(model.parameterization.sampled_params())
        if set(names) != set(free_nuisance):
            raise RuntimeError(f"Unexpected sampled parameters: {names}")
        x0 = np.asarray([start[name] for name in names])
        sampled_info = model.parameterization.sampled_params_info()
        scales = np.asarray([float(sampled_info[name]["proposal"]) for name in names])
        bounds_x = model.prior.bounds(confidence_for_unbounded=0.999999)
        bounds_y = [
            ((lower - center) / scale, (upper - center) / scale)
            for (lower, upper), center, scale in zip(bounds_x, x0, scales)
        ]

        def unpack(y: np.ndarray) -> dict[str, float]:
            return dict(zip(names, x0 + scales * y))

        initial = model.logposterior(unpack(np.zeros_like(x0)))

        def objective(y: np.ndarray) -> float:
            value = model.logposterior(unpack(y)).logpost
            return 1.0e100 if not np.isfinite(value) else -float(value)

        fit = minimize(
            objective,
            np.zeros_like(x0),
            method="L-BFGS-B",
            bounds=bounds_y,
            options={"ftol": args.ftol, "gtol": args.gtol, "maxiter": args.maxiter},
        )
        best_parameters = unpack(fit.x)
        best = model.logposterior(best_parameters)

    best_record = posterior_record(best)
    result = {
        "path_definition": {
            "lambda_0": "independent LCDM primary-data profile optimum",
            "lambda_1": "independent fixed-shape 1pEDE primary-data profile optimum",
            "interpolation": "linear in all six common parameters and f_EDE=lambda*f_EDE(lambda=1)",
        },
        "path_lambda": args.path_lambda,
        "model": model_name,
        "cosmological_parameters": parameters,
        "joint_three_x_two": {
            "likelihood": "unWISExLens_lklh.ThreeXTwoACTPlanck v1.0.2/data v1.0",
            "initial": posterior_record(initial),
            "best_fit": best_record,
        },
        "free_nuisance": names,
        "best_fit_parameters": best_parameters,
        "optimizer": {
            "method": "L-BFGS-B",
            "success": bool(fit.success),
            "message": str(fit.message),
            "nfev": int(fit.nfev),
            "nit": int(fit.nit),
            "projected_gradient_max": float(np.max(np.abs(fit.jac))),
            "ftol": args.ftol,
            "gtol": args.gtol,
            "maxiter": args.maxiter,
        },
        "scope": "one-dimensional path diagnostic; not a full cosmological re-profile or Bayesian evidence",
    }
    output = result_path(args.path_lambda)
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
