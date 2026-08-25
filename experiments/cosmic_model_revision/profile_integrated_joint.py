#!/usr/bin/env python3
"""Alternating full-parameter profile of the integrated joint likelihood."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
from cobaya.model import get_model
from scipy.optimize import minimize


WORKSPACE = Path(__file__).resolve().parents[2]
if str(WORKSPACE) not in sys.path:
    sys.path.insert(0, str(WORKSPACE))

from experiments.cosmic_model_revision.joint_fit_setup import (
    COMMON_NAMES,
    CUSTOM_LIKELIHOOD,
    EXPERIMENT,
    build_joint_info,
    starting_point,
)


RESULTS = EXPERIMENT / "results"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("model", choices=("lcdm", "ede", "ede3"))
    parser.add_argument("--cycles", type=int, default=3)
    parser.add_argument("--cosmology-maxiter", type=int, default=35)
    parser.add_argument("--cosmology-maxfun", type=int, default=300)
    parser.add_argument("--nuisance-maxiter", type=int, default=600)
    parser.add_argument("--nuisance-maxfun", type=int, default=2000)
    parser.add_argument("--shape-maxiter", type=int, default=30)
    parser.add_argument("--shape-maxfun", type=int, default=240)
    parser.add_argument("--nuisance-first", action="store_true")
    parser.add_argument("--restart", action="store_true")
    args = parser.parse_args()

    info, cosmology_names, nuisance_names = build_joint_info(args.model)
    current = starting_point(args.model)
    output = RESULTS / f"integrated_joint_profile_{args.model}.json"
    best_checkpoint = RESULTS / f"integrated_joint_profile_{args.model}_best.json"
    if args.restart and output.exists():
        current.update(json.loads(output.read_text(encoding="utf-8"))["best_parameters"])
    if args.restart and best_checkpoint.exists():
        current.update(
            json.loads(best_checkpoint.read_text(encoding="utf-8"))["parameters"]
        )

    started = time.time()
    history: list[dict] = []
    calls = 0
    best_logpost = -np.inf
    best_parameters = dict(current)

    with get_model(info) as model:
        sampled_names = list(model.parameterization.sampled_params())
        if set(sampled_names) != set(cosmology_names) | set(nuisance_names):
            raise RuntimeError(f"Unexpected sampled parameters: {sampled_names}")
        sampled_info = model.parameterization.sampled_params_info()
        proposal = {
            name: float(sampled_info[name]["proposal"]) for name in sampled_names
        }
        bounds = dict(zip(sampled_names, model.prior.bounds(0.999999)))

        def evaluate(parameters: dict[str, float]):
            nonlocal calls, best_logpost, best_parameters
            calls += 1
            posterior = model.logposterior(parameters)
            if np.isfinite(posterior.logpost) and posterior.logpost > best_logpost:
                best_logpost = float(posterior.logpost)
                best_parameters = dict(parameters)
                best_checkpoint.write_text(
                    json.dumps(
                        {
                            "model": args.model,
                            "calls": calls,
                            "logposterior": best_logpost,
                            "parameters": best_parameters,
                        },
                        indent=2,
                    )
                    + "\n",
                    encoding="utf-8",
                )
                print(
                    f"best call={calls} -2logpost={-2*best_logpost:.6f} "
                    f"H0={parameters['H0']:.5f} "
                    + (
                        f"fEDE={parameters['fraction_axion_ac']:.5f} "
                        if args.model in {"ede", "ede3"}
                        else ""
                    ),
                    flush=True,
                )
            elif calls % 25 == 0:
                print(f"call={calls} current_best={-2*best_logpost:.6f}", flush=True)
            return posterior

        def record(stage: str, parameters: dict[str, float], optimizer=None) -> dict:
            posterior = evaluate(parameters)
            primary = dict(model.likelihood[CUSTOM_LIKELIHOOD].last_components)
            logpriors = np.asarray(posterior.logpriors, dtype=float)
            cosmology_uniform_log_density = float(
                sum(
                    -np.log(bounds[name][1] - bounds[name][0])
                    for name in cosmology_names
                )
            )
            nuisance_logprior = float(
                np.sum(logpriors) - cosmology_uniform_log_density
            )
            omega_m = primary["Omega_m"]
            derived_values = dict(
                zip(model.parameterization.derived_params(), posterior.derived)
            )
            sigma8 = float(derived_values["sigma8"])
            item = {
                "stage": stage,
                "parameters": dict(parameters),
                "logposterior": float(posterior.logpost),
                "loglike": float(np.sum(posterior.loglikes)),
                "logprior_components": logpriors.tolist(),
                "data_chi2": float(-2.0 * np.sum(posterior.loglikes)),
                "cosmology_uniform_log_density_removed": cosmology_uniform_log_density,
                "nuisance_logprior": nuisance_logprior,
                "nuisance_prior_penalty": -2.0 * nuisance_logprior,
                "comparison_objective": float(
                    -2.0 * (np.sum(posterior.loglikes) + nuisance_logprior)
                ),
                "primary_components": primary,
                "derived": {
                    "Omega_m": omega_m,
                    "sigma8": sigma8,
                    "S8": sigma8 * np.sqrt(omega_m / 0.3),
                },
            }
            if optimizer is not None:
                item["optimizer"] = {
                    "success": bool(optimizer.success),
                    "message": str(optimizer.message),
                    "nfev": int(optimizer.nfev),
                    "nit": int(optimizer.nit),
                    "projected_gradient_max": float(np.max(np.abs(optimizer.jac))),
                }
            history.append(item)
            payload = {
                "model": args.model,
                "cosmology_parameters": list(cosmology_names),
                "nuisance_parameters": list(nuisance_names),
                "cycles_requested": args.cycles,
                "calls": calls,
                "elapsed_seconds": time.time() - started,
                "best_parameters": best_parameters,
                "history": history,
            }
            output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            return item

        record("initial", current)
        for cycle in range(1, args.cycles + 1):
            blocks = (
                [
                    ("shape", tuple(name for name in cosmology_names if name not in COMMON_NAMES)),
                    ("cosmology", COMMON_NAMES),
                    ("nuisance", nuisance_names),
                ]
                if args.model == "ede3"
                else [
                    ("cosmology", cosmology_names),
                    ("nuisance", nuisance_names),
                ]
            )
            if args.nuisance_first:
                blocks.reverse()
            for block_name, names in blocks:
                center = np.asarray([current[name] for name in names])
                scales = np.asarray([proposal[name] for name in names])
                block_bounds = [
                    (
                        (bounds[name][0] - current[name]) / proposal[name],
                        (bounds[name][1] - current[name]) / proposal[name],
                    )
                    for name in names
                ]

                def unpack(y: np.ndarray) -> dict[str, float]:
                    result = dict(current)
                    result.update(dict(zip(names, center + scales * y)))
                    return result

                def objective(y: np.ndarray) -> float:
                    posterior = evaluate(unpack(y))
                    return (
                        1.0e100
                        if not np.isfinite(posterior.logpost)
                        else -float(posterior.logpost)
                    )

                options = (
                    {
                        "ftol": 2.0e-7,
                        "gtol": 2.0e-2,
                        "eps": 0.02,
                        "maxiter": args.cosmology_maxiter,
                        "maxfun": args.cosmology_maxfun,
                    }
                    if block_name == "cosmology"
                    else {
                        "ftol": 2.0e-7,
                        "gtol": 1.0e-2,
                        "eps": 0.02,
                        "maxiter": args.shape_maxiter,
                        "maxfun": args.shape_maxfun,
                    }
                    if block_name == "shape"
                    else {
                        "ftol": 1.0e-8,
                        "gtol": 1.0e-4,
                        "maxiter": args.nuisance_maxiter,
                        "maxfun": args.nuisance_maxfun,
                    }
                )
                fit = minimize(
                    objective,
                    np.zeros(len(names)),
                    method="L-BFGS-B",
                    bounds=block_bounds,
                    options=options,
                )
                candidate = unpack(fit.x)
                candidate_posterior = evaluate(candidate)
                current_posterior = evaluate(current)
                if candidate_posterior.logpost >= current_posterior.logpost:
                    current = candidate
                item = record(f"cycle_{cycle}_{block_name}", current, fit)
                print(
                    f"completed {item['stage']} objective={item['comparison_objective']:.6f}",
                    flush=True,
                )

        final = record("final", best_parameters)
        payload = json.loads(output.read_text(encoding="utf-8"))
        payload.update(
            {
                "best_parameters": best_parameters,
                "final": final,
                "calls": calls,
                "elapsed_seconds": time.time() - started,
                "converged_blockwise": (
                    len(history) >= 5
                    and abs(
                        history[-2]["comparison_objective"]
                        - history[-4]["comparison_objective"]
                    )
                    < 0.05
                ),
            }
        )
        output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
