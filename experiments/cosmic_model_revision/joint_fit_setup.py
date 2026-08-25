"""Shared construction of the overlap-safe joint cosmology fit."""

from __future__ import annotations

import json
import math

import numpy as np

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
COMMON_NAMES = (
    "H0",
    "omegabh2",
    "omegach2",
    "ln10_10_As",
    "ns",
    "tau_reio",
)
BOUNDS = {
    "H0": (64.0, 75.0),
    "omegabh2": (0.0205, 0.0245),
    "omegach2": (0.105, 0.145),
    "ln10_10_As": (2.85, 3.25),
    "ns": (0.93, 1.03),
    "tau_reio": (0.035, 0.090),
    "fraction_axion_ac": (0.001, 0.18),
    "log10_axion_ac": (-4.2, -3.0),
    "theta_i": (0.2, 3.1),
}
PROPOSALS = {
    "H0": 0.15,
    "omegabh2": 0.00010,
    "omegach2": 0.00050,
    "ln10_10_As": 0.010,
    "ns": 0.005,
    "tau_reio": 0.003,
    "fraction_axion_ac": 0.003,
    "log10_axion_ac": 0.025,
    "theta_i": 0.04,
}


def endpoint_parameters(model_name: str) -> dict[str, float]:
    comparison = json.loads(
        (RESULTS / "common_profile_comparison.json").read_text(encoding="utf-8")
    )["models"]
    key = "lcdm" if model_name == "lcdm" else "fixed_shape_1pEDE"
    source = comparison[key]["parameters"]
    result = {
        "H0": float(source["H0"]),
        "omegabh2": float(source["omega_b"]),
        "omegach2": float(source["omega_cdm"]),
        "ln10_10_As": float(source["ln10_10_As"]),
        "ns": float(source["n_s"]),
        "tau_reio": float(source["tau_reio"]),
    }
    if model_name in {"ede", "ede3"}:
        result["fraction_axion_ac"] = float(source["f_ede"])
    if model_name == "ede3":
        result.update({"log10_axion_ac": -3.549, "theta_i": 2.708})
    return result


def endpoint_nuisance(model_name: str) -> dict[str, float]:
    source_model = "ede" if model_name == "ede3" else model_name
    payload = json.loads(
        (
            RESULTS
            / f"unwise_growth_profile_{source_model}_profile_three_x_two.json"
        ).read_text(encoding="utf-8")
    )
    return {name: float(value) for name, value in payload["best_fit_parameters"].items()}


def sampled_parameter(value: float, name: str) -> dict:
    return {
        "prior": {"min": BOUNDS[name][0], "max": BOUNDS[name][1]},
        "ref": value,
        "proposal": PROPOSALS[name],
    }


def build_joint_info(model_name: str) -> tuple[dict, tuple[str, ...], tuple[str, ...]]:
    if model_name not in {"lcdm", "ede", "ede3"}:
        raise ValueError(model_name)
    cosmology = "ede_profile" if model_name == "ede3" else f"{model_name}_profile"
    info = build_info(
        "axiclass",
        (REPOSITORY / "data/v1.0").resolve(),
        (RESULTS / "unused_integrated_profile").resolve(),
        likelihood="three_x_two",
    )
    info["likelihood"][CUSTOM_LIKELIHOOD] = {
        "data_file": str(
            (EXPERIMENT / "data/v1.0/act_dr6_cmb_lite_ell600_6500.npz").resolve()
        )
    }
    nuisance = endpoint_nuisance(model_name)
    for name in nuisance:
        info["params"].pop(name)
    info = apply_profile_cosmology(info, cosmology)

    start = endpoint_parameters(model_name)
    for name in ("H0", "omegabh2", "omegach2", "ns"):
        info["params"][name] = sampled_parameter(start[name], name)
    info["params"].pop("As")
    info["params"]["ln10_10_As"] = sampled_parameter(
        start["ln10_10_As"], "ln10_10_As"
    )
    info["params"]["As"] = {
        "value": lambda ln10_10_As: math.exp(ln10_10_As) / 1.0e10
    }
    classy_extra = info["theory"]["classy"]["extra_args"]
    classy_extra.pop("tau_reio")
    info["params"]["tau_reio"] = sampled_parameter(
        start["tau_reio"], "tau_reio"
    )
    cosmology_names = list(COMMON_NAMES)
    classy_inputs = ["H0", "As", "ns", "omegabh2", "omegach2", "tau_reio"]
    if model_name in {"ede", "ede3"}:
        classy_extra.pop("fraction_axion_ac")
        info["params"]["fraction_axion_ac"] = sampled_parameter(
            start["fraction_axion_ac"], "fraction_axion_ac"
        )
        cosmology_names.append("fraction_axion_ac")
        classy_inputs.append("fraction_axion_ac")
    if model_name == "ede3":
        classy_options = info["theory"].pop("classy")
        classy_extra = classy_options["extra_args"]
        classy_extra.pop("log10_axion_ac")
        classy_extra.pop("scf_parameters")
        for name in ("log10_axion_ac", "theta_i"):
            info["params"][name] = sampled_parameter(start[name], name)
            cosmology_names.append(name)
            classy_inputs.append(name)
        classy_options["input_params"] = classy_inputs
        info["theory"][
            "experiments.cosmic_model_revision.axion_ede_classy.AxionEDEClassy"
        ] = classy_options
    else:
        info["theory"]["classy"]["input_params"] = classy_inputs
    info["params"]["sigma8"] = {"derived": True}
    info.pop("sampler")
    info.pop("output")
    return info, tuple(cosmology_names), tuple(nuisance)


def starting_point(model_name: str) -> dict[str, float]:
    point = endpoint_parameters(model_name) | endpoint_nuisance(model_name)
    if model_name == "ede3":
        fixed_profile = RESULTS / "integrated_joint_profile_ede.json"
        if fixed_profile.exists():
            payload = json.loads(fixed_profile.read_text(encoding="utf-8"))
            point.update(
                {
                    name: float(value)
                    for name, value in payload.get("best_parameters", {}).items()
                    if name in point
                }
            )
    return point
