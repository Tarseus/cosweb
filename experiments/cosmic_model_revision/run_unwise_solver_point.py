#!/usr/bin/env python3
"""Evaluate the same official unWISE cross-correlation point with CAMB or AxiCLASS."""

from __future__ import annotations

import argparse
import inspect
import json
import math
import os
from pathlib import Path


WORKSPACE = Path(__file__).resolve().parents[2]
EXPERIMENT = Path(__file__).resolve().parent
REPOSITORY = WORKSPACE / "repositories/unWISExLens_lklh"
CACHE = EXPERIMENT / "results/unwise_smoke_cache"
for name, directory in {
    "XDG_CONFIG_HOME": CACHE / "xdg_config",
    "XDG_CACHE_HOME": CACHE / "xdg_cache",
    "MPLCONFIGDIR": CACHE / "matplotlib",
}.items():
    directory.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault(name, str(directory))

import scipy.integrate as integrate

if not hasattr(integrate, "cumtrapz"):
    integrate.cumtrapz = integrate.cumulative_trapezoid

from cobaya.run import run
from cobaya.yaml import yaml_load_file


PROFILE_RESULTS = EXPERIMENT / "results/common_profile_comparison.json"


def apply_profile_cosmology(info: dict, cosmology: str) -> dict:
    """Replace the official test cosmology by a common-profile fixed point."""
    if cosmology == "test":
        return info
    key = {"lcdm_profile": "lcdm", "ede_profile": "fixed_shape_1pEDE"}[
        cosmology
    ]
    profile = json.loads(PROFILE_RESULTS.read_text(encoding="utf-8"))["models"][key]
    parameters = profile["parameters"]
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
    if cosmology == "ede_profile":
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


def build_info(
    solver: str, data_base: Path, output: Path, likelihood: str = "xcorr"
) -> dict:
    info = yaml_load_file(str(REPOSITORY / "test_unWISExLens_lklh.yaml"))
    theory_options = {
        "data_base_path": str(data_base),
        "use_linear_theory": True,
        "use_cleft": False,
        "use_free_cleft_model": False,
        # AxiCLASS' legacy input parser overflows on the 256-entry z_pk string.
        # CLASS controls its internal time sampling separately; 64 requested
        # nodes safely cover the projection range and are cross-checked below.
        "Nz": 64,
    }
    likelihood_class = {
        "xcorr": "unWISExLens_lklh.XCorrACTPlanck",
        "three_x_two": "unWISExLens_lklh.ThreeXTwoACTPlanck",
    }[likelihood]
    info["likelihood"] = {
        likelihood_class: {
            "data_base_path": str(data_base),
            "shift_cleft_b2": False,
            "shift_cleft_bs": False,
        }
    }

    # These test-file derived quantities are irrelevant to the fixed-point
    # likelihood comparison and contain the CAMB-only total-mnu convention.
    for name in ("OmegaM", "sigma8", "S8"):
        info["params"].pop(name, None)

    if solver == "camb":
        import camb

        extra_args = {"NonLinear": "NonLinear_none"}
        set_for_lmax_args = inspect.signature(
            camb.CAMBparams.set_for_lmax
        ).parameters
        if "lens_output_margin" in set_for_lmax_args:
            extra_args["lens_output_margin"] = 0
        info["theory"] = {
            "camb": {"extra_args": extra_args},
            "unWISExLens_lklh.unWISExLensTheory": theory_options,
        }
    else:
        info["params"].pop("nnu", None)
        info["params"].pop("mnu", None)
        info["theory"] = {
            "classy": {
                "path": "global",
                "use_renames": True,
                "extra_args": {
                    "N_ur": 2.0328,
                    "N_ncdm": 1,
                    "m_ncdm": 0.06,
                    "T_ncdm": 0.71611,
                    "non_linear": "none",
                },
            },
            "experiments.cosmic_model_revision.unwise_axiclass_adapter.AxiCLASSUnWISETheory": theory_options,
        }
        if likelihood == "three_x_two":
            # AxiCLASS' lensing module expects primary scalar spectra when lCl
            # is requested, even though this likelihood ultimately consumes pp.
            info["theory"]["classy"]["extra_args"]["output"] = "tCl pCl"

    info["sampler"] = {"evaluate": None}
    info["output"] = str(output)
    return info


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--solver", choices=("camb", "axiclass"), required=True)
    parser.add_argument(
        "--cosmology",
        choices=("test", "lcdm_profile", "ede_profile"),
        default="test",
    )
    parser.add_argument(
        "--likelihood", choices=("xcorr", "three_x_two"), default="xcorr"
    )
    parser.add_argument(
        "--data-base", type=Path, default=REPOSITORY / "data/v1.0"
    )
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or (
        EXPERIMENT
        / f"results/unwise_{args.solver}_{args.cosmology}_{args.likelihood}_linear_point"
    )
    info = build_info(
        args.solver,
        args.data_base.resolve(),
        output.resolve(),
        likelihood=args.likelihood,
    )
    if args.cosmology != "test" and args.solver != "axiclass":
        parser.error("profile cosmologies currently use the validated AxiCLASS path")
    run(apply_profile_cosmology(info, args.cosmology), force=True)


if __name__ == "__main__":
    main()
