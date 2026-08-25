#!/usr/bin/env python3
"""Evaluate the overlap-safe primary objective on the LCDM--EDE path."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


WORKSPACE = Path(__file__).resolve().parents[2]
if str(WORKSPACE) not in sys.path:
    sys.path.insert(0, str(WORKSPACE))

from experiments.cosmic_model_revision.profile_common_parameters import (
    COMMON_NAMES,
    ProfileLikelihood,
)


EXPERIMENT = Path(__file__).resolve().parent
RESULTS = EXPERIMENT / "results"
COMPARISON = RESULTS / "common_profile_comparison.json"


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


def result_path(path_lambda: float) -> Path:
    label = f"{path_lambda:.3f}".replace("-", "m").replace(".", "p")
    return RESULTS / f"primary_path_lambda_{label}.json"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("path_lambda", type=float)
    args = parser.parse_args()
    if not 0.0 <= args.path_lambda <= 1.5:
        parser.error("path_lambda must be in [0, 1.5]")

    model_name, parameters = path_parameters(args.path_lambda)
    evaluator = ProfileLikelihood(
        model_name, objective_high_precision=(model_name == "ede")
    )
    primary = evaluator.evaluate_physical(
        parameters, include_pk=True, high_precision=(model_name == "ede")
    )
    without_lensing = float(
        primary["chi2"]["total_offset"]
        - primary["chi2"]["actplanck_lensing"]
    )
    result = {
        "path_lambda": args.path_lambda,
        "model": model_name,
        "cosmological_parameters": parameters,
        "primary": primary,
        "primary_without_overlapping_lensing_chi2_offset": without_lensing,
    }
    output = result_path(args.path_lambda)
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
