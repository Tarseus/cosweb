#!/usr/bin/env python3
"""Validate all official 3x2pt bandpowers between CAMB and AxiCLASS."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parent
RESULTS = EXPERIMENT / "results"


def load(name: str) -> dict:
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def main() -> None:
    camb = load("unwise_camb_three_x_two_linear_predictions.json")
    axiclass = load("unwise_axiclass_three_x_two_linear_predictions.json")
    comparisons = {}
    all_fractional = []
    for sample, camb_spectra in camb["predictions"].items():
        comparisons[sample] = {}
        for spectrum, camb_values in camb_spectra.items():
            reference = np.asarray(camb_values)
            candidate = np.asarray(axiclass["predictions"][sample][spectrum])
            fractional = candidate / reference - 1.0
            all_fractional.append(fractional)
            comparisons[sample][spectrum] = {
                "n": int(reference.size),
                "rms_relative_difference_percent": float(
                    100.0 * np.sqrt(np.mean(fractional**2))
                ),
                "max_relative_difference_percent": float(
                    100.0 * np.max(np.abs(fractional))
                ),
            }
    all_fractional = np.concatenate(all_fractional)
    maximum = float(100.0 * np.max(np.abs(all_fractional)))
    chi2_camb = -2.0 * camb["loglikes"][0]
    chi2_axiclass = -2.0 * axiclass["loglikes"][0]
    result = {
        "likelihood": "unWISExLens_lklh.ThreeXTwoACTPlanck v1.0.2/data v1.0",
        "contents": "ACT+Planck lensing auto, four kappa-galaxy cross spectra, four galaxy auto spectra, joint covariance",
        "comparisons": comparisons,
        "overall_rms_relative_difference_percent": float(
            100.0 * np.sqrt(np.mean(all_fractional**2))
        ),
        "overall_max_relative_difference_percent": maximum,
        "fixed_point_chi2": {
            "CAMB": chi2_camb,
            "AxiCLASS": chi2_axiclass,
            "delta": chi2_axiclass - chi2_camb,
        },
        "gate": {"maximum_percent": 1.0, "pass": bool(maximum < 1.0)},
    }
    output = RESULTS / "unwise_three_x_two_axiclass_validation.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
