#!/usr/bin/env python3
"""Combine solver-level and final-bandpower AxiCLASS validation evidence."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parent
RESULTS = EXPERIMENT / "results"


def load(name: str) -> dict:
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def main() -> None:
    spectra = load("axiclass_unwise_spectra_validation.json")
    camb = load("unwise_camb_linear_predictions.json")
    axiclass = load("unwise_axiclass_linear_predictions.json")

    bandpowers = {}
    all_fractional = []
    for sample, camb_sample in camb["predictions"].items():
        bandpowers[sample] = {}
        for spectrum, camb_values in camb_sample.items():
            reference = np.asarray(camb_values)
            candidate = np.asarray(axiclass["predictions"][sample][spectrum])
            fractional = candidate / reference - 1.0
            all_fractional.append(fractional)
            bandpowers[sample][spectrum] = {
                "n_bandpowers": int(reference.size),
                "rms_relative_difference_percent": float(
                    100.0 * np.sqrt(np.mean(fractional**2))
                ),
                "max_relative_difference_percent": float(
                    100.0 * np.max(np.abs(fractional))
                ),
            }

    all_fractional = np.concatenate(all_fractional)
    chi2_camb = -2.0 * float(camb["loglikes"][0])
    chi2_axiclass = -2.0 * float(axiclass["loglikes"][0])
    maximum = float(100.0 * np.max(np.abs(all_fractional)))
    result = {
        "purpose": "validate the linear AxiCLASS adapter before EDE/unWISE inference",
        "configuration": {
            "likelihood": "unWISExLens_lklh.XCorrACTPlanck v1.0.2/data v1.0",
            "ell_ranges": {"gg": [100, 402], "kg": [51, 402]},
            "use_linear_theory": True,
            "use_cleft": False,
            "use_free_cleft_model": False,
            "Nz": 64,
            "nuisance_parameters": "official fixed test point",
        },
        "solver_level": spectra,
        "final_bandpowers": bandpowers,
        "overall_bandpower_rms_relative_difference_percent": float(
            100.0 * np.sqrt(np.mean(all_fractional**2))
        ),
        "overall_bandpower_max_relative_difference_percent": maximum,
        "fixed_point_chi2": {
            "CAMB": chi2_camb,
            "AxiCLASS": chi2_axiclass,
            "delta_AxiCLASS_minus_CAMB": chi2_axiclass - chi2_camb,
            "relative_difference_percent": 100.0
            * (chi2_axiclass / chi2_camb - 1.0),
        },
        "gate": {
            "max_bandpower_relative_difference_percent": 1.0,
            "pass": bool(spectra["gates"]["pass"] and maximum < 1.0),
        },
    }
    output = RESULTS / "unwise_axiclass_validation.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
