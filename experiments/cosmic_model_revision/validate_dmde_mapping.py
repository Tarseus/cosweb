#!/usr/bin/env python3
"""Validate AxiCLASS' late drag against the authors' Class_DMDE solver."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parent
RESULTS = EXPERIMENT / "results/dmde_validation"


def load_suppression(solver: str) -> tuple[np.ndarray, np.ndarray]:
    baseline = np.loadtxt(RESULTS / f"{solver}_gamma0__pk.dat")
    coupled = np.loadtxt(RESULTS / f"{solver}_gamma1__pk.dat")
    coupled_pk = np.interp(baseline[:, 0], coupled[:, 0], coupled[:, 1])
    return baseline[:, 0], coupled_pk / baseline[:, 1]


def main() -> None:
    class_k, class_ratio = load_suppression("class")
    axiclass_k, axiclass_ratio = load_suppression("axiclass")
    sample_k = np.asarray([0.01, 0.05, 0.1, 0.2, 0.5, 1.0])
    comparison = []
    for k in sample_k:
        reference = float(np.interp(k, class_k, class_ratio))
        candidate = float(np.interp(k, axiclass_k, axiclass_ratio))
        comparison.append(
            {
                "k_h_mpc": float(k),
                "class_dmde_ratio": reference,
                "axiclass_ratio": candidate,
                "relative_difference_percent": 100.0 * (candidate / reference - 1.0),
            }
        )

    lower = max(float(class_k.min()), float(axiclass_k.min()), 1e-3)
    upper = min(float(class_k.max()), float(axiclass_k.max()), 1.0)
    grid = np.geomspace(lower, upper, 300)
    reference = np.interp(grid, class_k, class_ratio)
    candidate = np.interp(grid, axiclass_k, axiclass_ratio)
    fractional_difference = candidate / reference - 1.0
    result = {
        "class_dmde_commit": "cb2adb465aeb84d7ea4acd9ff264d77cbb99664d",
        "axiclass_commit": "ae9609e1f96ddebbb6cc8a46de94512514c68781",
        "validation_point": {"H0_km_s_Mpc": 67.36, "w0_fld": -0.9, "Gamma_DMDE": 1.0},
        "mapping": "DMDE_interaction = Gamma_DMDE * (H0 / c)^3",
        "comparison": comparison,
        "range_h_mpc": [lower, upper],
        "rms_relative_difference_percent": float(
            100.0 * np.sqrt(np.mean(fractional_difference**2))
        ),
        "max_relative_difference_percent": float(
            100.0 * np.max(np.abs(fractional_difference))
        ),
    }
    output = EXPERIMENT / "results/dmde_mapping_validation.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
