#!/usr/bin/env python3
"""Frozen secondary mechanism family with Benjamini-Hochberg correction."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENT))

from analysis.randomization import exact_studentized_sign_flip  # noqa: E402


def load(variant: str, label: str, seed: int) -> dict:
    path = EXPERIMENT / "runs/topology" / variant / label / f"{seed}.json"
    return json.loads(path.read_text())


def bh_adjust(p_values: list[float]) -> list[float]:
    values = np.asarray(p_values, dtype=np.float64)
    order = np.argsort(values)
    adjusted_sorted = values[order] * len(values) / np.arange(1, len(values) + 1)
    adjusted_sorted = np.minimum.accumulate(adjusted_sorted[::-1])[::-1]
    adjusted = np.empty_like(adjusted_sorted)
    adjusted[order] = np.minimum(adjusted_sorted, 1.0)
    return adjusted.tolist()


def main() -> None:
    primary = EXPERIMENT / "runs/primary/blinded_primary_result.json"
    if not primary.exists():
        raise RuntimeError("Secondary aggregation is forbidden before primary lock")
    output = EXPERIMENT / "runs/secondary/blinded_mechanism_result.json"
    if output.exists():
        raise RuntimeError("Secondary result already exists; refusing to overwrite")
    design = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())
    contrasts = json.loads(
        (EXPERIMENT / "config/science/secondary_blind_contrasts.json").read_text()
    )["contrasts"]
    tests = []
    for redshift, variant in ((1.0, "z1_s5_g128"), (0.0, "z0_s5_g128")):
        for contrast in contrasts:
            left = contrast["left_label"]
            right = contrast["right_label"]
            for dimension in (0, 1, 2):
                differences = []
                for seed in design["seeds"]:
                    left_report = load(variant, left, seed)
                    right_report = load(variant, right, seed)
                    differences.append(
                        float(left_report[f"r{dimension}"])
                        - float(right_report[f"r{dimension}"])
                    )
                values = np.asarray(differences)
                test = exact_studentized_sign_flip(values)
                tests.append(
                    {
                        "contrast": contrast["name"],
                        "labels": f"{left}_minus_{right}",
                        "redshift": redshift,
                        "statistic": f"R{dimension}",
                        "mean_difference": float(values.mean()),
                        "median_difference": float(np.median(values)),
                        "raw_p": test["exact_two_sided_p"],
                        "exact_test": test,
                    }
                )
            differences = []
            for seed in design["seeds"]:
                left_report = load(variant, left, seed)
                right_report = load(variant, right, seed)
                differences.append(
                    math.log(left_report["real"]["a1_per_mpc3"])
                    - math.log(right_report["real"]["a1_per_mpc3"])
                )
            values = np.asarray(differences)
            test = exact_studentized_sign_flip(values)
            tests.append(
                {
                    "contrast": contrast["name"],
                    "labels": f"{left}_minus_{right}",
                    "redshift": redshift,
                    "statistic": "log_unconditioned_A1",
                    "mean_difference": float(values.mean()),
                    "median_difference": float(np.median(values)),
                    "raw_p": test["exact_two_sided_p"],
                    "exact_test": test,
                }
            )
    adjusted = bh_adjust([item["raw_p"] for item in tests])
    for item, q_value in zip(tests, adjusted):
        item["bh_q_value"] = q_value
        item["passes_fdr_0p05"] = bool(q_value <= 0.05)
    report = {
        "scope": "blinded secondary family; cannot rescue the primary test",
        "family_size": len(tests),
        "tests": tests,
        "halo_topology_status": "reserved for held-out EDENS data and not included until available",
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(output)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
