#!/usr/bin/env python3
"""Run the sole registered primary test without accessing the model key."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENT))

from analysis.randomization import exact_studentized_sign_flip  # noqa: E402


def load_r1(label: str, seed: int) -> float:
    path = EXPERIMENT / "runs/topology/z1_s5_g128" / label / f"{seed}.json"
    report = json.loads(path.read_text())
    if report["label"] != label or report["seed"] != seed:
        raise RuntimeError(f"identity mismatch in {path}")
    if len(report["surrogates"]) != 16:
        raise RuntimeError(f"wrong surrogate count in {path}")
    if max(item["modulus_max_relative_error"] for item in report["surrogates"]) >= 1e-10:
        raise RuntimeError(f"modulus validation failed in {path}")
    if max(
        item["modulus_max_normalized_absolute_error"]
        for item in report["surrogates"]
    ) >= 1e-15:
        raise RuntimeError(f"absolute modulus validation failed in {path}")
    return float(report["r1"])


def main() -> None:
    output = EXPERIMENT / "runs/primary/blinded_primary_result.json"
    if output.exists():
        raise RuntimeError("Primary result already exists; refusing to overwrite")
    design = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())
    contrast = json.loads(
        (EXPERIMENT / "config/science/primary_blind_contrast.json").read_text()
    )
    left = contrast["left_label"]
    right = contrast["right_label"]
    rows = []
    differences = []
    for seed in design["seeds"]:
        left_r1 = load_r1(left, seed)
        right_r1 = load_r1(right, seed)
        difference = left_r1 - right_r1
        differences.append(difference)
        rows.append(
            {
                "seed": seed,
                "left_r1": left_r1,
                "right_r1": right_r1,
                "difference": difference,
            }
        )
    values = np.asarray(differences)
    test = exact_studentized_sign_flip(values)
    report = {
        "scope": "frozen blinded primary test",
        "contrast": f"{left}_minus_{right}",
        "rows": rows,
        "mean_difference": float(values.mean()),
        "median_difference": float(np.median(values)),
        "standard_deviation": float(values.std(ddof=1)),
        "test": test,
        "passes_primary_p_threshold": bool(test["exact_two_sided_p"] < 0.0027),
        "semantic_mapping_read": False,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(output)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
