#!/usr/bin/env python3
"""Evaluate the frozen internal sign-robustness checks under blinded labels."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENT))

from analysis.randomization import exact_studentized_sign_flip  # noqa: E402


VARIANTS = {
    "sigma4_z1": "z1_s4_g128",
    "sigma6_z1": "z1_s6_g128",
    "z0p5": "z0.5_s5_g128",
    "grid96_z1": "z1_s5_g96",
    "grid160_z1": "z1_s5_g160",
}


def r1(variant: str, label: str, seed: int) -> float:
    path = EXPERIMENT / "runs/topology" / variant / label / f"{seed}.json"
    report = json.loads(path.read_text())
    if len(report["surrogates"]) != 16:
        raise RuntimeError(f"wrong surrogate count in {path}")
    return float(report["r1"])


def sign(value: float) -> int:
    return int(np.sign(value))


def main() -> None:
    primary_path = EXPERIMENT / "runs/primary/blinded_primary_result.json"
    if not primary_path.exists():
        raise RuntimeError("Primary result must exist before robustness aggregation")
    output = EXPERIMENT / "runs/primary/blinded_robustness_result.json"
    if output.exists():
        raise RuntimeError("Robustness result already exists; refusing to overwrite")
    primary = json.loads(primary_path.read_text())
    left, _, right = primary["contrast"].partition("_minus_")
    design = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())
    primary_sign = sign(float(primary["median_difference"]))
    rows = {}
    for name, variant in VARIANTS.items():
        differences = np.asarray(
            [r1(variant, left, seed) - r1(variant, right, seed) for seed in design["seeds"]]
        )
        median = float(np.median(differences))
        rows[name] = {
            "variant": variant,
            "mean_difference": float(differences.mean()),
            "median_difference": median,
            "sign": sign(median),
            "same_sign_as_primary": bool(primary_sign != 0 and sign(median) == primary_sign),
            "test": exact_studentized_sign_flip(differences),
        }
    required = {
        "sigma4_and_sigma6": rows["sigma4_z1"]["same_sign_as_primary"]
        and rows["sigma6_z1"]["same_sign_as_primary"],
        "redshift_0p5": rows["z0p5"]["same_sign_as_primary"],
        "grid96_and_grid160": rows["grid96_z1"]["same_sign_as_primary"]
        and rows["grid160_z1"]["same_sign_as_primary"],
    }
    report = {
        "scope": "frozen blinded internal robustness checks",
        "contrast": primary["contrast"],
        "primary_median_sign": primary_sign,
        "variants": rows,
        "required_internal_checks": required,
        "all_internal_sign_checks_pass": bool(all(required.values())),
    }
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(output)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
