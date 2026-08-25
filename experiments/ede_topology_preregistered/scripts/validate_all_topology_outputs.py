#!/usr/bin/env python3
"""Validate completeness and numerical health of every topology field output."""

from __future__ import annotations

import json
import math
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parents[1]
EXPECTED = {
    "z1_s5_g128": ("A", "B", "C"),
    "z1_s4_g128": ("B", "C"),
    "z1_s6_g128": ("B", "C"),
    "z0.5_s5_g128": ("B", "C"),
    "z1_s5_g96": ("B", "C"),
    "z1_s5_g160": ("B", "C"),
    "z0_s5_g128": ("A", "B", "C"),
}
ESSENTIAL = [1, 3, 3, 1]


def main() -> None:
    design = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())
    seeds = [int(seed) for seed in design["seeds"]]
    topology_root = EXPERIMENT / "runs/topology"
    expected_paths = {
        topology_root / variant / label / f"{seed}.json"
        for variant, labels in EXPECTED.items()
        for label in labels
        for seed in seeds
    }
    actual_paths = set(topology_root.glob("*/*/*.json"))
    missing = sorted(str(path.relative_to(EXPERIMENT)) for path in expected_paths - actual_paths)
    unexpected = sorted(str(path.relative_to(EXPERIMENT)) for path in actual_paths - expected_paths)
    if missing or unexpected:
        raise RuntimeError(f"topology path mismatch: missing={missing}, unexpected={unexpected}")

    max_relative = 0.0
    max_normalized_absolute = 0.0
    surrogate_count = 0
    for path in sorted(expected_paths):
        report = json.loads(path.read_text())
        if report["real"]["essential_betti"] != ESSENTIAL:
            raise RuntimeError(f"wrong real essential Betti vector: {path}")
        if not all(math.isfinite(float(report[f"r{dimension}"])) for dimension in (0, 1, 2)):
            raise RuntimeError(f"non-finite R statistic: {path}")
        surrogates = report["surrogates"]
        if len(surrogates) != 16:
            raise RuntimeError(f"wrong surrogate count: {path}")
        surrogate_count += len(surrogates)
        for surrogate in surrogates:
            if surrogate["essential_betti"] != ESSENTIAL:
                raise RuntimeError(f"wrong surrogate essential Betti vector: {path}")
            relative = float(surrogate["modulus_max_relative_error"])
            normalized_absolute = float(
                surrogate["modulus_max_normalized_absolute_error"]
            )
            if not math.isfinite(relative) or relative >= 1e-10:
                raise RuntimeError(f"relative Fourier gate failed: {path}")
            if not math.isfinite(normalized_absolute) or normalized_absolute >= 1e-15:
                raise RuntimeError(f"absolute Fourier gate failed: {path}")
            max_relative = max(max_relative, relative)
            max_normalized_absolute = max(max_normalized_absolute, normalized_absolute)

    report = {
        "scope": "all preregistered primary, robustness, and mechanism topology outputs",
        "field_count": len(expected_paths),
        "surrogate_count": surrogate_count,
        "expected_variants": {key: list(value) for key, value in EXPECTED.items()},
        "seeds_per_label": len(seeds),
        "essential_betti_required": ESSENTIAL,
        "max_resolvable_mode_relative_modulus_error": max_relative,
        "max_all_mode_normalized_absolute_modulus_error": max_normalized_absolute,
        "relative_gate": 1e-10,
        "normalized_absolute_gate": 1e-15,
        "status": "PASS",
    }
    output = EXPERIMENT / "runs/reporting/topology_output_validation.json"
    if output.exists():
        raise RuntimeError("validation report already exists; refusing to overwrite")
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(output)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
