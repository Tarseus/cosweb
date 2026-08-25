#!/usr/bin/env python3
"""Unblind only an already-materialized immutable primary result."""

from __future__ import annotations

import json
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parents[1]


def main() -> None:
    blinded_path = EXPERIMENT / "runs/primary/blinded_primary_result.json"
    if not blinded_path.exists():
        raise RuntimeError("Cannot unblind before the blinded primary result exists")
    output = EXPERIMENT / "runs/primary/unblinded_primary_result.json"
    if output.exists():
        raise RuntimeError("Unblinded primary result already exists; refusing to overwrite")
    blinded = json.loads(blinded_path.read_text())
    key = json.loads((EXPERIMENT / "runs/blinding/model_key.json").read_text())["mapping"]
    left_label, _, right_label = blinded["contrast"].partition("_minus_")
    left_model = key[left_label]
    right_model = key[right_label]
    if (left_model, right_model) != ("ede", "lcdm"):
        raise RuntimeError("Frozen blinded contrast does not map to EDE-minus-LCDM")
    report = {
        "semantic_contrast": "ede_minus_lcdm",
        "blinded_contrast": blinded["contrast"],
        "mean_difference": blinded["mean_difference"],
        "median_difference": blinded["median_difference"],
        "standard_deviation": blinded["standard_deviation"],
        "test": blinded["test"],
        "passes_primary_p_threshold": blinded["passes_primary_p_threshold"],
        "discovery_status": (
            "primary_threshold_passed_pending_all_robustness_and_external_checks"
            if blinded["passes_primary_p_threshold"]
            else "primary_threshold_failed_no_discovery_claim_allowed"
        ),
    }
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(output)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
