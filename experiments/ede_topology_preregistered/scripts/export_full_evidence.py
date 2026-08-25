#!/usr/bin/env python3
"""Export locked robustness and mechanism results with semantic model names.

This script is deliberately reporting-only: it copies statistics from the
immutable blinded result files, applies the already-released blind mapping, and
uses only exact algebraic sums when showing the two-component decomposition.
It does not recompute a hypothesis test or select an analysis variant.
"""

from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parents[1]
PRIMARY = EXPERIMENT / "runs/primary/blinded_primary_result.json"
ROBUSTNESS = EXPERIMENT / "runs/primary/blinded_robustness_result.json"
SECONDARY = EXPERIMENT / "runs/secondary/blinded_mechanism_result.json"
KEY = EXPERIMENT / "runs/blinding/model_key.json"


def semantic_contrast(labels: str, mapping: dict[str, str]) -> str:
    left, separator, right = labels.partition("_minus_")
    if not separator or left not in mapping or right not in mapping:
        raise RuntimeError(f"cannot map blinded contrast: {labels}")
    return f"{mapping[left]}_minus_{mapping[right]}"


def write_csv(path: Path, fieldnames: tuple[str, ...], rows: list[dict]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    required = (PRIMARY, ROBUSTNESS, SECONDARY, KEY)
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise RuntimeError(f"locked inputs are missing: {missing}")

    primary = json.loads(PRIMARY.read_text())
    robustness = json.loads(ROBUSTNESS.read_text())
    secondary = json.loads(SECONDARY.read_text())
    mapping = json.loads(KEY.read_text())["mapping"]
    if semantic_contrast(primary["contrast"], mapping) != "ede_minus_lcdm":
        raise RuntimeError("primary semantic contrast mismatch")

    output = EXPERIMENT / "runs/reporting"
    output.mkdir(parents=True, exist_ok=True)

    robustness_rows = []
    for name, row in robustness["variants"].items():
        robustness_rows.append(
            {
                "check": name,
                "variant": row["variant"],
                "mean_ede_minus_lcdm": format(row["mean_difference"], ".17g"),
                "median_ede_minus_lcdm": format(row["median_difference"], ".17g"),
                "exact_two_sided_p": format(row["test"]["exact_two_sided_p"], ".17g"),
                "same_median_sign_as_primary": row["same_sign_as_primary"],
            }
        )
    write_csv(
        output / "robustness_results.csv",
        (
            "check",
            "variant",
            "mean_ede_minus_lcdm",
            "median_ede_minus_lcdm",
            "exact_two_sided_p",
            "same_median_sign_as_primary",
        ),
        robustness_rows,
    )

    mechanism_rows = []
    for row in secondary["tests"]:
        mechanism_rows.append(
            {
                "semantic_contrast": semantic_contrast(row["labels"], mapping),
                "redshift": format(row["redshift"], ".1f"),
                "statistic": row["statistic"],
                "mean_difference": format(row["mean_difference"], ".17g"),
                "median_difference": format(row["median_difference"], ".17g"),
                "raw_exact_p": format(row["raw_p"], ".17g"),
                "bh_q_value": format(row["bh_q_value"], ".17g"),
                "passes_fdr_0p05": row["passes_fdr_0p05"],
            }
        )
    write_csv(
        output / "mechanism_results.csv",
        (
            "semantic_contrast",
            "redshift",
            "statistic",
            "mean_difference",
            "median_difference",
            "raw_exact_p",
            "bh_q_value",
            "passes_fdr_0p05",
        ),
        mechanism_rows,
    )

    r1 = {
        (semantic_contrast(row["labels"], mapping), float(row["redshift"])): row
        for row in secondary["tests"]
        if row["statistic"] == "R1"
    }
    ede_shift_z1 = r1[("ede_minus_shifted_lcdm", 1.0)]
    shift_lcdm_z1 = r1[("shifted_lcdm_minus_lcdm", 1.0)]
    ede_shift_z0 = r1[("ede_minus_shifted_lcdm", 0.0)]
    shift_lcdm_z0 = r1[("shifted_lcdm_minus_lcdm", 0.0)]
    decomposed_totals = {
        "z1": ede_shift_z1["mean_difference"] + shift_lcdm_z1["mean_difference"],
        "z0": ede_shift_z0["mean_difference"] + shift_lcdm_z0["mean_difference"],
    }
    if not math.isclose(
        decomposed_totals["z1"], primary["mean_difference"], rel_tol=0.0, abs_tol=1e-15
    ):
        raise RuntimeError("z=1 component sum does not reproduce locked primary mean")

    positive_pairs = sum(float(row["difference"]) > 0.0 for row in primary["rows"])
    summary = {
        "scope": "semantic reporting view of immutable blinded results",
        "primary": {
            "contrast": "ede_minus_lcdm",
            "redshift": 1.0,
            "mean_difference": primary["mean_difference"],
            "median_difference": primary["median_difference"],
            "multiplicative_residual_change": math.expm1(primary["mean_difference"]),
            "positive_pairs": positive_pairs,
            "n_pairs": len(primary["rows"]),
            "exact_two_sided_p": primary["test"]["exact_two_sided_p"],
            "passes_preregistered_threshold": primary["passes_primary_p_threshold"],
        },
        "robustness": {
            "all_internal_sign_checks_pass": robustness["all_internal_sign_checks_pass"],
            "required_internal_checks": robustness["required_internal_checks"],
        },
        "r1_mechanism": {
            "ede_minus_shifted_lcdm": {
                "z1_mean": ede_shift_z1["mean_difference"],
                "z1_bh_q": ede_shift_z1["bh_q_value"],
                "z0_mean": ede_shift_z0["mean_difference"],
                "z0_bh_q": ede_shift_z0["bh_q_value"],
            },
            "shifted_lcdm_minus_lcdm": {
                "z1_mean": shift_lcdm_z1["mean_difference"],
                "z1_bh_q": shift_lcdm_z1["bh_q_value"],
                "z0_mean": shift_lcdm_z0["mean_difference"],
                "z0_bh_q": shift_lcdm_z0["bh_q_value"],
            },
            "component_sum_ede_minus_lcdm": decomposed_totals,
        },
        "claim_class": (
            "internally replicated model-pair topology difference; R1 mechanism "
            "control attributes the difference to shifted standard parameters; "
            "no EDE-specific R1 detection"
        ),
        "external_validation": "not_run_access_controlled_EDENS",
        "reporting_only": True,
    }
    (output / "semantic_results.json").write_text(json.dumps(summary, indent=2) + "\n")

    cache = output / "matplotlib-cache"
    cache.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(cache))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    robustness_names = ["primary", *robustness["variants"].keys()]
    robustness_means = [
        primary["mean_difference"],
        *[row["mean_difference"] for row in robustness["variants"].values()],
    ]
    robustness_medians = [
        primary["median_difference"],
        *[row["median_difference"] for row in robustness["variants"].values()],
    ]
    figure, axis = plt.subplots(figsize=(7.2, 4.2), constrained_layout=True)
    positions = np.arange(len(robustness_names))
    axis.axhline(0.0, color="0.35", linewidth=1.0)
    axis.plot(positions, robustness_means, "o-", label="paired mean", color="#b2182b")
    axis.plot(
        positions,
        robustness_medians,
        "s--",
        label="paired median",
        color="#2166ac",
    )
    axis.set_xticks(positions)
    axis.set_xticklabels(robustness_names, rotation=25, ha="right")
    axis.set_ylabel(r"$R_{1,\mathrm{EDE}}-R_{1,\Lambda\mathrm{CDM}}$")
    axis.set_title("Preregistered direction robustness")
    axis.legend(frameon=False)
    figure.savefig(output / "robustness_summary.pdf")
    figure.savefig(output / "robustness_summary.png", dpi=220)
    plt.close(figure)

    redshifts = (1.0, 0.0)
    ede_shift = [r1[("ede_minus_shifted_lcdm", z)]["mean_difference"] for z in redshifts]
    shift_lcdm = [r1[("shifted_lcdm_minus_lcdm", z)]["mean_difference"] for z in redshifts]
    totals = [a + b for a, b in zip(ede_shift, shift_lcdm)]
    figure, axis = plt.subplots(figsize=(7.0, 4.2), constrained_layout=True)
    positions = np.arange(len(redshifts))
    width = 0.24
    axis.axhline(0.0, color="0.35", linewidth=1.0)
    axis.bar(positions - width, ede_shift, width, label="EDE - shifted LCDM", color="#67a9cf")
    axis.bar(positions, shift_lcdm, width, label="shifted LCDM - LCDM", color="#ef8a62")
    axis.bar(positions + width, totals, width, label="component sum", color="#7fbf7b")
    axis.set_xticks(positions)
    axis.set_xticklabels(["z=1", "z=0"])
    axis.set_ylabel("paired mean R1 difference")
    axis.set_title("Mechanism decomposition of the topology contrast")
    axis.legend(frameon=False, fontsize=9)
    figure.savefig(output / "mechanism_decomposition.pdf")
    figure.savefig(output / "mechanism_decomposition.png", dpi=220)
    plt.close(figure)

    manifest = {
        "scope": "reporting-only semantic exports",
        "tables": [
            "runs/reporting/robustness_results.csv",
            "runs/reporting/mechanism_results.csv",
        ],
        "summary": "runs/reporting/semantic_results.json",
        "figures": [
            "runs/reporting/robustness_summary.pdf",
            "runs/reporting/robustness_summary.png",
            "runs/reporting/mechanism_decomposition.pdf",
            "runs/reporting/mechanism_decomposition.png",
        ],
        "hypothesis_tests_recomputed": False,
    }
    (output / "full_export_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
