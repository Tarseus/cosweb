#!/usr/bin/env python3
"""Export the locked primary result as a table and publication figure.

This is a reporting-only step.  It refuses to run until both the immutable
blinded primary result and its semantic unblinding record exist, and it does
not recompute a statistic or choose an analysis variant.
"""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parents[1]
PRIMARY = EXPERIMENT / "runs/primary/blinded_primary_result.json"
UNBLINDED = EXPERIMENT / "runs/primary/unblinded_primary_result.json"
KEY = EXPERIMENT / "runs/blinding/model_key.json"


def main() -> None:
    if not PRIMARY.exists() or not UNBLINDED.exists():
        raise RuntimeError("Primary result must be locked and unblinded first")

    # Keep matplotlib's cache inside the project rather than an unwritable home.
    cache = EXPERIMENT / "runs/reporting/matplotlib-cache"
    cache.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(cache))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    blinded = json.loads(PRIMARY.read_text())
    unblinded = json.loads(UNBLINDED.read_text())
    mapping = json.loads(KEY.read_text())["mapping"]
    left_label, _, right_label = blinded["contrast"].partition("_minus_")
    if mapping[left_label] != "ede" or mapping[right_label] != "lcdm":
        raise RuntimeError("Locked contrast is not EDE minus LCDM")
    if unblinded["semantic_contrast"] != "ede_minus_lcdm":
        raise RuntimeError("Unblinding record mismatch")

    output = EXPERIMENT / "runs/reporting"
    output.mkdir(parents=True, exist_ok=True)
    table_path = output / "primary_paired_effects.csv"
    with table_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=("seed", "ede_r1", "lcdm_r1", "ede_minus_lcdm")
        )
        writer.writeheader()
        for row in blinded["rows"]:
            writer.writerow(
                {
                    "seed": row["seed"],
                    "ede_r1": format(row["left_r1"], ".17g"),
                    "lcdm_r1": format(row["right_r1"], ".17g"),
                    "ede_minus_lcdm": format(row["difference"], ".17g"),
                }
            )

    differences = np.asarray([row["difference"] for row in blinded["rows"]])
    seeds = np.asarray([row["seed"] for row in blinded["rows"]])
    figure, axis = plt.subplots(figsize=(7.0, 4.2), constrained_layout=True)
    colors = np.where(differences >= 0.0, "#b2182b", "#2166ac")
    axis.axhline(0.0, color="0.35", linewidth=1.0)
    axis.scatter(np.arange(len(seeds)) + 1, differences, c=colors, s=34, zorder=3)
    axis.axhline(
        blinded["median_difference"],
        color="#6a3d9a",
        linewidth=1.5,
        linestyle="--",
        label="paired median",
    )
    axis.set_xlabel("Matched simulation seed (ordered)")
    axis.set_ylabel(r"$R_{1,\mathrm{EDE}}-R_{1,\Lambda\mathrm{CDM}}$")
    axis.set_xticks(np.arange(len(seeds)) + 1)
    axis.set_xticklabels([str(seed)[-2:] for seed in seeds], rotation=45)
    p_value = blinded["test"]["exact_two_sided_p"]
    axis.set_title(f"Preregistered z=1 primary contrast; exact p={p_value:.6g}")
    axis.legend(frameon=False)
    figure.savefig(output / "primary_paired_effects.pdf")
    figure.savefig(output / "primary_paired_effects.png", dpi=220)
    plt.close(figure)

    manifest = {
        "scope": "reporting-only export of immutable primary result",
        "source": str(PRIMARY.relative_to(EXPERIMENT)),
        "semantic_source": str(UNBLINDED.relative_to(EXPERIMENT)),
        "table": str(table_path.relative_to(EXPERIMENT)),
        "figures": [
            "runs/reporting/primary_paired_effects.pdf",
            "runs/reporting/primary_paired_effects.png",
        ],
        "no_statistics_recomputed": True,
    }
    (output / "primary_export_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
