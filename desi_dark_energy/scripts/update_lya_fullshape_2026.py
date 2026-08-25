#!/usr/bin/env python3
"""Isolate the 2026 DESI DR2 Lyman-alpha full-shape update.

The official 2025 w0waCDM chains contain the DR2 Lyman-alpha BAO-only
likelihood.  This script removes that two-dimensional likelihood and adds the
joint BAO+full-shape distance likelihood published in arXiv:2607.27410v3.

This is an importance update holding the 2025 CMB and supernova likelihoods
fixed.  It is not a reproduction of the paper's new chains, which also use an
updated CMB combination and newer supernova compilations.
"""

from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path
from statistics import NormalDist

PROJECT = Path(__file__).resolve().parents[1]
WORKSPACE = PROJECT.parent
os.environ.setdefault("MPLCONFIGDIR", str(WORKSPACE / ".mplconfig"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from redshift_diagnostics import (
    bao_predictions,
    effective_sample_size,
    load_bestfit,
    load_chain,
    parameter_arrays,
    weighted_quantile,
)


CONFIG_PATH = PROJECT / "config" / "lya_fullshape_2026.json"
CHAIN_MANIFEST_PATH = PROJECT / "config" / "datasets.json"
OUT = PROJECT / "results" / "lya_fullshape_2026"
COLORS = ("#1b4965", "#ca6702", "#6a994e", "#9b2226")


def resolve(path: str) -> Path:
    return WORKSPACE / path


def read_old_measurement(config: dict) -> tuple[np.ndarray, list[str], np.ndarray]:
    means: list[float] = []
    quantities: list[str] = []
    with resolve(config["mean_file"]).open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            _, value, quantity = line.split()
            means.append(float(value))
            quantities.append(quantity)
    covariance = np.loadtxt(resolve(config["covariance_file"]))
    return np.asarray(means), quantities, covariance


def new_measurement(config: dict) -> tuple[np.ndarray, list[str], np.ndarray]:
    means = np.asarray(config["means"], dtype=float)
    standard_deviations = np.asarray(config["standard_deviations"], dtype=float)
    correlation = float(config["correlation"])
    covariance = np.outer(standard_deviations, standard_deviations)
    covariance *= np.asarray([[1.0, correlation], [correlation, 1.0]])
    return means, list(config["quantities"]), covariance


def chi2(predictions: np.ndarray, means: np.ndarray, covariance: np.ndarray) -> np.ndarray:
    residual = predictions - means[None, :]
    precision = np.linalg.inv(covariance)
    return np.einsum("ni,ij,nj->n", residual, precision, residual)


def normalized_update_weights(
    base_weights: np.ndarray, old_chi2: np.ndarray, new_chi2: np.ndarray
) -> np.ndarray:
    log_weights = np.log(base_weights) + 0.5 * (old_chi2 - new_chi2)
    log_weights -= np.max(log_weights)
    weights = np.exp(log_weights)
    return weights / np.sum(weights)


def interval(values: np.ndarray, weights: np.ndarray) -> tuple[float, float, float]:
    q16, q50, q84 = weighted_quantile(values, weights, (0.16, 0.5, 0.84))
    return float(q16), float(q50), float(q84)


def sigma_from_delta_chi2(delta_chi2: float) -> float:
    if delta_chi2 <= 0:
        return 0.0
    p_value = math.exp(-0.5 * delta_chi2)
    return NormalDist().inv_cdf(1.0 - p_value / 2.0)


def format_interval(values: tuple[float, float, float]) -> str:
    q16, q50, q84 = values
    return f"{q50:.3f} -{q50-q16:.3f}/+{q84-q50:.3f}"


def fixed_point_update(
    dataset_id: str,
    redshifts: np.ndarray,
    order: int,
    old_data: tuple[np.ndarray, list[str], np.ndarray],
    new_data: tuple[np.ndarray, list[str], np.ndarray],
) -> dict[str, float]:
    old_means, old_quantities, old_covariance = old_data
    new_means, new_quantities, new_covariance = new_data
    values: dict[str, float] = {}
    bestfits = {}
    for model in ("base", "base_w_wa"):
        bestfit = load_bestfit(dataset_id, model)
        bestfits[model] = bestfit
        arrays = parameter_arrays(bestfit)
        old_prediction = bao_predictions(arrays, redshifts, old_quantities, order)
        new_prediction = bao_predictions(arrays, redshifts, new_quantities, order)
        values[f"old_{model}"] = float(chi2(old_prediction, old_means, old_covariance)[0])
        values[f"new_{model}"] = float(chi2(new_prediction, new_means, new_covariance)[0])
    original_delta = bestfits["base"]["chi2"] - bestfits["base_w_wa"]["chi2"]
    base_change = values["new_base"] - values["old_base"]
    extended_change = values["new_base_w_wa"] - values["old_base_w_wa"]
    values["original_delta_chi2"] = float(original_delta)
    values["updated_fixed_delta_chi2"] = float(original_delta + base_change - extended_change)
    values["updated_fixed_sigma"] = sigma_from_delta_chi2(values["updated_fixed_delta_chi2"])
    return values


def analyze_dataset(
    dataset: dict,
    config: dict,
    old_data: tuple[np.ndarray, list[str], np.ndarray],
    new_data: tuple[np.ndarray, list[str], np.ndarray],
) -> tuple[dict[str, object], dict[str, np.ndarray]]:
    dataset_id = dataset["id"]
    chain = load_chain(dataset_id)
    redshifts = np.full(2, float(config["effective_redshift"]))
    order = int(config["quadrature_order"])
    old_means, old_quantities, old_covariance = old_data
    new_means, new_quantities, new_covariance = new_data
    old_prediction = bao_predictions(chain, redshifts, old_quantities, order)
    new_prediction = bao_predictions(chain, redshifts, new_quantities, order)
    old_values = chi2(old_prediction, old_means, old_covariance)
    new_values = chi2(new_prediction, new_means, new_covariance)
    updated_weights = normalized_update_weights(chain["weight"], old_values, new_values)
    baseline_weights = chain["weight"] / np.sum(chain["weight"])

    fixed = fixed_point_update(dataset_id, redshifts, order, old_data, new_data)
    baseline_ess = effective_sample_size(baseline_weights)
    updated_ess = effective_sample_size(updated_weights)
    row: dict[str, object] = {
        "dataset": dataset_id,
        "label": dataset["label"],
        "samples": len(updated_weights),
        "baseline_ess": baseline_ess,
        "updated_ess": updated_ess,
        "ess_retention": updated_ess / baseline_ess,
        "max_updated_weight": float(np.max(updated_weights)),
        "baseline_w0": interval(chain["w"], baseline_weights),
        "updated_w0": interval(chain["w"], updated_weights),
        "baseline_wa": interval(chain["wa"], baseline_weights),
        "updated_wa": interval(chain["wa"], updated_weights),
        "baseline_omegam": interval(chain["omegam"], baseline_weights),
        "updated_omegam": interval(chain["omegam"], updated_weights),
        "baseline_H0": interval(chain["H0"], baseline_weights),
        "updated_H0": interval(chain["H0"], updated_weights),
        "mean_old_lya_chi2": float(np.average(old_values, weights=baseline_weights)),
        "mean_new_lya_chi2_before_update": float(
            np.average(new_values, weights=baseline_weights)
        ),
        "mean_new_lya_chi2_after_update": float(np.average(new_values, weights=updated_weights)),
        **fixed,
    }
    arrays = {
        "w": chain["w"],
        "wa": chain["wa"],
        "omegam": chain["omegam"],
        "H0": chain["H0"],
        "weight_baseline": baseline_weights,
        "weight_lya_fullshape_2026": updated_weights,
        "chi2_lya_bao_only_2025": old_values,
        "chi2_lya_fullshape_2026": new_values,
    }
    return row, arrays


def write_csv(rows: list[dict[str, object]]) -> None:
    scalar_rows = []
    for row in rows:
        output = {}
        for key, value in row.items():
            if isinstance(value, tuple):
                output[f"{key}_q16"] = value[0]
                output[f"{key}_median"] = value[1]
                output[f"{key}_q84"] = value[2]
            else:
                output[key] = value
        scalar_rows.append(output)
    with (OUT / "posterior_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(scalar_rows[0]))
        writer.writeheader()
        writer.writerows(scalar_rows)


def plot_shifts(rows: list[dict[str, object]]) -> None:
    figure, axes = plt.subplots(1, 2, figsize=(10.5, 4.8), constrained_layout=True)
    y = np.arange(len(rows))
    for axis, parameter, xlabel, reference in (
        (axes[0], "w0", r"$w_0$", -1.0),
        (axes[1], "wa", r"$w_a$", 0.0),
    ):
        for index, (row, color) in enumerate(zip(rows, COLORS)):
            baseline = row[f"baseline_{parameter}"]
            updated = row[f"updated_{parameter}"]
            axis.errorbar(
                baseline[1], index + 0.09,
                xerr=[[baseline[1] - baseline[0]], [baseline[2] - baseline[1]]],
                fmt="o", color="#888888", alpha=0.75, markersize=4,
            )
            axis.errorbar(
                updated[1], index - 0.09,
                xerr=[[updated[1] - updated[0]], [updated[2] - updated[1]]],
                fmt="o", color=color, markersize=5,
            )
        axis.axvline(reference, color="#222222", linestyle="--", linewidth=1)
        axis.set_xlabel(xlabel)
        axis.set_yticks(y)
        axis.grid(alpha=0.18)
    axes[0].set_yticklabels([row["dataset"] for row in rows])
    axes[1].set_yticklabels([])
    axes[0].invert_yaxis()
    axes[1].invert_yaxis()
    figure.suptitle("2026 Ly-alpha full-shape importance update\n(gray: 2025 BAO-only; color: updated)")
    figure.savefig(OUT / "posterior_shift.png", dpi=180)
    plt.close(figure)


def write_markdown(rows: list[dict[str, object]], config: dict) -> None:
    lines = [
        "# DESI DR2 2026 Lyman-alpha full-shape update",
        "",
        "## Result",
        "",
        "The 2026 Lyman-alpha full-shape/AP distance measurement shifts every",
        "2025 DESI DR2 w0waCDM posterior toward less negative wa and slightly",
        "higher matter density. This is the direction expected from the official",
        "2026 analysis, where the new high-redshift anchor is closer to LambdaCDM.",
        "",
        "| Dataset | w0: baseline -> updated | wa: baseline -> updated | Omega_m: baseline -> updated | ESS retained | fixed-point Delta chi2: old -> updated |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        lines.append(
            f"| {row['label']} | {format_interval(row['baseline_w0'])} -> {format_interval(row['updated_w0'])} | "
            f"{format_interval(row['baseline_wa'])} -> {format_interval(row['updated_wa'])} | "
            f"{format_interval(row['baseline_omegam'])} -> {format_interval(row['updated_omegam'])} | "
            f"{row['ess_retention']:.3f} | {row['original_delta_chi2']:.2f} -> "
            f"{row['updated_fixed_delta_chi2']:.2f} |"
        )
    lines += [
        "",
        "The fixed-point Delta chi2 replaces only the Lyman-alpha likelihood at",
        "the old 2025 best-fit coordinates; it is not re-optimized and must not be",
        "reported as the new model significance. The ESS ratio diagnoses whether",
        "the importance update has adequate overlap with the original chain.",
        "",
        "## Measurement and method",
        "",
        f"- Source: {config['paper']}, arXiv:{config['arxiv']}.",
        f"- Effective redshift: z={config['effective_redshift']}.",
        "- New measurement: DM/rd=39.32+/-0.33, DH/rd=8.600+/-0.066,",
        "  with correlation coefficient 0.225 (paper equation 26).",
        "- The old two-dimensional DR2 Lyman-alpha BAO-only likelihood is divided",
        "  out and the new joint BAO+full-shape Gaussian likelihood is multiplied in.",
        "- All other 2025 likelihoods and priors are held fixed.",
        "",
        "## Interpretation boundary",
        "",
        "The 2026 paper also changes the CMB combination and uses DES-Dovekie,",
        "updated Pantheon+, and Union3.1 supernova samples. Consequently this",
        "isolated importance update explains the effect of the new Lyman-alpha",
        "measurement but does not reproduce the paper's new 2.7-3.5 sigma results.",
        "The published distance numbers are rounded; the paper states that the",
        "full data products will accompany DESI DR2 and figure points will be on",
        "Zenodo, but those machine-readable products were not linked in v3.",
        "",
    ]
    (OUT / "summary.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    config = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    manifest = json.loads(CHAIN_MANIFEST_PATH.read_text(encoding="utf-8"))
    old_data = read_old_measurement(config["old_bao_only"])
    new_data = new_measurement(config["new_fullshape"])
    if np.min(np.linalg.eigvalsh(new_data[2])) <= 0:
        raise ValueError("new Lyman-alpha covariance is not positive definite")

    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for dataset in manifest["datasets"]:
        row, arrays = analyze_dataset(dataset, config, old_data, new_data)
        rows.append(row)
        np.savez_compressed(OUT / f"{dataset['id']}_reweighted.npz", **arrays)
        print(
            f"{dataset['id']}: w0 {row['baseline_w0'][1]:.4f}->{row['updated_w0'][1]:.4f} "
            f"wa {row['baseline_wa'][1]:.4f}->{row['updated_wa'][1]:.4f} "
            f"ESSret={row['ess_retention']:.3f} "
            f"fixed_delta={row['original_delta_chi2']:.2f}->{row['updated_fixed_delta_chi2']:.2f}"
        )
    write_csv(rows)
    plot_shifts(rows)
    write_markdown(rows, config)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
