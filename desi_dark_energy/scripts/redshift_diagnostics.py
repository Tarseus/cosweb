#!/usr/bin/env python3
"""Redshift-resolved diagnostics for the DESI DR2 dynamic-DE preference."""

from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path

import numpy as np


PROJECT_DIR = Path(__file__).resolve().parents[1]
WORKSPACE = PROJECT_DIR.parent
os.environ.setdefault("MPLCONFIGDIR", str(WORKSPACE / ".mplconfig"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


CONFIG_PATH = PROJECT_DIR / "config" / "redshift_diagnostics.json"
CHAIN_MANIFEST_PATH = PROJECT_DIR / "config" / "datasets.json"
CHAIN_DIR = PROJECT_DIR / "data" / "official"
RESULTS_DIR = PROJECT_DIR / "results" / "redshift_diagnostics"
C_LIGHT = 299792.458
OMEGA_RADIATION_H2 = 3.616e-5


def resolve(path: str) -> Path:
    return WORKSPACE / path


def header_names(path: Path, delimiter: str | None = None) -> list[str]:
    with path.open(encoding="utf-8") as handle:
        header = handle.readline().strip().removeprefix("#").strip()
    return [name.strip() for name in header.split(delimiter)]


def load_columns(
    path: Path, requested: tuple[str, ...], delimiter: str | None = None
) -> dict[str, np.ndarray]:
    names = header_names(path, delimiter)
    missing = [name for name in requested if name not in names]
    if missing:
        raise ValueError(f"missing columns {missing} in {path}")
    indices = [names.index(name) for name in requested]
    values = np.loadtxt(
        path,
        delimiter=delimiter,
        comments=None,
        skiprows=1,
        usecols=indices,
        ndmin=2,
    )
    return {name: values[:, index] for index, name in enumerate(requested)}


def load_chain(dataset_id: str) -> dict[str, np.ndarray]:
    requested = ("weight", "w", "wa", "H0", "omegam", "rdrag", "chi2__BAO")
    pieces = [
        load_columns(CHAIN_DIR / dataset_id / "cobaya" / f"chain.{number}.txt", requested)
        for number in range(1, 5)
    ]
    return {
        name: np.concatenate([piece[name] for piece in pieces]) for name in requested
    }


def load_bestfit(dataset_id: str, model: str) -> dict[str, float]:
    path = CHAIN_DIR / dataset_id / "iminuit" / model / "bestfit.minimum.txt"
    names = header_names(path)
    values = np.loadtxt(path, comments="#", ndmin=2)[0]
    result = {name: float(values[index]) for index, name in enumerate(names)}
    if model == "base":
        result["w"] = -1.0
        result["wa"] = 0.0
    return result


def weighted_quantile(values, weights, probabilities) -> np.ndarray:
    order = np.argsort(values)
    sorted_values = values[order]
    sorted_weights = weights[order]
    cumulative = np.cumsum(sorted_weights) - 0.5 * sorted_weights
    cumulative /= np.sum(sorted_weights)
    return np.interp(probabilities, cumulative, sorted_values)


def effective_sample_size(weights: np.ndarray) -> float:
    return float(np.sum(weights) ** 2 / np.sum(weights**2))


def expansion_rate(z, h0, omegam, w0, wa):
    h = h0 / 100.0
    omega_r = OMEGA_RADIATION_H2 / h**2
    omega_de = 1.0 - omegam - omega_r
    dark_energy = (1.0 + z) ** (3.0 * (1.0 + w0 + wa)) * np.exp(
        -3.0 * wa * z / (1.0 + z)
    )
    return np.sqrt(
        omega_r * (1.0 + z) ** 4
        + omegam * (1.0 + z) ** 3
        + omega_de * dark_energy
    )


def transverse_distance(z: float, parameters: dict[str, np.ndarray], order: int) -> np.ndarray:
    nodes, weights = np.polynomial.legendre.leggauss(order)
    integration_z = 0.5 * z * (nodes + 1.0)
    e_values = expansion_rate(
        integration_z[None, :],
        parameters["H0"][:, None],
        parameters["omegam"][:, None],
        parameters["w"][:, None],
        parameters["wa"][:, None],
    )
    integral = 0.5 * z * np.sum(weights[None, :] / e_values, axis=1)
    return C_LIGHT / parameters["H0"] * integral


def bao_predictions(
    parameters: dict[str, np.ndarray], redshifts: np.ndarray, quantities: list[str], order: int
) -> np.ndarray:
    predictions = np.empty((len(parameters["H0"]), len(redshifts)))
    distance_cache: dict[float, np.ndarray] = {}
    for index, (redshift, quantity) in enumerate(zip(redshifts, quantities)):
        z = float(redshift)
        if z not in distance_cache:
            distance_cache[z] = transverse_distance(z, parameters, order)
        dm = distance_cache[z]
        dh = C_LIGHT / parameters["H0"] / expansion_rate(
            z, parameters["H0"], parameters["omegam"], parameters["w"], parameters["wa"]
        )
        if quantity == "DM_over_rs":
            observable = dm
        elif quantity == "DH_over_rs":
            observable = dh
        elif quantity == "DV_over_rs":
            observable = (z * dm**2 * dh) ** (1.0 / 3.0)
        else:
            raise ValueError(f"unsupported BAO quantity: {quantity}")
        predictions[:, index] = observable / parameters["rdrag"]
    return predictions


def read_bao_data(config: dict):
    mean_path = resolve(config["mean_file"])
    covariance = np.loadtxt(resolve(config["covariance_file"]))
    redshifts = []
    means = []
    quantities = []
    with mean_path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            redshift, value, quantity = line.split()
            redshifts.append(float(redshift))
            means.append(float(value))
            quantities.append(quantity)
    return np.asarray(redshifts), np.asarray(means), quantities, covariance


def block_chi2(
    predictions: np.ndarray,
    means: np.ndarray,
    covariance: np.ndarray,
    indices: np.ndarray,
) -> np.ndarray:
    residual = predictions[:, indices] - means[indices]
    inverse = np.linalg.inv(covariance[np.ix_(indices, indices)])
    return np.einsum("ni,ij,nj->n", residual, inverse, residual)


def parameter_arrays(parameters: dict[str, float]) -> dict[str, np.ndarray]:
    return {
        name: np.asarray([parameters[name]], dtype=float)
        for name in ("H0", "omegam", "w", "wa", "rdrag")
    }


def bao_diagnostics(config: dict, chain_manifest: dict):
    redshifts, means, quantities, covariance = read_bao_data(config)
    unique_redshifts = np.unique(redshifts)
    order = int(config["quadrature_order"])
    loo_rows = []
    fixed_rows = []
    calibration_rows = []

    for dataset in chain_manifest["datasets"]:
        dataset_id = dataset["id"]
        chain = load_chain(dataset_id)
        predictions = bao_predictions(chain, redshifts, quantities, order)
        block_values = {}
        for redshift in unique_redshifts:
            indices = np.flatnonzero(np.isclose(redshifts, redshift))
            block_values[redshift] = block_chi2(predictions, means, covariance, indices)
        computed_full = sum(block_values.values())
        mismatch = computed_full - chain["chi2__BAO"]
        weights = chain["weight"]
        mismatch_mean = float(np.average(mismatch, weights=weights))
        mismatch_rms = float(np.sqrt(np.average((mismatch - mismatch_mean) ** 2, weights=weights)))
        calibration_rows.append(
            {
                "dataset": dataset_id,
                "mean_computed_minus_official_chi2": mismatch_mean,
                "rms_after_mean_removal": mismatch_rms,
            }
        )

        full_w0 = weighted_quantile(chain["w"], weights, (0.16, 0.5, 0.84))
        full_wa = weighted_quantile(chain["wa"], weights, (0.16, 0.5, 0.84))
        full_ess = effective_sample_size(weights)
        for redshift in unique_redshifts:
            log_weights = np.log(weights) + 0.5 * block_values[redshift]
            log_weights -= np.max(log_weights)
            removed_weights = np.exp(log_weights)
            w0 = weighted_quantile(chain["w"], removed_weights, (0.16, 0.5, 0.84))
            wa = weighted_quantile(chain["wa"], removed_weights, (0.16, 0.5, 0.84))
            label = config["bins"][f"{redshift:.3f}"]
            loo_rows.append(
                {
                    "dataset": dataset_id,
                    "dataset_label": dataset["label"],
                    "removed_bin": label,
                    "redshift": redshift,
                    "w0_median": w0[1],
                    "w0_shift": w0[1] - full_w0[1],
                    "wa_median": wa[1],
                    "wa_shift": wa[1] - full_wa[1],
                    "ess": effective_sample_size(removed_weights),
                    "ess_fraction": effective_sample_size(removed_weights) / full_ess,
                }
            )

        base = load_bestfit(dataset_id, "base")
        extended = load_bestfit(dataset_id, "base_w_wa")
        base_predictions = bao_predictions(parameter_arrays(base), redshifts, quantities, order)
        extended_predictions = bao_predictions(
            parameter_arrays(extended), redshifts, quantities, order
        )
        for redshift in unique_redshifts:
            indices = np.flatnonzero(np.isclose(redshifts, redshift))
            base_chi2 = float(block_chi2(base_predictions, means, covariance, indices)[0])
            extended_chi2 = float(
                block_chi2(extended_predictions, means, covariance, indices)[0]
            )
            fixed_rows.append(
                {
                    "dataset": dataset_id,
                    "dataset_label": dataset["label"],
                    "bin": config["bins"][f"{redshift:.3f}"],
                    "redshift": redshift,
                    "chi2_lcdm": base_chi2,
                    "chi2_w0wa": extended_chi2,
                    "delta_chi2_support": base_chi2 - extended_chi2,
                }
            )
    return loo_rows, fixed_rows, calibration_rows


def read_flat_covariance(path: Path, sample_count: int) -> np.ndarray:
    values = np.loadtxt(path)
    if values.size == sample_count * sample_count + 1 and int(values[0]) == sample_count:
        values = values[1:]
    return values.reshape(sample_count, sample_count)


def sn_data(config: dict):
    delimiter = config["delimiter"]
    requested = [config["z_column"], config["magnitude_column"]]
    if config["zhel_column"] != config["z_column"]:
        requested.append(config["zhel_column"])
    if config["error_column"]:
        requested.append(config["error_column"])
    columns = load_columns(resolve(config["data_file"]), tuple(requested), delimiter)
    zcmb = columns[config["z_column"]]
    zhel = columns.get(config["zhel_column"], zcmb)
    magnitude = columns[config["magnitude_column"]]
    covariance = read_flat_covariance(resolve(config["covariance_file"]), len(zcmb))
    if config["error_column"]:
        covariance = covariance.copy()
        covariance[np.diag_indices_from(covariance)] += columns[config["error_column"]] ** 2
    minimum_redshift = config["minimum_redshift"]
    if minimum_redshift is not None:
        mask = zcmb > float(minimum_redshift)
        zcmb = zcmb[mask]
        zhel = zhel[mask]
        magnitude = magnitude[mask]
        covariance = covariance[np.ix_(mask, mask)]
    return zcmb, zhel, magnitude, covariance


def sn_lumdists(zcmb, zhel, parameters: dict[str, float], order: int = 64):
    arrays = {
        name: np.asarray([parameters[name]], dtype=float)
        for name in ("H0", "omegam", "w", "wa")
    }
    dm = np.asarray(
        [transverse_distance(float(z), arrays, order)[0] for z in zcmb], dtype=float
    )
    return 5.0 * np.log10((1.0 + zhel) * dm)


def marginalized_sn_chi2(
    magnitude: np.ndarray, model: np.ndarray, covariance: np.ndarray, keep: np.ndarray
) -> float:
    selected_covariance = covariance[np.ix_(keep, keep)]
    residual = magnitude[keep] - model[keep]
    factor = np.linalg.cholesky(selected_covariance)
    whitened_residual = np.linalg.solve(factor, residual)
    whitened_constant = np.linalg.solve(factor, np.ones(len(residual)))
    projection = np.dot(whitened_residual, whitened_constant)
    return float(
        np.dot(whitened_residual, whitened_residual)
        - projection**2 / np.dot(whitened_constant, whitened_constant)
    )


def sn_diagnostics(config: dict):
    edges = np.asarray(config["redshift_edges"], dtype=float)
    rows = []
    calibration = []
    for dataset_id, dataset_config in config["datasets"].items():
        zcmb, zhel, magnitude, covariance = sn_data(dataset_config)
        base = load_bestfit(dataset_id, "base")
        extended = load_bestfit(dataset_id, "base_w_wa")
        base_model = sn_lumdists(zcmb, zhel, base)
        extended_model = sn_lumdists(zcmb, zhel, extended)
        all_samples = np.ones(len(zcmb), dtype=bool)
        base_full = marginalized_sn_chi2(magnitude, base_model, covariance, all_samples)
        extended_full = marginalized_sn_chi2(
            magnitude, extended_model, covariance, all_samples
        )
        official_base = base.get("chi2__SN", math.nan)
        official_extended = extended.get("chi2__SN", math.nan)
        calibration.append(
            {
                "dataset": dataset_id,
                "samples": len(zcmb),
                "computed_base_chi2": base_full,
                "official_base_chi2": official_base,
                "computed_w0wa_chi2": extended_full,
                "official_w0wa_chi2": official_extended,
            }
        )
        full_support = base_full - extended_full
        for low, high in zip(edges[:-1], edges[1:]):
            removed = (zcmb >= low) & (zcmb < high)
            if not np.any(removed):
                continue
            keep = ~removed
            base_without = marginalized_sn_chi2(magnitude, base_model, covariance, keep)
            extended_without = marginalized_sn_chi2(
                magnitude, extended_model, covariance, keep
            )
            support_without = base_without - extended_without
            rows.append(
                {
                    "dataset": dataset_id,
                    "dataset_label": dataset_config["label"],
                    "z_low": low,
                    "z_high": high,
                    "removed_samples": int(np.sum(removed)),
                    "full_delta_chi2": full_support,
                    "delta_chi2_without_bin": support_without,
                    "bin_influence": full_support - support_without,
                }
            )
    return rows, calibration


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot_bao(rows: list[dict]) -> None:
    datasets = list(dict.fromkeys(row["dataset"] for row in rows))
    bins = list(dict.fromkeys(row["removed_bin"] for row in rows))
    colors = plt.cm.tab10(np.linspace(0, 1, len(bins)))
    figure, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True, constrained_layout=True)
    for axis, dataset in zip(axes.flat, datasets):
        selected = [row for row in rows if row["dataset"] == dataset]
        x = np.arange(len(selected))
        axis.bar(x - 0.18, [row["w0_shift"] for row in selected], 0.36, label="w0 shift")
        axis.bar(x + 0.18, [row["wa_shift"] for row in selected], 0.36, label="wa shift")
        for index, (row, color) in enumerate(zip(selected, colors)):
            axis.scatter(index, 0, color=color, s=18, zorder=3)
            axis.text(index, axis.get_ylim()[0] * 0.85, f"ESS {row['ess_fraction']:.2f}", rotation=90, ha="center", va="bottom", fontsize=6)
        axis.axhline(0, color="#333333", linewidth=0.8)
        axis.set_title(selected[0]["dataset_label"], fontsize=9)
        axis.set_xticks(x, [row["removed_bin"] for row in selected], rotation=40, ha="right", fontsize=7)
        axis.set_ylabel("posterior median shift")
    axes.flat[0].legend(frameon=False, fontsize=8)
    figure.savefig(RESULTS_DIR / "bao_leave_one_out.png", dpi=180)
    plt.close(figure)


def plot_sn(rows: list[dict]) -> None:
    datasets = list(dict.fromkeys(row["dataset"] for row in rows))
    figure, axes = plt.subplots(1, len(datasets), figsize=(12, 4), sharey=True, constrained_layout=True)
    for axis, dataset in zip(np.atleast_1d(axes), datasets):
        selected = [row for row in rows if row["dataset"] == dataset]
        labels = [f"{row['z_low']:g}-{row['z_high']:g}" for row in selected]
        values = [row["bin_influence"] for row in selected]
        colors = ["#bc6c25" if value >= 0 else "#577590" for value in values]
        axis.bar(np.arange(len(values)), values, color=colors)
        axis.axhline(0, color="#333333", linewidth=0.8)
        axis.set_xticks(np.arange(len(values)), labels, rotation=40, ha="right")
        axis.set_title(selected[0]["dataset_label"])
        axis.set_xlabel("removed redshift interval")
    np.atleast_1d(axes)[0].set_ylabel("fixed-fit influence on Delta chi2")
    figure.savefig(RESULTS_DIR / "sn_redshift_influence.png", dpi=180)
    plt.close(figure)


def write_markdown(bao_loo, bao_fixed, bao_calibration, sn_rows, sn_calibration):
    lines = [
        "# DESI DR2 redshift-resolved diagnostics",
        "",
        "## BAO chain calibration",
        "",
        "| Dataset | mean computed-official chi2 | residual RMS |",
        "|---|---:|---:|",
    ]
    for row in bao_calibration:
        lines.append(
            f"| {row['dataset']} | {row['mean_computed_minus_official_chi2']:.4f} | {row['rms_after_mean_removal']:.4f} |"
        )
    lines.extend(
        [
            "",
            "## BAO fixed-best-fit support by redshift bin",
            "",
            "Positive Delta chi2 supports w0waCDM over LambdaCDM at the two full-data best fits.",
            "",
            "| Dataset | Bin | z | Delta chi2 |",
            "|---|---|---:|---:|",
        ]
    )
    for row in bao_fixed:
        lines.append(
            f"| {row['dataset']} | {row['bin']} | {row['redshift']:.3f} | {row['delta_chi2_support']:.3f} |"
        )
    lines.extend(
        [
            "",
            "## Supernova likelihood calibration",
            "",
            "| Dataset | N | computed/official LambdaCDM chi2 | computed/official w0wa chi2 |",
            "|---|---:|---:|---:|",
        ]
    )
    for row in sn_calibration:
        lines.append(
            f"| {row['dataset']} | {row['samples']} | {row['computed_base_chi2']:.3f}/{row['official_base_chi2']:.3f} | {row['computed_w0wa_chi2']:.3f}/{row['official_w0wa_chi2']:.3f} |"
        )
    lines.extend(
        [
            "",
            "## Supernova redshift-bin influence",
            "",
            "The influence is the full fixed-best-fit Delta chi2 minus the Delta chi2 after deleting the interval and re-marginalizing absolute magnitude. Cross-bin covariance means the rows are not additive.",
            "",
            "| Dataset | Removed z | N removed | Full Delta chi2 | Influence |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for row in sn_rows:
        lines.append(
            f"| {row['dataset']} | {row['z_low']:g}-{row['z_high']:g} | {row['removed_samples']} | {row['full_delta_chi2']:.3f} | {row['bin_influence']:.3f} |"
        )
    lines.extend(
        [
            "",
            "BAO leave-one-out posterior medians and effective sample sizes are in `bao_leave_one_out.csv`.",
            "",
        ]
    )
    (RESULTS_DIR / "summary.md").write_text("\n".join(lines), encoding="utf-8")


def print_key_results(bao_fixed, bao_calibration, sn_rows, sn_calibration):
    print("BAO calibration (computed minus official chi2; residual RMS):")
    for row in bao_calibration:
        print(
            f"  {row['dataset']}: mean={row['mean_computed_minus_official_chi2']:.4f}, rms={row['rms_after_mean_removal']:.4f}"
        )
    print("Strongest BAO bin at each joint best fit:")
    for dataset in dict.fromkeys(row["dataset"] for row in bao_fixed):
        selected = [row for row in bao_fixed if row["dataset"] == dataset]
        strongest = max(selected, key=lambda row: row["delta_chi2_support"])
        print(
            f"  {dataset}: {strongest['bin']} z={strongest['redshift']:.3f}, Delta chi2={strongest['delta_chi2_support']:.3f}"
        )
    print("SN calibration and strongest redshift interval:")
    for calibration in sn_calibration:
        dataset = calibration["dataset"]
        selected = [row for row in sn_rows if row["dataset"] == dataset]
        strongest = max(selected, key=lambda row: row["bin_influence"])
        print(
            f"  {dataset}: computed/official LCDM={calibration['computed_base_chi2']:.3f}/{calibration['official_base_chi2']:.3f}, "
            f"w0wa={calibration['computed_w0wa_chi2']:.3f}/{calibration['official_w0wa_chi2']:.3f}; "
            f"strongest z={strongest['z_low']:g}-{strongest['z_high']:g}, influence={strongest['bin_influence']:.3f}"
        )


def main():
    config = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    chain_manifest = json.loads(CHAIN_MANIFEST_PATH.read_text(encoding="utf-8"))
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    bao_loo, bao_fixed, bao_calibration = bao_diagnostics(
        config["bao_data"], chain_manifest
    )
    sn_rows, sn_calibration = sn_diagnostics(config["sn_data"])
    write_csv(RESULTS_DIR / "bao_leave_one_out.csv", bao_loo)
    write_csv(RESULTS_DIR / "bao_fixed_bestfit_influence.csv", bao_fixed)
    write_csv(RESULTS_DIR / "bao_calibration.csv", bao_calibration)
    write_csv(RESULTS_DIR / "sn_redshift_influence.csv", sn_rows)
    write_csv(RESULTS_DIR / "sn_calibration.csv", sn_calibration)
    plot_bao(bao_loo)
    plot_sn(sn_rows)
    write_markdown(bao_loo, bao_fixed, bao_calibration, sn_rows, sn_calibration)
    print_key_results(bao_fixed, bao_calibration, sn_rows, sn_calibration)
    print(f"wrote redshift diagnostics to {RESULTS_DIR}")


if __name__ == "__main__":
    main()

