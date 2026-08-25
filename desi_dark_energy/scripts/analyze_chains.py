#!/usr/bin/env python3
"""Summarize official DESI w0wa chains and best-fit improvements."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from statistics import NormalDist

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


PROJECT_DIR = Path(__file__).resolve().parents[1]
MANIFEST = PROJECT_DIR / "config" / "datasets.json"
DATA_DIR = PROJECT_DIR / "data" / "official"
RESULTS_DIR = PROJECT_DIR / "results"
COLORS = ("#1b4965", "#ca6702", "#6a994e", "#9b2226")


def header_names(path: Path) -> list[str]:
    with path.open(encoding="utf-8") as handle:
        header = handle.readline().strip()
    if not header.startswith("#"):
        raise ValueError(f"missing Cobaya header in {path}")
    return header[1:].split()


def load_columns(path: Path, requested: tuple[str, ...]) -> dict[str, np.ndarray]:
    names = header_names(path)
    missing = [name for name in requested if name not in names]
    if missing:
        raise ValueError(f"missing columns {missing} in {path}")
    indices = [names.index(name) for name in requested]
    values = np.loadtxt(path, comments="#", usecols=indices, ndmin=2)
    return {name: values[:, index] for index, name in enumerate(requested)}


def load_chain(dataset_id: str) -> dict[str, np.ndarray]:
    parts = [
        load_columns(DATA_DIR / dataset_id / "cobaya" / f"chain.{number}.txt", ("weight", "w", "wa"))
        for number in range(1, 5)
    ]
    return {
        name: np.concatenate([part[name] for part in parts])
        for name in ("weight", "w", "wa")
    }


def load_bestfit_chi2(dataset_id: str, model: str) -> float:
    path = DATA_DIR / dataset_id / "iminuit" / model / "bestfit.minimum.txt"
    return float(load_columns(path, ("chi2",))["chi2"][0])


def weighted_quantile(values: np.ndarray, weights: np.ndarray, probabilities) -> np.ndarray:
    order = np.argsort(values)
    sorted_values = values[order]
    sorted_weights = weights[order]
    cumulative = np.cumsum(sorted_weights) - 0.5 * sorted_weights
    cumulative /= np.sum(sorted_weights)
    return np.interp(probabilities, cumulative, sorted_values)


def gaussian_smooth_2d(histogram: np.ndarray, sigma: float = 1.2) -> np.ndarray:
    radius = max(1, int(math.ceil(4 * sigma)))
    coordinates = np.arange(-radius, radius + 1)
    kernel = np.exp(-0.5 * (coordinates / sigma) ** 2)
    kernel /= kernel.sum()
    horizontal = np.apply_along_axis(lambda row: np.convolve(row, kernel, mode="same"), 1, histogram)
    return np.apply_along_axis(lambda column: np.convolve(column, kernel, mode="same"), 0, horizontal)


def contour_thresholds(density: np.ndarray) -> tuple[float, float]:
    ordered = np.sort(density.ravel())[::-1]
    cumulative = np.cumsum(ordered)
    cumulative /= cumulative[-1]

    def threshold(probability: float) -> float:
        return float(ordered[min(np.searchsorted(cumulative, probability), len(ordered) - 1)])

    return threshold(0.95), threshold(0.68)


def sigma_from_delta_chi2(delta_chi2: float) -> float:
    if delta_chi2 <= 0:
        return 0.0
    p_value = math.exp(-0.5 * delta_chi2)  # chi-square survival function for 2 dof
    return NormalDist().inv_cdf(1.0 - p_value / 2.0)


def summarize(dataset: dict, chain: dict[str, np.ndarray]) -> dict[str, float | str]:
    weights = chain["weight"]
    w16, w50, w84 = weighted_quantile(chain["w"], weights, (0.16, 0.50, 0.84))
    wa16, wa50, wa84 = weighted_quantile(chain["wa"], weights, (0.16, 0.50, 0.84))
    base_chi2 = load_bestfit_chi2(dataset["id"], "base")
    w0wa_chi2 = load_bestfit_chi2(dataset["id"], "base_w_wa")
    delta = base_chi2 - w0wa_chi2
    return {
        "id": dataset["id"],
        "label": dataset["label"],
        "samples": len(weights),
        "w0_median": w50,
        "w0_minus": w50 - w16,
        "w0_plus": w84 - w50,
        "wa_median": wa50,
        "wa_minus": wa50 - wa16,
        "wa_plus": wa84 - wa50,
        "chi2_lcdm": base_chi2,
        "chi2_w0wa": w0wa_chi2,
        "delta_chi2": delta,
        "wilks_sigma_2dof": sigma_from_delta_chi2(delta),
    }


def write_csv(summaries: list[dict[str, float | str]]) -> None:
    path = RESULTS_DIR / "summary.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)


def write_markdown(summaries: list[dict[str, float | str]]) -> None:
    lines = [
        "# DESI DR2 dynamic dark-energy chain summary",
        "",
        "| Dataset | w0 (68%) | wa (68%) | Delta chi2 | Wilks sigma (2 dof) |",
        "|---|---:|---:|---:|---:|",
    ]
    for result in summaries:
        lines.append(
            "| {label} | {w0_median:.3f} -{w0_minus:.3f}/+{w0_plus:.3f} | "
            "{wa_median:.3f} -{wa_minus:.3f}/+{wa_plus:.3f} | "
            "{delta_chi2:.3f} | {wilks_sigma_2dof:.2f} |".format(**result)
        )
    lines.extend(
        [
            "",
            "The sigma column converts the best-fit Delta chi2 using a chi-square",
            "distribution with two additional parameters. It is a Wilks-theorem",
            "diagnostic and not a model posterior probability.",
            "",
        ]
    )
    (RESULTS_DIR / "summary.md").write_text("\n".join(lines), encoding="utf-8")


def plot_contours(datasets: list[dict], chains: dict[str, dict[str, np.ndarray]]) -> None:
    w_limits = []
    wa_limits = []
    for dataset in datasets:
        chain = chains[dataset["id"]]
        w_limits.append(weighted_quantile(chain["w"], chain["weight"], (0.002, 0.998)))
        wa_limits.append(weighted_quantile(chain["wa"], chain["weight"], (0.002, 0.998)))
    w_range = (min(limit[0] for limit in w_limits), max(limit[1] for limit in w_limits))
    wa_range = (min(limit[0] for limit in wa_limits), max(limit[1] for limit in wa_limits))

    figure, axis = plt.subplots(figsize=(8.0, 6.4), constrained_layout=True)
    for dataset, color in zip(datasets, COLORS):
        chain = chains[dataset["id"]]
        histogram, w_edges, wa_edges = np.histogram2d(
            chain["w"],
            chain["wa"],
            bins=140,
            range=(w_range, wa_range),
            weights=chain["weight"],
        )
        density = gaussian_smooth_2d(histogram)
        level95, level68 = contour_thresholds(density)
        w_centers = 0.5 * (w_edges[:-1] + w_edges[1:])
        wa_centers = 0.5 * (wa_edges[:-1] + wa_edges[1:])
        axis.contour(
            w_centers,
            wa_centers,
            density.T,
            levels=(level95, level68),
            colors=(color, color),
            linewidths=(1.1, 2.0),
            linestyles=("--", "-"),
        )
        axis.plot([], [], color=color, linewidth=2, label=dataset["label"])

    axis.scatter([-1.0], [0.0], marker="*", s=150, color="#111111", label="LambdaCDM")
    axis.axvline(-1.0, color="#777777", linewidth=0.7, alpha=0.5)
    axis.axhline(0.0, color="#777777", linewidth=0.7, alpha=0.5)
    axis.set_xlabel(r"$w_0$")
    axis.set_ylabel(r"$w_a$")
    axis.set_title("DESI DR2 official w0waCDM chains")
    axis.legend(frameon=False, fontsize=8)
    axis.grid(alpha=0.15)
    figure.savefig(RESULTS_DIR / "w0_wa_contours.png", dpi=180)
    plt.close(figure)


def main() -> None:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    datasets = manifest["datasets"]
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    chains = {dataset["id"]: load_chain(dataset["id"]) for dataset in datasets}
    summaries = [summarize(dataset, chains[dataset["id"]]) for dataset in datasets]
    write_csv(summaries)
    write_markdown(summaries)
    plot_contours(datasets, chains)
    print(f"wrote results to {RESULTS_DIR}")


if __name__ == "__main__":
    main()

