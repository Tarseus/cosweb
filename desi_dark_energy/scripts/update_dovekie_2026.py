#!/usr/bin/env python3
"""Replace DES-Y5 with DES-Dovekie in the 2025 DESI DR2 chain.

This diagnostic uses the public DES-Dovekie Hubble diagram and compressed
inverse covariance from the pinned sn_data snapshot.  It reports the
supernova-only update and its combination with the 2026 Lyman-alpha
full-shape importance update.  The 2025 CMB likelihood remains fixed.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve

from reweight_leaveouts import (
    background_batches,
    load_chains,
    load_covariance,
    normalized_weights,
    posterior_rows,
    reference_distances,
)


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT / "desi_dark_energy"
SN_ROOT = ROOT / "repositories" / "sn_data"
OLD_SN = SN_ROOT / "DESY5"
NEW_SN = SN_ROOT / "DES-Dovekie"
LYA_UPDATE = PROJECT / "results" / "lya_fullshape_2026" / "desy5_reweighted.npz"
OUT = PROJECT / "results" / "dovekie_2026"


def marginalize_offset(precision: np.ndarray) -> np.ndarray:
    one = np.ones(precision.shape[0])
    p_one = precision @ one
    return precision - np.outer(p_one, p_one) / (one @ p_one)


def load_dovekie_precision(path: Path) -> np.ndarray:
    packed = np.load(path)
    n = int(packed[packed.files[0]][0])
    precision = np.zeros((n, n), dtype=float)
    precision[np.triu_indices(n)] = packed[packed.files[1]]
    lower = np.tril_indices(n, -1)
    precision[lower] = precision.T[lower]
    return marginalize_offset(precision)


def load_desy5_precision(frame: pd.DataFrame) -> np.ndarray:
    covariance = load_covariance(OLD_SN / "covsys_000.txt", len(frame))
    covariance[np.diag_indices(len(frame))] += frame["MUERR_FINAL"].to_numpy() ** 2
    factor = cho_factor(covariance, lower=True, check_finite=False)
    precision = cho_solve(factor, np.eye(len(frame)), check_finite=False)
    return marginalize_offset(precision)


def quadratic_coefficients(
    frame: pd.DataFrame,
    precision: np.ndarray,
    knots: np.ndarray,
    magnitude_column: str,
    error_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, float]:
    if error_mask is None:
        error_mask = np.ones(len(frame), dtype=bool)
    selected = frame.loc[error_mask]
    z = selected["zHD"].to_numpy(dtype=float)
    zhel = selected["zHEL"].to_numpy(dtype=float)
    magnitude = selected[magnitude_column].to_numpy(dtype=float)
    zmax = float(knots[-1])
    reference = reference_distances(z, zmax)
    residual_reference = magnitude - 5.0 * np.log10((1.0 + zhel) * reference)
    basis = CubicSpline(knots, np.eye(len(knots)), axis=0)(z)
    p_basis = precision @ basis
    p_residual = precision @ residual_reference
    return (
        basis.T @ p_basis,
        basis.T @ p_residual,
        float(residual_reference @ p_residual),
    )


def quadratic_chi2(
    delta_knots: np.ndarray, coefficients: tuple[np.ndarray, np.ndarray, float]
) -> np.ndarray:
    matrix, linear, constant = coefficients
    quadratic = np.sum((delta_knots @ matrix) * delta_knots, axis=1)
    return constant - 2.0 * (delta_knots @ linear) + quadratic


def write_rows(rows: list[dict[str, object]]) -> None:
    with (OUT / "posterior_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fmt(row: dict[str, object]) -> str:
    return f"{row['median']:.4f} ({row['q16']:.4f},{row['q84']:.4f})"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    chains = load_chains()
    old_frame = pd.read_csv(OLD_SN / "DES-SN5YR_HD.csv", comment="#")
    new_frame = pd.read_csv(NEW_SN / "DES-Dovekie_HD.csv", comment="#")
    new_mask = new_frame["zHD"].to_numpy(dtype=float) > 0.01
    if not np.all(new_mask):
        new_frame = new_frame.loc[new_mask].reset_index(drop=True)

    zmin = min(float(old_frame["zHD"].min()), float(new_frame["zHD"].min()))
    data_zmax = max(float(old_frame["zHD"].max()), float(new_frame["zHD"].max()))
    integration_zmax = data_zmax * 1.002
    knots = np.linspace(zmin, data_zmax, 64)
    dc_knots, _, _ = background_batches(chains, knots, 0.706, integration_zmax)
    dc_reference = reference_distances(knots, integration_zmax)
    delta_knots = 5.0 * np.log10(dc_knots / dc_reference[None, :])

    old_precision = load_desy5_precision(old_frame)
    new_precision = load_dovekie_precision(NEW_SN / "covtot_inv_000.npz")
    if new_precision.shape != (len(new_frame), len(new_frame)):
        raise ValueError(
            f"Dovekie precision shape {new_precision.shape} != data length {len(new_frame)}"
        )
    old_coefficients = quadratic_coefficients(old_frame, old_precision, knots, "MU")
    new_coefficients = quadratic_coefficients(new_frame, new_precision, knots, "MU")
    computed_old_chi2 = quadratic_chi2(delta_knots, old_coefficients)
    new_chi2 = quadratic_chi2(delta_knots, new_coefficients)
    official_old_chi2 = chains["chi2__SN"].to_numpy(dtype=float)

    base_weight = chains["weight"].to_numpy(dtype=float)
    calibration = computed_old_chi2 - official_old_chi2
    calibration_mean = float(np.average(calibration, weights=base_weight))
    calibration_rms = float(
        np.sqrt(np.average((calibration - calibration_mean) ** 2, weights=base_weight))
    )
    if calibration_rms > 0.01:
        raise RuntimeError(f"DES-Y5 spline calibration RMS is too large: {calibration_rms}")

    lya = np.load(LYA_UPDATE)
    if len(lya["chi2_lya_bao_only_2025"]) != len(chains):
        raise ValueError("Lyman-alpha update and DES-Y5 chain lengths differ")
    log_ratio_lya = 0.5 * (
        lya["chi2_lya_bao_only_2025"] - lya["chi2_lya_fullshape_2026"]
    )
    log_ratio_dovekie = 0.5 * (official_old_chi2 - new_chi2)
    base_log_weight = np.log(base_weight)
    variants = {
        "baseline_2025": base_log_weight,
        "lya_fullshape_only": base_log_weight + log_ratio_lya,
        "dovekie_only": base_log_weight + log_ratio_dovekie,
        "lya_fullshape_and_dovekie": base_log_weight + log_ratio_lya + log_ratio_dovekie,
    }
    rows, diagnostics = posterior_rows(chains, variants)
    write_rows(rows)

    saved = {name: chains[name].to_numpy() for name in ("w", "wa", "omegam", "H0")}
    saved["chi2_desy5_official"] = official_old_chi2
    saved["chi2_dovekie"] = new_chi2
    for name, log_weights in variants.items():
        saved[f"weight_{name}"] = normalized_weights(log_weights)[0]
    np.savez_compressed(OUT / "reweighted_samples.npz", **saved)

    lookup = {(row["variant"], row["parameter"]): row for row in rows}
    lines = [
        "# DESI DR2 DES-Dovekie and 2026 Lyman-alpha update",
        "",
        "This diagnostic starts from the official 2025 DESI+CMB+DES-Y5 w0waCDM",
        "chain. It separately replaces DES-Y5 with DES-Dovekie and replaces the",
        "Lyman-alpha BAO-only likelihood with the 2026 full-shape likelihood.",
        "The 2025 CMB likelihood is held fixed.",
        "",
        "| Variant | w0 median (16%,84%) | wa median (16%,84%) | Omega_m median (16%,84%) | ESS | ESS retention | max weight | Gaussian LCDM distance |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    baseline_ess = diagnostics["baseline_2025"][0]
    for name in variants:
        w0 = lookup[(name, "w")]
        wa = lookup[(name, "wa")]
        omegam = lookup[(name, "omegam")]
        ess, max_weight, distance = diagnostics[name]
        lines.append(
            f"| {name} | {fmt(w0)} | {fmt(wa)} | {fmt(omegam)} | {ess:.0f} | "
            f"{ess/baseline_ess:.3f} | {max_weight:.4f} | {distance:.3f} |"
        )
    lines += [
        "",
        "## Numerical validation",
        "",
        f"- The 64-knot distance interpolation reproduces the official DES-Y5",
        f"  per-sample chi2 up to an irrelevant mean offset, with residual RMS",
        f"  {calibration_rms:.6g}.",
        "- The Dovekie inverse covariance is unpacked and absolute-magnitude",
        "  marginalized following the public Cobaya DESDovekie likelihood.",
        "- Low ESS or a concentrated maximum weight limits posterior conclusions.",
        "",
        "## Interpretation boundary",
        "",
        "This is still importance sampling, not an independently converged chain.",
        "The 2026 DESI paper also updates the CMB likelihood and therefore remains",
        "the authoritative source for its quoted parameter constraints and model",
        "significances. This experiment isolates which direction and how strongly",
        "the public DES-Dovekie and Lyman-alpha updates move the 2025 posterior.",
        "",
        "## Provenance",
        "",
        "- Parent chain: DESI DR2 BAO+CMB+DES-Y5, 2025 official release v1.0.",
        "- DES-Dovekie data: pinned sn_data commit",
        "  61d96434cafc2770928322c38e5a750e686368ae.",
        "- Lyman-alpha update: arXiv:2607.27410v3, equation 26.",
        "- DES-Dovekie likelihood format: Cobaya 3.6.1 DESDovekie implementation.",
        "",
    ]
    (OUT / "summary.md").write_text("\n".join(lines), encoding="utf-8")

    print(
        f"DES-Y5 calibration mean={calibration_mean:.6f} rms={calibration_rms:.6g} "
        f"N_old={len(old_frame)} N_new={len(new_frame)}"
    )
    for name in variants:
        w0 = lookup[(name, "w")]
        wa = lookup[(name, "wa")]
        ess, max_weight, distance = diagnostics[name]
        print(
            f"{name}: w0={w0['median']:.4f} wa={wa['median']:.4f} "
            f"ESSret={ess/baseline_ess:.3f} maxw={max_weight:.5f} LCDM2D={distance:.3f}"
        )
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
