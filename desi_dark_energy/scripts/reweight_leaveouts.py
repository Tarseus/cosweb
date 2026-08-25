#!/usr/bin/env python3
"""Importance-reweight the official DESI DR2 DES-Y5 w0wa chains.

The target variants remove Foundation SNe, the z_eff=0.706 LRG BAO point,
or both. This is likelihood-ratio importance reweighting of the official
chain, not an independently sampled MCMC run.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve


C_KMS = 299792.458
ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT / "desi_dark_energy"
CHAIN_DIR = PROJECT / "data" / "official" / "desy5" / "cobaya"
SN_DIR = ROOT / "repositories" / "sn_data" / "DESY5"
BAO_DIR = ROOT / "repositories" / "bao_data" / "desi_bao_dr2"
OUT = PROJECT / "results" / "leaveout_reweighting"


def load_chains() -> pd.DataFrame:
    frames = []
    for path in sorted(CHAIN_DIR.glob("chain.*.txt")):
        with path.open("r", encoding="utf-8") as handle:
            names = handle.readline().removeprefix("#").split()
        frames.append(pd.read_csv(path, sep=r"\s+", comment="#", names=names))
    if not frames:
        raise FileNotFoundError(f"No chains found under {CHAIN_DIR}")
    return pd.concat(frames, ignore_index=True)


def load_covariance(path: Path, n: int) -> np.ndarray:
    values = np.loadtxt(path)
    if values.size == n * n + 1 and int(values[0]) == n:
        values = values[1:]
    if values.size != n * n:
        raise ValueError(f"Expected {n*n} covariance values, found {values.size}")
    return values.reshape(n, n)


def background_batches(
    chains: pd.DataFrame, knots: np.ndarray, z_lrg: float, zmax: float, batch_size: int = 1000
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return comoving distances at knots/LRG and E(z_lrg), without c/H0."""
    n = len(chains)
    grid = np.linspace(0.0, zmax, 1025)
    zp1 = 1.0 + grid
    knot_pos = knots / zmax * (len(grid) - 1)
    knot_lo = np.floor(knot_pos).astype(int)
    knot_frac = knot_pos - knot_lo
    lrg_pos = z_lrg / zmax * (len(grid) - 1)
    lrg_lo = int(np.floor(lrg_pos))
    lrg_frac = lrg_pos - lrg_lo

    dc_knots = np.empty((n, len(knots)))
    dc_lrg = np.empty(n)
    e_lrg = np.empty(n)
    for start in range(0, n, batch_size):
        stop = min(start + batch_size, n)
        block = chains.iloc[start:stop]
        om = block["omegam"].to_numpy()[:, None]
        ode = block["omegal"].to_numpy()[:, None]
        orad = 1.0 - om - ode
        w0 = block["w"].to_numpy()[:, None]
        wa = block["wa"].to_numpy()[:, None]
        de = ode * zp1[None, :] ** (3.0 * (1.0 + w0 + wa)) * np.exp(
            -3.0 * wa * grid[None, :] / zp1[None, :]
        )
        e2 = om * zp1[None, :] ** 3 + orad * zp1[None, :] ** 4 + de
        inv_e = 1.0 / np.sqrt(e2)
        dc = cumulative_trapezoid(inv_e, grid, axis=1, initial=0.0)
        dc_knots[start:stop] = (
            dc[:, knot_lo] * (1.0 - knot_frac)[None, :]
            + dc[:, knot_lo + 1] * knot_frac[None, :]
        )
        dc_lrg[start:stop] = dc[:, lrg_lo] * (1.0 - lrg_frac) + dc[:, lrg_lo + 1] * lrg_frac

        zl1 = 1.0 + z_lrg
        de_lrg = ode[:, 0] * zl1 ** (3.0 * (1.0 + w0[:, 0] + wa[:, 0])) * np.exp(
            -3.0 * wa[:, 0] * z_lrg / zl1
        )
        e_lrg[start:stop] = np.sqrt(
            om[:, 0] * zl1**3 + orad[:, 0] * zl1**4 + de_lrg
        )
    return dc_knots, dc_lrg, e_lrg


def reference_distances(z: np.ndarray, zmax: float) -> np.ndarray:
    grid = np.linspace(0.0, zmax, 200_001)
    e = np.sqrt(0.3 * (1.0 + grid) ** 3 + 0.7)
    dc = cumulative_trapezoid(1.0 / e, grid, initial=0.0)
    return np.interp(z, grid, dc)


def foundation_leaveout_coefficients(
    frame: pd.DataFrame, covariance: np.ndarray, knots: np.ndarray
) -> tuple[np.ndarray, np.ndarray, float, np.ndarray, float, float]:
    """Precompute the quadratic form for the no-Foundation SN likelihood."""
    survey = frame["IDSURVEY"].to_numpy(dtype=int)
    remove = survey == 150
    keep = ~remove
    z = frame["zHD"].to_numpy(dtype=float)
    zhel = frame["zHEL"].to_numpy(dtype=float)
    mu = frame["MU"].to_numpy(dtype=float)
    zmax = float(z.max()) * 1.002

    dc_ref_data = reference_distances(z, zmax)
    mu_ref = 5.0 * np.log10((1.0 + zhel) * dc_ref_data)
    r0 = (mu - mu_ref)[keep]
    basis = CubicSpline(knots, np.eye(len(knots)), axis=0)(z[keep])
    one = np.ones(keep.sum())
    x = np.column_stack((r0, one, basis))

    factor = cho_factor(covariance, lower=True, check_finite=False)
    precision = cho_solve(factor, np.eye(len(frame)), check_finite=False)
    p_rr = precision[np.ix_(keep, keep)]
    p_rg = precision[np.ix_(keep, remove)]
    p_gg = precision[np.ix_(remove, remove)]
    qx = p_rr @ x - p_rg @ np.linalg.solve(p_gg, p_rg.T @ x)

    q_r0 = qx[:, 0]
    q_one = qx[:, 1]
    q_basis = qx[:, 2:]
    a = basis.T @ q_basis
    b = basis.T @ q_r0
    c = float(r0 @ q_r0)
    u = basis.T @ q_one
    v = float(one @ q_r0)
    s = float(one @ q_one)
    return a, b, c, u, v, s


def no_foundation_chi2(
    delta_knots: np.ndarray,
    coefficients: tuple[np.ndarray, np.ndarray, float, np.ndarray, float, float],
) -> np.ndarray:
    a, b, c, u, v, s = coefficients
    quadratic = np.sum((delta_knots @ a) * delta_knots, axis=1)
    rqr = c - 2.0 * (delta_knots @ b) + quadratic
    one_q_r = v - delta_knots @ u
    return rqr - one_q_r**2 / s


def normalized_weights(log_weights: np.ndarray) -> tuple[np.ndarray, float, float]:
    shifted = log_weights - np.max(log_weights)
    weights = np.exp(shifted)
    weights /= weights.sum()
    ess = 1.0 / np.sum(weights**2)
    max_fraction = float(weights.max())
    return weights, float(ess), max_fraction


def weighted_quantile(values: np.ndarray, weights: np.ndarray, probs: tuple[float, ...]) -> np.ndarray:
    order = np.argsort(values)
    sorted_values = values[order]
    cumulative = np.cumsum(weights[order])
    cumulative /= cumulative[-1]
    return np.interp(probs, cumulative, sorted_values)


def posterior_rows(
    chains: pd.DataFrame, variants: dict[str, np.ndarray]
) -> tuple[list[dict[str, object]], dict[str, tuple[float, float, float]]]:
    rows: list[dict[str, object]] = []
    diagnostics: dict[str, tuple[float, float, float]] = {}
    parameters = ("w", "wa", "omegam", "H0")
    for name, log_weights in variants.items():
        weights, ess, max_fraction = normalized_weights(log_weights)
        w_pair = chains[["w", "wa"]].to_numpy()
        mean_pair = np.average(w_pair, axis=0, weights=weights)
        centered = w_pair - mean_pair
        covariance = (centered * weights[:, None]).T @ centered
        offset = mean_pair - np.array([-1.0, 0.0])
        gaussian_distance = float(np.sqrt(offset @ np.linalg.solve(covariance, offset)))
        diagnostics[name] = (ess, max_fraction, gaussian_distance)
        for parameter in parameters:
            values = chains[parameter].to_numpy()
            q16, median, q84 = weighted_quantile(values, weights, (0.16, 0.5, 0.84))
            rows.append(
                {
                    "variant": name,
                    "parameter": parameter,
                    "mean": float(np.average(values, weights=weights)),
                    "q16": float(q16),
                    "median": float(median),
                    "q84": float(q84),
                    "ess": ess,
                    "ess_fraction": ess / len(chains),
                    "max_weight_fraction": max_fraction,
                    "lcdm_gaussian_distance_2d": gaussian_distance,
                }
            )
    return rows, diagnostics


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    chains = load_chains()
    frame = pd.read_csv(SN_DIR / "DES-SN5YR_HD.csv", comment="#")
    n_sn = len(frame)
    covariance = load_covariance(SN_DIR / "covsys_000.txt", n_sn)
    covariance[np.diag_indices(n_sn)] += frame["MUERR_FINAL"].to_numpy(dtype=float) ** 2

    z_data = frame["zHD"].to_numpy(dtype=float)
    knots = np.linspace(float(z_data.min()), float(z_data.max()), 48)
    zmax = max(float(z_data.max()) * 1.002, 0.71)
    dc_knots, dc_lrg, e_lrg = background_batches(chains, knots, 0.706, zmax)
    dc_ref_knots = reference_distances(knots, zmax)
    delta_knots = 5.0 * np.log10(dc_knots / dc_ref_knots[None, :])

    coefficients = foundation_leaveout_coefficients(frame, covariance, knots)
    chi2_no_foundation = no_foundation_chi2(delta_knots, coefficients)
    chi2_full_sn = chains["chi2__SN"].to_numpy(dtype=float)
    log_ratio_no_foundation = 0.5 * (chi2_full_sn - chi2_no_foundation)

    mean_file = BAO_DIR / "desi_gaussian_bao_LRG_GCcomb_z0.6-0.8_mean.txt"
    cov_file = BAO_DIR / "desi_gaussian_bao_LRG_GCcomb_z0.6-0.8_cov.txt"
    bao_mean = np.loadtxt(mean_file, usecols=(0, 1))[:, 1]
    bao_precision = np.linalg.inv(np.loadtxt(cov_file))
    scale = C_KMS / chains["H0"].to_numpy() / chains["rdrag"].to_numpy()
    prediction = np.column_stack((scale * dc_lrg, scale / e_lrg))
    bao_residual = prediction - bao_mean[None, :]
    chi2_lrg = np.sum((bao_residual @ bao_precision) * bao_residual, axis=1)
    log_ratio_no_lrg = 0.5 * chi2_lrg

    base_log_weight = np.log(chains["weight"].to_numpy(dtype=float))
    variants = {
        "baseline": base_log_weight,
        "no_foundation": base_log_weight + log_ratio_no_foundation,
        "no_lrg_z0p706": base_log_weight + log_ratio_no_lrg,
        "no_foundation_no_lrg": base_log_weight + log_ratio_no_foundation + log_ratio_no_lrg,
    }
    rows, diagnostics = posterior_rows(chains, variants)
    with (OUT / "posterior_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    saved = {parameter: chains[parameter].to_numpy() for parameter in ("w", "wa", "omegam", "H0")}
    saved["chi2_lrg_z0p706"] = chi2_lrg
    saved["chi2_no_foundation_sn"] = chi2_no_foundation
    for name, log_weights in variants.items():
        saved[f"weight_{name}"] = normalized_weights(log_weights)[0]
    np.savez_compressed(OUT / "reweighted_samples.npz", **saved)

    lookup = {(row["variant"], row["parameter"]): row for row in rows}
    lines = [
        "# DESI DR2 DES-Y5 leave-out posterior reweighting",
        "",
        "These are likelihood-ratio importance-reweighted official MCMC samples, not independent MCMC runs.",
        "",
        "| Variant | w0 median (16%,84%) | wa median (16%,84%) | ESS | ESS fraction | max weight | Gaussian LCDM distance |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for name in variants:
        w0 = lookup[(name, "w")]
        wa = lookup[(name, "wa")]
        ess, max_fraction, distance = diagnostics[name]
        lines.append(
            f"| {name} | {w0['median']:.4f} ({w0['q16']:.4f},{w0['q84']:.4f}) | "
            f"{wa['median']:.4f} ({wa['q16']:.4f},{wa['q84']:.4f}) | {ess:.0f} | "
            f"{ess/len(chains):.3f} | {max_fraction:.4f} | {distance:.3f} |"
        )
    lines += [
        "",
        "## Method limits",
        "",
        "- Foundation removal uses the full DES-Y5 covariance principal submatrix and re-marginalizes the common magnitude offset.",
        "- The smooth SN distance-redshift relation is represented by a 48-node cubic spline; likelihood determinants omitted from ratios are cosmology-independent constants.",
        "- LRG removal divides out the official two-dimensional z_eff=0.706 Gaussian BAO likelihood.",
        "- Low ESS or a large maximum normalized weight indicates inadequate overlap with the target posterior and invalidates strong conclusions from that variant.",
        "",
        "## Provenance",
        "",
        "- Parent samples: official DESI DR2 DES-Y5 Cobaya chains.",
        "- SN data: sn_data commit 61d96434cafc2770928322c38e5a750e686368ae.",
        "- BAO data: bao_data commit bb0c1c9009dc76d1391300e169e8df38fd1096db.",
    ]
    (OUT / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"samples={len(chains)} foundation={int((frame['IDSURVEY'] == 150).sum())}")
    print(
        f"log_ratio_foundation_range={log_ratio_no_foundation.min():.3f},{log_ratio_no_foundation.max():.3f} "
        f"chi2_lrg_range={chi2_lrg.min():.3f},{chi2_lrg.max():.3f}"
    )
    for name in variants:
        w0 = lookup[(name, "w")]
        wa = lookup[(name, "wa")]
        ess, max_fraction, distance = diagnostics[name]
        print(
            f"variant={name} w0={w0['median']:.4f}[{w0['q16']:.4f},{w0['q84']:.4f}] "
            f"wa={wa['median']:.4f}[{wa['q16']:.4f},{wa['q84']:.4f}] "
            f"ESS={ess:.0f} ESSfrac={ess/len(chains):.3f} maxw={max_fraction:.5f} "
            f"LCDM2D={distance:.3f}"
        )


if __name__ == "__main__":
    main()
