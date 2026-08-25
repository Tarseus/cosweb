#!/usr/bin/env python3
"""Diagnose DES-Y5 low-z survey and covariance-mode influence.

This is a fixed-best-fit diagnostic, not a replacement for posterior refitting.
It compares the official DESI DR2 DES-Y5 LCDM and w0waCDM best fits while
analytically re-marginalizing the supernova absolute-magnitude offset.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.integrate import cumulative_trapezoid


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT / "desi_dark_energy"
SN_DIR = ROOT / "repositories" / "sn_data" / "DESY5"
OFFICIAL = PROJECT / "data" / "official" / "desy5" / "iminuit"
OUT = PROJECT / "results" / "lowz_lrg_diagnostics"

SURVEYS = {
    5: "CSP",
    10: "DES",
    61: "CfA1",
    62: "CfA2",
    63: "CfA3S",
    64: "CfA3K",
    65: "CfA4p2",
    66: "CfA4p3",
    150: "Foundation",
}

def read_bestfit(path: Path) -> dict[str, float]:
    """Read the official two-line iminuit minimum table."""
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if len(lines) != 2 or not lines[0].startswith("#"):
        raise ValueError(f"Unexpected minimum-table format in {path}")
    names = lines[0].removeprefix("#").split()
    values = [float(value) for value in lines[1].split()]
    if len(names) != len(values):
        raise ValueError(f"Header/value length mismatch in {path}: {len(names)} != {len(values)}")
    parsed = dict(zip(names, values))
    result = {"omegam": parsed["omegam"]}
    result["chi2_sn"] = parsed["chi2__SN"]
    if "w" in parsed:
        result["w0"] = parsed["w"]
    if "wa" in parsed:
        result["wa"] = parsed["wa"]
    return result


def load_covariance(path: Path, n: int) -> np.ndarray:
    values = np.loadtxt(path)
    if values.size == n * n + 1 and int(values[0]) == n:
        values = values[1:]
    if values.size != n * n:
        raise ValueError(f"Expected {n*n} covariance values, found {values.size}")
    return values.reshape(n, n)


def relative_distance_modulus(
    z_cosmo: np.ndarray, z_helio: np.ndarray, pars: dict[str, float], lcdm: bool
) -> np.ndarray:
    om = pars["omegam"]
    w0 = -1.0 if lcdm else pars.get("w0", -1.0)
    wa = 0.0 if lcdm else pars.get("wa", 0.0)
    grid = np.linspace(0.0, float(z_cosmo.max()) * 1.001, 200_001)
    zp1 = 1.0 + grid
    de = (1.0 - om) * zp1 ** (3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * grid / zp1)
    inv_e = 1.0 / np.sqrt(om * zp1**3 + de)
    dc = cumulative_trapezoid(inv_e, grid, initial=0.0)
    dl = (1.0 + z_helio) * np.interp(z_cosmo, grid, dc)
    return 5.0 * np.log10(dl)


def marginalized_chi2(residual: np.ndarray, precision: np.ndarray) -> float:
    one = np.ones(residual.size)
    pr = precision @ residual
    p1 = precision @ one
    return float(residual @ pr - (one @ pr) ** 2 / (one @ p1))


def marginalized_chi2_after_removal(
    residual: np.ndarray, precision: np.ndarray, remove: np.ndarray
) -> float:
    """Use the inverse-of-a-principal-submatrix identity after removing rows."""
    keep = ~remove
    p_rr = precision[np.ix_(keep, keep)]
    p_rg = precision[np.ix_(keep, remove)]
    p_gg = precision[np.ix_(remove, remove)]
    r = residual[keep]
    one = np.ones(r.size)

    def apply(x: np.ndarray) -> np.ndarray:
        return p_rr @ x - p_rg @ np.linalg.solve(p_gg, p_rg.T @ x)

    pr = apply(r)
    p1 = apply(one)
    return float(r @ pr - (one @ pr) ** 2 / (one @ p1))


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    frame = pd.read_csv(SN_DIR / "DES-SN5YR_HD.csv", comment="#")
    required = {"IDSURVEY", "zHD", "zHEL", "MU", "MUERR_FINAL"}
    missing = required.difference(frame.columns)
    if missing:
        raise ValueError(f"Missing Hubble-diagram columns: {sorted(missing)}")

    survey_id = frame["IDSURVEY"].to_numpy(dtype=int)
    z = frame["zHD"].to_numpy(dtype=float)
    z_helio = frame["zHEL"].to_numpy(dtype=float)
    mu = frame["MU"].to_numpy(dtype=float)
    muerr = frame["MUERR_FINAL"].to_numpy(dtype=float)
    n = len(frame)

    covariance = load_covariance(SN_DIR / "covsys_000.txt", n)
    covariance[np.diag_indices(n)] += muerr**2
    factor = cho_factor(covariance, lower=True, check_finite=False)
    precision = cho_solve(factor, np.eye(n), check_finite=False)

    lcdm_pars = read_bestfit(OFFICIAL / "base" / "bestfit.minimum.txt")
    w0wa_pars = read_bestfit(OFFICIAL / "base_w_wa" / "bestfit.minimum.txt")
    residual_lcdm = mu - relative_distance_modulus(z, z_helio, lcdm_pars, lcdm=True)
    residual_w0wa = mu - relative_distance_modulus(z, z_helio, w0wa_pars, lcdm=False)

    chi_lcdm = marginalized_chi2(residual_lcdm, precision)
    chi_w0wa = marginalized_chi2(residual_w0wa, precision)
    full_support = chi_lcdm - chi_w0wa
    official_support = lcdm_pars["chi2_sn"] - w0wa_pars["chi2_sn"]

    survey_rows: list[dict[str, object]] = []
    lowz_external = (survey_id != 10) & (z < 0.1)
    for sid in sorted(set(survey_id[lowz_external])):
        remove = survey_id == sid
        support_without = (
            marginalized_chi2_after_removal(residual_lcdm, precision, remove)
            - marginalized_chi2_after_removal(residual_w0wa, precision, remove)
        )
        survey_rows.append(
            {
                "survey_id": int(sid),
                "survey": SURVEYS.get(int(sid), f"ID{sid}"),
                "n_removed": int(remove.sum()),
                "z_min": float(z[remove].min()),
                "z_max": float(z[remove].max()),
                "full_delta_chi2": full_support,
                "delta_chi2_without_survey": support_without,
                "fixed_fit_influence": full_support - support_without,
            }
        )
    survey_rows.sort(key=lambda row: float(row["fixed_fit_influence"]), reverse=True)
    write_csv(OUT / "survey_leave_one_out.csv", survey_rows)

    # Low-z-only mode decomposition. Each model gets an independently fitted
    # magnitude offset in this 194-object subspace.
    idx = np.flatnonzero(lowz_external)
    cov_low = covariance[np.ix_(idx, idx)]
    evals, evecs = np.linalg.eigh(cov_low)
    low_factor = cho_factor(cov_low, lower=True, check_finite=False)
    low_precision = cho_solve(low_factor, np.eye(len(idx)), check_finite=False)
    one = np.ones(len(idx))

    def centered(residual: np.ndarray) -> np.ndarray:
        r = residual[idx]
        offset = (one @ (low_precision @ r)) / (one @ (low_precision @ one))
        return r - offset

    centered_lcdm = centered(residual_lcdm)
    centered_w0wa = centered(residual_w0wa)
    proj_lcdm = evecs.T @ centered_lcdm
    proj_w0wa = evecs.T @ centered_w0wa
    mode_support = (proj_lcdm**2 - proj_w0wa**2) / evals

    mode_rows: list[dict[str, object]] = []
    low_ids = survey_id[idx]
    rank = np.argsort(mode_support)[::-1]
    for order, mode in enumerate(rank, start=1):
        loadings = {
            int(sid): float(np.sum(evecs[low_ids == sid, mode] ** 2))
            for sid in set(low_ids)
        }
        dominant_id = max(loadings, key=loadings.get)
        mode_rows.append(
            {
                "rank": order,
                "mode_index": int(mode),
                "eigenvalue_mag2": float(evals[mode]),
                "delta_chi2": float(mode_support[mode]),
                "dominant_survey_id": dominant_id,
                "dominant_survey": SURVEYS.get(dominant_id, f"ID{dominant_id}"),
                "dominant_loading_fraction": loadings[dominant_id],
            }
        )
    write_csv(OUT / "lowz_covariance_modes.csv", mode_rows)

    lowz_support = marginalized_chi2(centered_lcdm, low_precision) - marginalized_chi2(
        centered_w0wa, low_precision
    )
    top_positive = [row for row in mode_rows if float(row["delta_chi2"]) > 0][:10]
    lines = [
        "# DES-Y5 low-redshift survey and covariance-mode diagnostic",
        "",
        "This is a fixed-official-best-fit influence diagnostic. It does not refit cosmological parameters.",
        "",
        "## Full-sample survey removal",
        "",
        f"Full DES-Y5 SN-only fixed-fit support: Delta chi2 = {full_support:.6f}.",
        f"Official minimum-file value: Delta chi2 = {official_support:.6f}; residual = {full_support - official_support:.6f}.",
        "",
        "| Survey | N | z range | influence on Delta chi2 | Delta chi2 after removal |",
        "|---|---:|---:|---:|---:|",
    ]
    for row in survey_rows:
        lines.append(
            f"| {row['survey']} | {row['n_removed']} | {row['z_min']:.4f}-{row['z_max']:.4f} | "
            f"{row['fixed_fit_influence']:.6f} | {row['delta_chi2_without_survey']:.6f} |"
        )
    lines += [
        "",
        "Positive influence means that removing the survey weakens the w0waCDM preference at the two fixed official best fits. Values are non-additive because the covariance and magnitude offset couple surveys.",
        "",
        "## External-low-z covariance modes",
        "",
        f"Objects: {len(idx)}; low-z-only Delta chi2 = {lowz_support:.6f}; mode sum = {mode_support.sum():.6f}.",
        "",
        "| Rank | Mode | Delta chi2 | eigenvalue (mag2) | dominant survey | loading |",
        "|---:|---:|---:|---:|---|---:|",
    ]
    for row in top_positive:
        lines.append(
            f"| {row['rank']} | {row['mode_index']} | {row['delta_chi2']:.6f} | "
            f"{row['eigenvalue_mag2']:.6e} | {row['dominant_survey']} | "
            f"{row['dominant_loading_fraction']:.3f} |"
        )
    lines += [
        "",
        "The mode decomposition is restricted to the external low-z covariance block and is not numerically equivalent to the full-sample survey-removal statistic.",
        "",
        "## Provenance",
        "",
        "- DES-Y5 distances and covariance: repositories/sn_data, pinned commit 61d96434cafc2770928322c38e5a750e686368ae.",
        "- Cosmologies: official DESI DR2 DES-Y5 iminuit bestfit.minimum.txt files.",
        "- Survey labels: DES-SN5YR public README; ID 5 is CSP.",
    ]
    (OUT / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"N_total={n} N_external_lowz={len(idx)}")
    print(f"Omega_m_LCDM={lcdm_pars['omegam']:.6f}")
    print(
        f"Omega_m_w0wa={w0wa_pars['omegam']:.6f} "
        f"w0={w0wa_pars.get('w0', float('nan')):.6f} wa={w0wa_pars.get('wa', float('nan')):.6f}"
    )
    print(f"full_SN_fixed_fit_delta_chi2={full_support:.6f}")
    print(
        f"official_SN_fixed_fit_delta_chi2={official_support:.6f} "
        f"residual={full_support - official_support:.6f}"
    )
    for row in survey_rows:
        print(
            f"survey={row['survey']} n={row['n_removed']} "
            f"influence={row['fixed_fit_influence']:.6f} "
            f"without={row['delta_chi2_without_survey']:.6f}"
        )
    print(f"lowz_only_delta_chi2={lowz_support:.6f} mode_sum={mode_support.sum():.6f}")
    for row in top_positive[:5]:
        print(
            f"mode_rank={row['rank']} mode={row['mode_index']} delta_chi2={row['delta_chi2']:.6f} "
            f"dominant={row['dominant_survey']} loading={row['dominant_loading_fraction']:.3f}"
        )


if __name__ == "__main__":
    main()
