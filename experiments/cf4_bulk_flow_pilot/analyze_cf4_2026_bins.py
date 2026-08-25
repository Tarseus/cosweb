#!/usr/bin/env python3
"""Reproduce the data-side binned CF4 dipole fit of Nusser & Tully (2026)."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.spatial import cKDTree

C_KM_S = 299792.458
A_MAG = np.log(10.0) / 5.0


def field(line: str, start: int, end: int, cast=float):
    value = line[start - 1 : end].strip()
    return cast(value) if value else np.nan


def read_table2(path: Path) -> dict[str, np.ndarray]:
    names = ("pgc", "vcmb", "dm", "edm", "dm_snia", "dm_tf", "dm_fp", "dm_snii", "ra", "dec", "sgl", "sgb")
    values = {name: [] for name in names}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for line in stream:
            values["pgc"].append(field(line, 1, 7, int))
            values["vcmb"].append(field(line, 23, 27))
            values["dm"].append(field(line, 29, 34))
            values["edm"].append(field(line, 36, 40))
            values["dm_snia"].append(field(line, 42, 47))
            values["dm_tf"].append(field(line, 54, 59))
            values["dm_fp"].append(field(line, 66, 71))
            values["dm_snii"].append(field(line, 91, 96))
            values["ra"].append(field(line, 138, 145))
            values["dec"].append(field(line, 147, 154))
            values["sgl"].append(field(line, 174, 181))
            values["sgb"].append(field(line, 183, 190))
    return {name: np.asarray(column) for name, column in values.items()}


def sky_vectors(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra, dec = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    return np.column_stack((np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)))


def match_6dfgsv(data: dict[str, np.ndarray], path: Path, max_arcsec: float = 1.0) -> np.ndarray:
    ra, dec = [], []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for line in stream:
            ra.append(field(line, 17, 25))
            dec.append(field(line, 27, 34))
    tree = cKDTree(sky_vectors(np.asarray(ra), np.asarray(dec)))
    chord, _ = tree.query(sky_vectors(data["ra"], data["dec"]))
    separation_arcsec = np.rad2deg(2 * np.arcsin(np.clip(chord / 2, 0, 1))) * 3600
    return separation_arcsec < max_arcsec


def match_sdss(data: dict[str, np.ndarray], path: Path) -> np.ndarray:
    pgc = np.loadtxt(path, comments="#", usecols=(0,), dtype=np.int64)
    return np.isin(data["pgc"].astype(np.int64), np.unique(pgc))


def background(z: np.ndarray, h0: float = 67.66, omega_m: float = 0.3111):
    zmax = max(0.12, float(np.nanmax(z)) + 0.002)
    grid = np.linspace(0.0, zmax, 20001)
    egrid = np.sqrt(omega_m * (1 + grid) ** 3 + 1 - omega_m)
    dc_grid = C_KM_S / h0 * np.r_[0.0, cumulative_trapezoid(1 / egrid, grid)]
    dc = np.interp(z, grid, dc_grid)
    hz = h0 * np.sqrt(omega_m * (1 + z) ** 3 + 1 - omega_m)
    b = 1.0 - hz * dc / (C_KM_S * (1 + z))
    k = hz * dc / b
    return dc, k


def joint_fit(directions: np.ndarray, velocity: np.ndarray, error: np.ndarray):
    design = np.column_stack((np.ones(len(velocity)), directions))
    weight = 1.0 / error**2
    normal = (design.T * weight) @ design
    covariance = np.linalg.inv(normal)
    parameters = covariance @ (design.T @ (weight * velocity))
    return parameters, covariance


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("table2", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sigma-floor", type=float, default=100.0)
    parser.add_argument("--sixdf", type=Path)
    parser.add_argument("--sdss", type=Path)
    args = parser.parse_args()

    data = read_table2(args.table2)
    z = data["vcmb"] / C_KM_S
    dc, k = background(np.clip(z, 0, None))
    h = 0.6766
    radius = h * dc
    # Table 2 lacks heliocentric redshift; z_hel=z_CMB is the documented approximation here.
    dm_z = 5 * np.log10(np.maximum((1 + z) * dc, 1e-30)) + 25
    velocity = -k * A_MAG * (data["dm"] - dm_z)
    error = np.sqrt((k * A_MAG * data["edm"]) ** 2 + args.sigma_floor**2)
    lon, lat = np.deg2rad(data["sgl"]), np.deg2rad(data["sgb"])
    directions = np.column_stack((np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)))
    valid = np.isfinite(velocity + error + radius + data["sgl"] + data["sgb"])
    valid &= (data["vcmb"] > 4000) & (data["edm"] > 0)

    bins = [(40, 60), (60, 90), (90, 120), (120, 160), (160, 200), (200, 300)]
    rows = []
    for lower, upper in bins:
        selected = valid & (radius >= lower) & (radius < upper)
        parameters, covariance = joint_fit(directions[selected], velocity[selected], error[selected])
        vector = parameters[1:]
        amplitude = np.linalg.norm(vector)
        vector_covariance = covariance[1:, 1:]
        amplitude_error = np.sqrt(vector @ vector_covariance @ vector) / amplitude
        weights = 1 / error[selected] ** 2
        effective_radius = np.sum(weights * radius[selected]) / np.sum(weights)
        n_eff = np.sum(weights) ** 2 / np.sum(weights**2)
        rows.append((lower, upper, selected.sum(), effective_radius, n_eff, *parameters, amplitude, amplitude_error, *np.sqrt(np.diag(covariance))))

    args.output.mkdir(parents=True, exist_ok=True)
    header = ["rmin_hinv_mpc", "rmax_hinv_mpc", "n_objects", "reff_hinv_mpc", "n_eff", "monopole_km_s", "v_sgx_km_s", "v_sgy_km_s", "v_sgz_km_s", "amplitude_km_s", "amplitude_error_km_s", "sigma_monopole", "sigma_sgx", "sigma_sgy", "sigma_sgz"]
    with (args.output / "cf4_2026_joint_bins.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)

    # Public Table 2 identifies TFR, aggregate FP, and SN membership. It does
    # not split FP into SDSS/6dFGS/SMAC/ENEAR/EFAR, so only the public-data
    # leave-one-out cases are emitted here.
    membership = {
        "none": np.zeros(len(z), dtype=bool),
        "tfr": np.isfinite(data["dm_tf"]),
        "sn": np.isfinite(data["dm_snia"]) | np.isfinite(data["dm_snii"]),
        "all_fp": np.isfinite(data["dm_fp"]),
    }
    if args.sixdf:
        membership["6dfgsv"] = match_6dfgsv(data, args.sixdf)
    if args.sdss:
        membership["sdss"] = match_sdss(data, args.sdss)
    leaveout_rows = []
    for lower, upper in [(90, 120), (120, 160)]:
        radial = valid & (radius >= lower) & (radius < upper)
        for label, removed in membership.items():
            selected = radial & ~removed
            parameters, covariance = joint_fit(directions[selected], velocity[selected], error[selected])
            vector = parameters[1:]
            amplitude = np.linalg.norm(vector)
            amplitude_error = np.sqrt(vector @ covariance[1:, 1:] @ vector) / amplitude
            leaveout_rows.append((lower, upper, label, int(radial.sum() - selected.sum()), int(selected.sum()), *parameters, amplitude, amplitude_error))
    leaveout_header = ["rmin_hinv_mpc", "rmax_hinv_mpc", "removed_catalog", "n_removed", "n_remaining", "monopole_km_s", "v_sgx_km_s", "v_sgy_km_s", "v_sgz_km_s", "amplitude_km_s", "amplitude_error_km_s"]
    with (args.output / "cf4_2026_leave_one_out.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(leaveout_header)
        writer.writerows(leaveout_rows)
    metadata = {
        "target": "Nusser & Tully 2026, arXiv:2608.14265v1",
        "catalogue": "VizieR J/ApJ/944/94 table2 (All Individual)",
        "catalogue_rows": len(data["pgc"]),
        "valid_rows_above_4000_km_s": int(valid.sum()),
        "cosmology": {"H0": 67.66, "Omega_m": 0.3111},
        "sigma_floor_km_s": args.sigma_floor,
        "approximation": "z_hel=z_CMB because VizieR table2 provides Vcmb but not Vhel",
        "sixdf_coordinate_matches_within_1_arcsec": int(membership.get("6dfgsv", np.zeros(len(z), bool)).sum()),
        "sdss_pgc_matches": int(membership.get("sdss", np.zeros(len(z), bool)).sum()),
    }
    (args.output / "cf4_2026_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")

    result = np.asarray(rows, dtype=float)
    fig, axis = plt.subplots(figsize=(7, 4.5))
    axis.errorbar(result[:, 3], result[:, 9], yerr=result[:, 10], marker="o", capsize=3)
    axis.set(xlabel=r"effective radius [$h^{-1}$ Mpc]", ylabel=r"joint-fit dipole amplitude [km s$^{-1}$]", title="CF4 All Individual: binned log-distance dipole")
    axis.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(args.output / "cf4_2026_joint_bins.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
