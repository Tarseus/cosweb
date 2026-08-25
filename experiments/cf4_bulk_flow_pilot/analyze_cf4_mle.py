#!/usr/bin/env python3
"""Catalogue-level Kaiser (1988) MLE bulk flow for VizieR CF4 table 4."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

C_KM_S = 299792.458


def field(line: str, start: int, end: int, cast=float):
    value = line[start - 1 : end].strip()
    return cast(value) if value else np.nan


def read_table4(path: Path) -> dict[str, np.ndarray]:
    columns = {name: [] for name in ("pgc", "dm", "edm", "dist", "v3k", "vpwf", "vpec", "ra", "dec")}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for line in stream:
            columns["pgc"].append(field(line, 1, 7, int))
            columns["dm"].append(field(line, 9, 14))
            columns["edm"].append(field(line, 16, 20))
            columns["dist"].append(field(line, 22, 26))
            columns["v3k"].append(field(line, 40, 44))
            columns["vpwf"].append(field(line, 59, 63))
            columns["vpec"].append(field(line, 65, 69))
            columns["ra"].append(field(line, 84, 91))
            columns["dec"].append(field(line, 93, 100))
    return {name: np.asarray(values) for name, values in columns.items()}


def z_mod(z: np.ndarray, omega_m: float = 0.3) -> np.ndarray:
    # Same third-order expression used in the public Whitford et al. code.
    q0 = 1.5 * omega_m - 1.0
    j0 = 1.0
    return z * (1 + 0.5 * (1 - q0) * z - (j0 - q0 - 3 * q0**2 + 1) * z**2 / 6)


def kaiser_mle(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    radial_velocity: np.ndarray,
    radial_error: np.ndarray,
    sigma_star: float = 300.0,
) -> tuple[np.ndarray, np.ndarray]:
    ra, dec = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    directions = np.column_stack((np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)))
    inverse_variance = 1.0 / (radial_error**2 + sigma_star**2)
    normal = (directions.T * inverse_variance) @ directions
    covariance = np.linalg.inv(normal)
    vector = covariance @ (directions.T @ (inverse_variance * radial_velocity))
    return vector, covariance


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("table4", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--h", type=float, default=0.681)
    parser.add_argument("--sigma-star", type=float, default=300.0)
    parser.add_argument("--radii-hinv-mpc", type=float, nargs="+", default=[25, 50, 75, 100, 150, 200])
    args = parser.parse_args()

    data = read_table4(args.table4)
    z = data["v3k"] / C_KM_S
    zm = z_mod(z)
    # eta uncertainty is distance-modulus uncertainty divided by five.
    radial_error = np.abs(C_KM_S * zm / (1 + zm) * np.log(10) * data["edm"] / 5.0)
    base = np.isfinite(radial_error + data["vpwf"] + data["ra"] + data["dec"] + data["dist"])
    base &= (data["dist"] > 0) & (radial_error > 0) & (data["v3k"] > 0)

    rows = []
    for radius in args.radii_hinv_mpc:
        selected = base & (data["dist"] * args.h <= radius)
        vector, covariance = kaiser_mle(
            data["ra"][selected], data["dec"][selected], data["vpwf"][selected], radial_error[selected], args.sigma_star
        )
        amplitude = float(np.linalg.norm(vector))
        direction_sigma = np.sqrt(np.diag(covariance))
        ra = float(np.rad2deg(np.arctan2(vector[1], vector[0])) % 360)
        dec = float(np.rad2deg(np.arcsin(vector[2] / amplitude)))
        rows.append((radius, int(selected.sum()), *vector, amplitude, ra, dec, *direction_sigma))

    args.output.mkdir(parents=True, exist_ok=True)
    header = ["radius_hinv_mpc", "n_groups", "vx_km_s", "vy_km_s", "vz_km_s", "amplitude_km_s", "ra_deg", "dec_deg", "sigma_vx_km_s", "sigma_vy_km_s", "sigma_vz_km_s"]
    with (args.output / "cf4_kaiser_mle.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)
    metadata = {
        "catalogue": "VizieR J/ApJ/944/94 table4",
        "catalogue_rows": len(data["pgc"]),
        "usable_rows": int(base.sum()),
        "velocity_column": "Vpwf (Watkins & Feldman 2015)",
        "error_model": "sigma_eta=e_DMzp/5; Watkins-Feldman propagation; sigma_star in quadrature",
        "sigma_star_km_s": args.sigma_star,
        "h_for_radius_conversion": args.h,
        "estimator": "Kaiser 1988 weighted radial-velocity MLE",
        "author_code_commit": "fc818a1632826b54975f7fd372ead28872b018fa",
    }
    (args.output / "cf4_kaiser_mle_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")

    result = np.asarray(rows, dtype=float)
    fig, axis = plt.subplots(figsize=(7, 4.5))
    axis.plot(result[:, 0], result[:, 5], marker="o")
    axis.set(xlabel=r"maximum catalogue distance [$h^{-1}$ Mpc]", ylabel=r"MLE bulk-flow amplitude [km s$^{-1}$]", title="CF4 catalogue-level Kaiser MLE")
    axis.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(args.output / "cf4_kaiser_mle.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
