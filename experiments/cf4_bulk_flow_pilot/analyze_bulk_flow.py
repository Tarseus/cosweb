#!/usr/bin/env python3
"""Measure mass-weighted spherical bulk flows in a split SWIFT snapshot."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np


def snapshot_parts(snapshot: Path) -> list[Path]:
    if snapshot.is_dir():
        parts = sorted(snapshot.glob("*.hdf5"))
    elif snapshot.name.endswith(".hdf5"):
        stem = snapshot.name[:-5]
        parts = sorted(snapshot.parent.glob(f"{stem}.[0-9]*.hdf5"))
        if not parts:
            parts = [snapshot]
    else:
        raise ValueError(f"Not a snapshot path: {snapshot}")
    # The SWIFT virtual file has no particle payload of its own.
    split = [p for p in parts if p.stem.rsplit(".", 1)[-1].isdigit()]
    return split or parts


def load_cdm(parts: list[Path]) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict]:
    coords, velocities, masses = [], [], []
    metadata = None
    for part in parts:
        with h5py.File(part, "r") as handle:
            if metadata is None:
                header = handle["Header"].attrs
                cosmo = handle["Cosmology"].attrs
                metadata = {
                    "box_mpc": float(np.asarray(header["BoxSize"])[0]),
                    "redshift": float(np.asarray(header["Redshift"])[0]),
                    "h": float(np.asarray(cosmo["h"])[0]),
                    "run_name": np.asarray(header["RunName"]).item().decode(),
                }
            group = handle["PartType1"]
            coords.append(group["Coordinates"][:])
            velocities.append(group["Velocities"][:].astype(np.float64))
            masses.append(group["Masses"][:].astype(np.float64))
    assert metadata is not None
    return np.concatenate(coords), np.concatenate(velocities), np.concatenate(masses), metadata


def spherical_bulk_flows(
    coords: np.ndarray,
    velocities: np.ndarray,
    masses: np.ndarray,
    observers: np.ndarray,
    radii: np.ndarray,
    box_size: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Return bulk-flow vectors and particle counts for periodic top-hat spheres."""
    flows = np.full((len(observers), len(radii), 3), np.nan)
    counts = np.zeros((len(observers), len(radii)), dtype=np.int64)
    edges = np.r_[0.0, radii]
    for observer_index, observer in enumerate(observers):
        delta = coords - observer
        delta -= box_size * np.rint(delta / box_size)
        distances = np.sqrt(np.einsum("ij,ij->i", delta, delta))
        bins = np.digitize(distances, edges, right=True) - 1
        valid = (bins >= 0) & (bins < len(radii))
        shell_mass = np.bincount(bins[valid], weights=masses[valid], minlength=len(radii))
        shell_momentum = np.stack(
            [
                np.bincount(
                    bins[valid], weights=masses[valid] * velocities[valid, axis], minlength=len(radii)
                )
                for axis in range(3)
            ],
            axis=1,
        )
        cumulative_mass = np.cumsum(shell_mass)
        cumulative_momentum = np.cumsum(shell_momentum, axis=0)
        counts[observer_index] = np.cumsum(
            np.bincount(bins[valid], minlength=len(radii))
        )
        nonempty = cumulative_mass > 0
        flows[observer_index, nonempty] = (
            cumulative_momentum[nonempty] / cumulative_mass[nonempty, None]
        )
    return flows, counts


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--observers", type=int, default=128)
    parser.add_argument("--seed", type=int, default=20260819)
    parser.add_argument("--radii-mpc", type=float, nargs="+", default=[5, 10, 15, 20, 30, 40, 45])
    args = parser.parse_args()

    parts = snapshot_parts(args.snapshot)
    coords, velocities, masses, metadata = load_cdm(parts)
    radii = np.asarray(args.radii_mpc, dtype=float)
    if np.any(np.diff(radii) <= 0) or radii[-1] > metadata["box_mpc"] / 2:
        raise ValueError("Radii must increase and cannot exceed half the periodic box size")

    # Removing the finite-box centre-of-mass drift fixes the simulation rest frame.
    centre_of_mass_velocity = np.average(velocities, axis=0, weights=masses)
    velocities -= centre_of_mass_velocity
    rng = np.random.default_rng(args.seed)
    observers = rng.uniform(0.0, metadata["box_mpc"], size=(args.observers, 3))
    flows, counts = spherical_bulk_flows(
        coords, velocities, masses, observers, radii, metadata["box_mpc"]
    )
    amplitudes = np.linalg.norm(flows, axis=2)

    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "bulk_flow_summary.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            ["radius_mpc", "radius_hinv_mpc", "median_km_s", "p16_km_s", "p84_km_s", "p95_km_s", "median_particles"]
        )
        for index, radius in enumerate(radii):
            writer.writerow(
                [
                    radius,
                    radius * metadata["h"],
                    np.nanmedian(amplitudes[:, index]),
                    np.nanpercentile(amplitudes[:, index], 16),
                    np.nanpercentile(amplitudes[:, index], 84),
                    np.nanpercentile(amplitudes[:, index], 95),
                    np.median(counts[:, index]),
                ]
            )
    np.savez_compressed(
        args.output / "bulk_flow_samples.npz",
        observers_mpc=observers,
        radii_mpc=radii,
        flows_km_s=flows,
        counts=counts,
    )
    report = {
        **metadata,
        "particle_type": "PartType1 (CDM)",
        "particle_count": len(coords),
        "observer_count": args.observers,
        "seed": args.seed,
        "window": "periodic spherical top-hat, mass weighted",
        "centre_of_mass_velocity_removed_km_s": centre_of_mass_velocity.tolist(),
        "snapshot_parts": [str(p) for p in parts],
        "swift_commit": "c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3",
    }
    (args.output / "metadata.json").write_text(json.dumps(report, indent=2) + "\n")

    median = np.nanmedian(amplitudes, axis=0)
    p16, p84 = np.nanpercentile(amplitudes, [16, 84], axis=0)
    fig, axis = plt.subplots(figsize=(7, 4.5))
    axis.fill_between(radii * metadata["h"], p16, p84, alpha=0.25, label="observer 16–84%")
    axis.plot(radii * metadata["h"], median, marker="o", label="observer median")
    axis.set(xlabel=r"top-hat radius [$h^{-1}$ Mpc]", ylabel=r"bulk-flow amplitude [km s$^{-1}$]")
    axis.set_title("Reduced FLAMINGO box: bulk-flow pipeline check")
    axis.grid(alpha=0.25)
    axis.legend()
    fig.tight_layout()
    fig.savefig(args.output / "bulk_flow_vs_radius.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
