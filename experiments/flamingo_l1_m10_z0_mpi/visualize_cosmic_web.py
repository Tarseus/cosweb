#!/usr/bin/env python3
"""Visualize the reduced FLAMINGO cosmic web from the completed snapshots."""

from pathlib import Path

import h5py
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from scipy.ndimage import gaussian_filter


HERE = Path(__file__).resolve().parent
RUN = HERE / "run_tmux"
REDSHIFTS = (5, 3, 2, 1, 0.5, 0)
BOX_SIZE = 100.0
SLAB_MIN = 45.0
SLAB_MAX = 55.0
GRID_SIZE = 512


def density_slice(index):
    snapshot_path = RUN / f"flamingo_{index:04d}" / f"flamingo_{index:04d}.hdf5"
    with h5py.File(snapshot_path, "r") as snapshot:
        coordinates = snapshot["PartType1/Coordinates"][:]
    slab = coordinates[
        (coordinates[:, 2] >= SLAB_MIN) & (coordinates[:, 2] < SLAB_MAX)
    ]
    counts, _, _ = np.histogram2d(
        slab[:, 0],
        slab[:, 1],
        bins=GRID_SIZE,
        range=((0.0, BOX_SIZE), (0.0, BOX_SIZE)),
    )
    smoothed = gaussian_filter(counts, sigma=1.15, mode="wrap")
    overdensity = (smoothed + 0.02) / (smoothed.mean() + 0.02)
    return np.log10(overdensity), len(slab)


def plot_evolution(densities):
    figure, axes = plt.subplots(
        2, 3, figsize=(14, 9.5), constrained_layout=True, sharex=True, sharey=True
    )
    image = None
    for axis, redshift, density in zip(axes.flat, REDSHIFTS, densities):
        image = axis.imshow(
            density.T,
            origin="lower",
            extent=(0, BOX_SIZE, 0, BOX_SIZE),
            cmap="magma",
            vmin=-1.0,
            vmax=1.5,
            interpolation="nearest",
        )
        axis.set_title(f"z = {redshift:g}")
        axis.set_xlabel("x [cMpc]")
        axis.set_ylabel("y [cMpc]")
    figure.colorbar(
        image,
        ax=axes,
        shrink=0.92,
        label=r"$\log_{10}(\Sigma_{\rm CDM}/\bar{\Sigma}_{\rm CDM})$",
    )
    figure.suptitle(
        "FLAMINGO m10 reduced run: growth of the cosmic web\n"
        "10 cMpc-thick CDM slice through a 100 cMpc periodic box",
        fontsize=15,
    )
    output = HERE / "cosmic_web_evolution_z5_to_z0.png"
    figure.savefig(output, dpi=190)
    plt.close(figure)
    return output


def plot_z0(density):
    fof_path = RUN / "fof_output_0005.hdf5"
    with h5py.File(fof_path, "r") as catalogue:
        centres = catalogue["Groups/Centres"][:]
        masses = catalogue["Groups/Masses"][:] * 1.0e10
        radii = catalogue["Groups/Radii"][:]

    in_slab = (centres[:, 2] >= SLAB_MIN) & (centres[:, 2] < SLAB_MAX)
    selected = np.flatnonzero(in_slab)
    selected = selected[np.argsort(masses[selected])[-30:]]

    figure, axis = plt.subplots(figsize=(10, 9), constrained_layout=True)
    image = axis.imshow(
        density.T,
        origin="lower",
        extent=(0, BOX_SIZE, 0, BOX_SIZE),
        cmap="magma",
        vmin=-1.0,
        vmax=1.7,
        interpolation="nearest",
    )
    for group_index in selected:
        circle = Circle(
            centres[group_index, :2],
            radii[group_index],
            fill=False,
            edgecolor="#65e6ff",
            linewidth=0.7,
            alpha=0.85,
        )
        axis.add_patch(circle)

    most_massive = int(np.argmax(masses))
    axis.text(
        0.015,
        0.018,
        f"FOF groups: {len(masses):,}\n"
        f"Largest halo: {masses[most_massive]:.2e} $M_\\odot$\n"
        "Cyan: 30 most massive haloes intersecting the slice",
        transform=axis.transAxes,
        color="white",
        fontsize=10,
        va="bottom",
        bbox={"facecolor": "black", "alpha": 0.58, "edgecolor": "none"},
    )
    axis.set_title("Cosmic web at z = 0")
    axis.set_xlabel("x [cMpc]")
    axis.set_ylabel("y [cMpc]")
    figure.colorbar(
        image,
        ax=axis,
        label=r"$\log_{10}(\Sigma_{\rm CDM}/\bar{\Sigma}_{\rm CDM})$",
    )
    output = HERE / "cosmic_web_z0.png"
    figure.savefig(output, dpi=220)
    plt.close(figure)
    return output


def main():
    densities = []
    for index, redshift in enumerate(REDSHIFTS):
        density, particle_count = density_slice(index)
        densities.append(density)
        print(f"z={redshift:g}: {particle_count} CDM particles in slice")
    print(plot_evolution(densities))
    print(plot_z0(densities[-1]))


if __name__ == "__main__":
    main()
