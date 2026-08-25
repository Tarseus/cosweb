#!/usr/bin/env python3
"""Create a compact diagnostic figure from the z=30 FLAMINGO snapshot."""

from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
SNAPSHOT = HERE / "run" / "flamingo_0000.hdf5"
OUTPUT = HERE / "diagnostics_z30.png"


with h5py.File(SNAPSHOT, "r") as snapshot:
    dm_xy = snapshot["PartType1/Coordinates"][:, :2]
    gas_temperature = snapshot["PartType0/Temperatures"][:]

counts, x_edges, y_edges = np.histogram2d(
    dm_xy[:, 0], dm_xy[:, 1], bins=512, range=((0.0, 100.0), (0.0, 100.0))
)
overdensity = counts / counts.mean()

figure, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
image = axes[0].imshow(
    np.log10(overdensity.T + 0.25),
    origin="lower",
    extent=(x_edges[0], x_edges[-1], y_edges[0], y_edges[-1]),
    cmap="magma",
    aspect="equal",
)
axes[0].set_title("CDM projected density at z=30")
axes[0].set_xlabel("x [Mpc]")
axes[0].set_ylabel("y [Mpc]")
figure.colorbar(image, ax=axes[0], label=r"$\log_{10}(\Sigma/\bar\Sigma + 0.25)$")

axes[1].hist(gas_temperature, bins=80, color="#2878b5")
axes[1].axvline(np.median(gas_temperature), color="black", linestyle="--")
axes[1].set_title("Gas temperature at z=30")
axes[1].set_xlabel("Temperature [K]")
axes[1].set_ylabel("Particle count")
axes[1].text(
    0.04,
    0.95,
    f"median = {np.median(gas_temperature):.1f} K",
    transform=axes[1].transAxes,
    va="top",
)

figure.suptitle("Official FLAMINGO L1_m10 reduced run (SWIFT Flamingo release)")
figure.savefig(OUTPUT, dpi=180)
print(OUTPUT)
