#!/usr/bin/env python3
"""Plot density growth and matter power for the z=20, 10, 5 outputs."""

from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter


HERE = Path(__file__).resolve().parent
RUN = HERE / "run"
REDSHIFTS = (20, 10, 5)

figure, axes = plt.subplots(2, 2, figsize=(11, 10), constrained_layout=True)
density_axes = axes.flat[:3]

for index, (redshift, axis) in enumerate(zip(REDSHIFTS, density_axes)):
    with h5py.File(RUN / f"flamingo_{index:04d}.hdf5", "r") as snapshot:
        coordinates = snapshot["PartType1/Coordinates"][:]
    slab = coordinates[(coordinates[:, 2] >= 45.0) & (coordinates[:, 2] < 55.0)]
    counts, _, _ = np.histogram2d(
        slab[:, 0], slab[:, 1], bins=256, range=((0.0, 100.0), (0.0, 100.0))
    )
    smoothed = gaussian_filter(counts, sigma=1.2, mode="wrap")
    log_overdensity = np.log10((smoothed + 0.05) / (smoothed.mean() + 0.05))
    image = axis.imshow(
        log_overdensity.T,
        origin="lower",
        extent=(0, 100, 0, 100),
        cmap="magma",
        vmin=-0.8,
        vmax=1.0,
    )
    axis.set_title(f"CDM density slab, z={redshift}")
    axis.set_xlabel("x [Mpc]")
    axis.set_ylabel("y [Mpc]")

figure.colorbar(image, ax=list(density_axes), label=r"$\log_{10}(\Sigma/\bar\Sigma)$")

power_axis = axes.flat[3]
for index, redshift in enumerate(REDSHIFTS):
    spectrum = np.loadtxt(RUN / "power_spectra" / f"power_matter_{index:04d}.txt")
    positive = spectrum[:, 2] > 0
    power_axis.loglog(
        spectrum[positive, 1], spectrum[positive, 2], label=f"z={redshift}"
    )
power_axis.set_title("Matter power growth")
power_axis.set_xlabel(r"$k$ [Mpc$^{-1}$]")
power_axis.set_ylabel(r"$P(k)$ [Mpc$^3$]")
power_axis.set_xlim(0.07, 100)
power_axis.legend()
power_axis.grid(alpha=0.25, which="both")

figure.suptitle("FLAMINGO L1_m10 reduced evolution: z=20 to z=5")
output = HERE / "evolution_z20_z10_z5.png"
figure.savefig(output, dpi=180)
print(output)
