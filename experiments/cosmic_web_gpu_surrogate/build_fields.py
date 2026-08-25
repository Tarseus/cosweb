#!/usr/bin/env python3
"""Convert completed FLAMINGO CDM snapshots to smoothed density grids."""

from pathlib import Path

import h5py
import numpy as np
from scipy.ndimage import gaussian_filter


HERE = Path(__file__).resolve().parent
RUN = HERE.parent / "flamingo_l1_m10_z0_mpi" / "run_tmux"
REDSHIFTS = np.array([5.0, 3.0, 2.0, 1.0, 0.5, 0.0], dtype=np.float32)
GRID = 96
BOX = 100.0


def cic_density(coordinates):
    """Deposit equal-mass particles with cloud-in-cell assignment."""
    grid = np.zeros((GRID, GRID, GRID), dtype=np.float32)
    scaled = (coordinates / BOX * GRID) % GRID
    lower = np.floor(scaled).astype(np.int64)
    frac = scaled - lower
    for dx in (0, 1):
        wx = (1.0 - frac[:, 0]) if dx == 0 else frac[:, 0]
        ix = (lower[:, 0] + dx) % GRID
        for dy in (0, 1):
            wy = (1.0 - frac[:, 1]) if dy == 0 else frac[:, 1]
            iy = (lower[:, 1] + dy) % GRID
            for dz in (0, 1):
                wz = (1.0 - frac[:, 2]) if dz == 0 else frac[:, 2]
                iz = (lower[:, 2] + dz) % GRID
                np.add.at(grid, (ix, iy, iz), (wx * wy * wz).astype(np.float32))
    grid = gaussian_filter(grid, sigma=0.7, mode="wrap")
    return grid / grid.mean()


def main():
    fields = []
    for index, redshift in enumerate(REDSHIFTS):
        path = RUN / f"flamingo_{index:04d}" / f"flamingo_{index:04d}.hdf5"
        with h5py.File(path, "r") as snapshot:
            coordinates = snapshot["PartType1/Coordinates"][:]
        field = cic_density(coordinates)
        fields.append(field)
        print(
            f"z={redshift:g} particles={len(coordinates)} "
            f"rho_min={field.min():.4g} rho_max={field.max():.4g}"
        )
    output = HERE / "flamingo_cdm_96.npz"
    np.savez_compressed(
        output,
        density=np.stack(fields),
        redshifts=REDSHIFTS,
        scale_factors=1.0 / (1.0 + REDSHIFTS),
        box_size_mpc=np.float32(BOX),
    )
    print(output)


if __name__ == "__main__":
    main()
