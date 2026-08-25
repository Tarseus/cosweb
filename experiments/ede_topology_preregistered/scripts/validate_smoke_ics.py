#!/usr/bin/env python3
"""Model-blind structural and matched-phase checks for the smoke IC triplet."""

from __future__ import annotations

import json
import re
from pathlib import Path

import h5py
import numpy as np


HERE = Path(__file__).resolve().parents[1]
MODELS = ("lcdm", "ede", "shifted_lcdm")
TARGET_SIGMA8 = {"lcdm": 0.8281, "ede": 0.8518}
EXPECTED_OMEGA_PARTICLE = {
    "lcdm": 0.3013600141262825,
    "ede": 0.2938321772662800,
    "shifted_lcdm": 0.2938321772662800,
}
EXPECTED_H = {"lcdm": 0.6821, "ede": 0.7219, "shifted_lcdm": 0.7219}
RHOCRIT_H2_1E10_MSUN_MPC3 = 27.7536609198
GRID = 32
BOX_MPC = 100.0


def cic(coordinates: np.ndarray, box: float, grid: int) -> np.ndarray:
    scaled = np.mod(coordinates / box * grid, grid)
    lower = np.floor(scaled).astype(np.int64)
    frac = scaled - lower
    flat = np.zeros(grid**3, dtype=np.float64)
    for dx in (0, 1):
        wx = frac[:, 0] if dx else 1.0 - frac[:, 0]
        ix = (lower[:, 0] + dx) % grid
        for dy in (0, 1):
            wy = frac[:, 1] if dy else 1.0 - frac[:, 1]
            iy = (lower[:, 1] + dy) % grid
            for dz in (0, 1):
                wz = frac[:, 2] if dz else 1.0 - frac[:, 2]
                iz = (lower[:, 2] + dz) % grid
                index = (ix * grid + iy) * grid + iz
                flat += np.bincount(
                    index, weights=wx * wy * wz, minlength=grid**3
                )
    if not np.isclose(flat.sum(), len(coordinates), rtol=1e-12, atol=1e-9):
        raise RuntimeError("CIC particle-number conservation failed")
    density = flat.reshape((grid,) * 3)
    return density / density.mean() - 1.0


def load(model: str) -> tuple[np.ndarray, np.ndarray]:
    path = HERE / "runs" / "smoke" / f"{model}_ic.hdf5"
    with h5py.File(path, "r") as handle:
        required = (
            "Coordinates",
            "Velocities",
            "Masses",
            "ParticleIDs",
        )
        for name in required:
            if f"PartType1/{name}" not in handle:
                raise RuntimeError(f"{model}: missing {name}")
        coordinates = handle["PartType1/Coordinates"][:]
        velocities = handle["PartType1/Velocities"][:]
        masses = handle["PartType1/Masses"][:]
        ids = handle["PartType1/ParticleIDs"][:]
        box = float(np.asarray(handle["Header"].attrs["BoxSize"]).flat[0])
        redshift = float(np.asarray(handle["Header"].attrs["Redshift"]).flat[0])

    expected_n = GRID**3
    if coordinates.shape != (expected_n, 3) or velocities.shape != (expected_n, 3):
        raise RuntimeError(f"{model}: wrong particle array shape")
    if masses.shape != (expected_n,) or ids.shape != (expected_n,):
        raise RuntimeError(f"{model}: wrong scalar array shape")
    if not all(np.isfinite(array).all() for array in (coordinates, velocities, masses)):
        raise RuntimeError(f"{model}: nonfinite particle value")
    if not np.array_equal(ids, np.arange(expected_n, dtype=ids.dtype)):
        raise RuntimeError(f"{model}: unexpected IDs or ordering")
    if not np.isclose(box, BOX_MPC, rtol=0.0, atol=1e-10) or not np.isclose(redshift, 99.0):
        raise RuntimeError(f"{model}: unexpected box or redshift")
    expected_mass = (
        EXPECTED_OMEGA_PARTICLE[model]
        * RHOCRIT_H2_1E10_MSUN_MPC3
        * EXPECTED_H[model] ** 2
        * BOX_MPC**3
        / expected_n
    )
    if not np.allclose(masses, expected_mass, rtol=2e-12, atol=0.0):
        raise RuntimeError(
            f"{model}: cold-particle mass {masses[0]} != {expected_mass}"
        )
    return coordinates, cic(coordinates, box, GRID)


def phase_correlation(left: np.ndarray, right: np.ndarray) -> list[dict[str, float | int]]:
    left_k = np.fft.fftn(left)
    right_k = np.fft.fftn(right)
    modes = np.fft.fftfreq(GRID) * GRID
    radius = np.sqrt(
        modes[:, None, None] ** 2
        + modes[None, :, None] ** 2
        + modes[None, None, :] ** 2
    )
    rows: list[dict[str, float | int]] = []
    for shell in range(1, int(0.7 * GRID / 2) + 1):
        select = (radius >= shell - 0.5) & (radius < shell + 0.5)
        cross = np.real(np.sum(left_k[select] * np.conj(right_k[select])))
        auto_left = float(np.sum(np.abs(left_k[select]) ** 2))
        auto_right = float(np.sum(np.abs(right_k[select]) ** 2))
        if auto_left == 0.0 or auto_right == 0.0:
            continue
        rows.append(
            {
                "shell": shell,
                "mode_count": int(np.sum(select)),
                "r": float(cross / np.sqrt(auto_left * auto_right)),
            }
        )
    return rows


def measured_sigma8(model: str) -> float:
    text = (HERE / "logs" / f"{model}_smoke.log").read_text(encoding="utf-8")
    if "HDF5-DIAG" in text or "Done writing SWIFT IC file" not in text:
        raise RuntimeError(f"{model}: generator log contains an HDF5 error or is incomplete")
    match = re.search(r"Measured sigma_8 for given PS normalisation is ([0-9.eE+-]+)", text)
    if not match:
        raise RuntimeError(f"{model}: sigma8 missing from log")
    return float(match.group(1))


def main() -> None:
    fields: dict[str, np.ndarray] = {}
    rows: dict[str, object] = {"models": {}, "phase_correlations": {}}
    for model in MODELS:
        _, fields[model] = load(model)
        sigma8 = measured_sigma8(model)
        model_row: dict[str, float] = {"measured_sigma8": sigma8}
        if model in TARGET_SIGMA8:
            relative = sigma8 / TARGET_SIGMA8[model] - 1.0
            model_row["target_sigma8"] = TARGET_SIGMA8[model]
            model_row["relative_sigma8_error"] = relative
            if abs(relative) > 0.005:
                raise RuntimeError(f"{model}: sigma8 differs from EDENS by >0.5%")
        rows["models"][model] = model_row

    for left, right in (
        ("lcdm", "ede"),
        ("lcdm", "shifted_lcdm"),
        ("ede", "shifted_lcdm"),
    ):
        shell_rows = phase_correlation(fields[left], fields[right])
        minimum = min(row["r"] for row in shell_rows)
        rows["phase_correlations"][f"{left}__{right}"] = {
            "minimum_r_below_0p7_nyquist": minimum,
            "shells": shell_rows,
        }
        if minimum < 0.999:
            raise RuntimeError(f"{left}/{right}: phase correlation {minimum} < 0.999")

    output = HERE / "runs" / "smoke" / "validation.json"
    output.write_text(json.dumps(rows, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(rows, indent=2, sort_keys=True))
    print(f"PASS: wrote {output}")


if __name__ == "__main__":
    main()

