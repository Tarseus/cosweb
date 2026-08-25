#!/usr/bin/env python3
"""Validate every frozen IC triplet before launching the production suite."""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import h5py
import numpy as np


EXPERIMENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENT))

from analysis.topology import cic_density, shell_cross_correlation  # noqa: E402


MODELS = ("lcdm", "ede", "shifted_lcdm")
TARGET_SIGMA8 = {"lcdm": 0.8281, "ede": 0.8518}
EXPECTED_OMEGA_PARTICLE = {
    "lcdm": 0.3013600141262825,
    "ede": 0.2938321772662800,
    "shifted_lcdm": 0.2938321772662800,
}
EXPECTED_H = {"lcdm": 0.6821, "ede": 0.7219, "shifted_lcdm": 0.7219}
RHOCRIT_H2_1E10_MSUN_MPC3 = 27.7536609198


def load(model: str, seed: int, grid: int, box_mpc: float) -> tuple[dict, np.ndarray]:
    run = EXPERIMENT / "runs/science" / model / str(seed)
    path = run / "initial_conditions.hdf5"
    log_path = run / "monofonic.log"
    config_path = EXPERIMENT / "config/science/generated" / model / str(seed) / "monofonic.conf"
    config = config_path.read_text()
    if f"seed            = {seed}" not in config or "generator       = NGENIC" not in config:
        raise RuntimeError(f"{model}/{seed}: frozen random-generator configuration mismatch")
    with h5py.File(path, "r") as handle:
        particles = handle["PartType1"]
        coordinates = np.asarray(particles["Coordinates"], dtype=np.float64)
        velocities = np.asarray(particles["Velocities"], dtype=np.float64)
        masses = np.asarray(particles["Masses"], dtype=np.float64)
        ids = np.asarray(particles["ParticleIDs"], dtype=np.uint64)
        box = float(np.asarray(handle["Header"].attrs["BoxSize"]).flat[0])
        redshift = float(np.asarray(handle["Header"].attrs["Redshift"]).flat[0])
    count = grid**3
    if coordinates.shape != (count, 3) or velocities.shape != (count, 3):
        raise RuntimeError(f"{model}/{seed}: wrong vector shape")
    if masses.shape != (count,) or ids.shape != (count,):
        raise RuntimeError(f"{model}/{seed}: wrong scalar shape")
    if not all(np.isfinite(array).all() for array in (coordinates, velocities, masses)):
        raise RuntimeError(f"{model}/{seed}: non-finite IC value")
    if not np.array_equal(ids, np.arange(count, dtype=np.uint64)):
        raise RuntimeError(f"{model}/{seed}: unexpected IDs or ordering")
    if abs(box - box_mpc) > 1e-6 or abs(redshift - 99.0) > 1e-10:
        raise RuntimeError(f"{model}/{seed}: box/redshift mismatch")
    expected_mass = (
        EXPECTED_OMEGA_PARTICLE[model]
        * RHOCRIT_H2_1E10_MSUN_MPC3
        * EXPECTED_H[model] ** 2
        * box_mpc**3
        / count
    )
    if not np.allclose(masses, expected_mass, rtol=2e-12, atol=0.0):
        raise RuntimeError(f"{model}/{seed}: particle mass mismatch")
    log = log_path.read_text()
    if "HDF5-DIAG" in log or "Done writing SWIFT IC file" not in log:
        raise RuntimeError(f"{model}/{seed}: incomplete generator log")
    match = re.search(r"Measured sigma_8 for given PS normalisation is ([0-9.eE+-]+)", log)
    if not match:
        raise RuntimeError(f"{model}/{seed}: missing sigma8")
    sigma8 = float(match.group(1))
    if model in TARGET_SIGMA8 and abs(sigma8 / TARGET_SIGMA8[model] - 1.0) > 0.005:
        raise RuntimeError(f"{model}/{seed}: sigma8 mismatch")
    density = cic_density(coordinates, box, grid) - 1.0
    return {
        "path": str(path.relative_to(EXPERIMENT)),
        "particle_count": count,
        "box_size_mpc": box,
        "particle_mass_internal": float(masses[0]),
        "measured_sigma8": sigma8,
    }, density


def main() -> None:
    design = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())
    grid = int(design["particle_grid"])
    box = float(design["box_size_mpc"])
    report = {"scope": "model-aware numerical IC validation only", "seeds": {}}
    for seed in design["seeds"]:
        fields = {}
        models = {}
        for model in MODELS:
            models[model], fields[model] = load(model, seed, grid, box)
        correlations = {}
        for left, right in (
            ("lcdm", "ede"),
            ("lcdm", "shifted_lcdm"),
            ("ede", "shifted_lcdm"),
        ):
            value = shell_cross_correlation(fields[left], fields[right])
            correlations[f"{left}__{right}"] = value
            # The frozen r>0.999 validity gate applies to the primary pair.
            # Shifted-control displaced-field correlations remain descriptive;
            # see preregistration Amendment 3.
            if (left, right) == ("lcdm", "ede") and value["minimum_correlation"] < 0.999:
                raise RuntimeError(f"{seed} {left}/{right}: phase check failed")
        report["seeds"][str(seed)] = {"models": models, "correlations": correlations}
    report["status"] = "pass"
    output = EXPERIMENT / "runs/science/ic_validation.json"
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(output)
    print(f"PASS: {len(design['seeds'])} IC triplets -> {output}")


if __name__ == "__main__":
    main()
