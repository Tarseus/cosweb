#!/usr/bin/env python3
"""Apply the registered model-blind numerical failure rules to SWIFT outputs."""

from __future__ import annotations

import json
import re
from pathlib import Path

import h5py
import numpy as np


EXPERIMENT = Path(__file__).resolve().parents[1]
MODELS = ("lcdm", "ede", "shifted_lcdm")


def scalar(value) -> float:
    array = np.asarray(value)
    return float(array.flat[0])


def validate_snapshot(path: Path, expected_redshift: float, count: int, box: float) -> dict:
    with h5py.File(path, "r") as handle:
        header = handle["Header"].attrs
        actual_count = int(np.asarray(header["NumPart_Total"])[1])
        actual_box = scalar(header["BoxSize"])
        redshift = scalar(header["Redshift"])
        scale_factor = scalar(header["Scale-factor"])
        particles = handle["PartType1"]
        coordinates = np.asarray(particles["Coordinates"], dtype=np.float64)
        velocities = np.asarray(particles["Velocities"], dtype=np.float64)
        masses = np.asarray(particles["Masses"], dtype=np.float64)
        ids = np.asarray(particles["ParticleIDs"], dtype=np.uint64)
    if actual_count != count or coordinates.shape != (count, 3):
        raise RuntimeError(f"{path}: wrong particle count")
    if abs(actual_box - box) > 1e-6 or abs(redshift - expected_redshift) > 1e-8:
        raise RuntimeError(f"{path}: box/redshift mismatch")
    if not np.isfinite(coordinates).all() or not np.isfinite(velocities).all():
        raise RuntimeError(f"{path}: non-finite phase-space value")
    if coordinates.min() < 0.0 or coordinates.max() >= actual_box:
        raise RuntimeError(f"{path}: coordinate outside periodic box")
    if ids.shape != (count,) or np.unique(ids).size != count:
        raise RuntimeError(f"{path}: particle ID failure")
    if masses.shape != (count,) or not np.isfinite(masses).all() or np.ptp(masses) != 0.0:
        raise RuntimeError(f"{path}: particle mass failure")
    return {
        "path": str(path.relative_to(EXPERIMENT)),
        "particle_count": actual_count,
        "box_size_mpc": actual_box,
        "redshift": redshift,
        "scale_factor": scale_factor,
        "particle_mass_internal": float(masses[0]),
        "coordinate_min": float(coordinates.min()),
        "coordinate_max": float(coordinates.max()),
        "velocity_abs_max": float(np.abs(velocities).max()),
    }


def validate_run(model: str, seed: int, design: dict) -> dict:
    run = EXPERIMENT / "runs/science" / model / str(seed)
    log_path = run / "swift.log"
    log = log_path.read_text()
    if "Exit status: 0" not in log or re.search(r"(^|\s)(ERROR|Error):", log):
        raise RuntimeError(f"{model}/{seed}: SWIFT process/log failure")
    snapshots = []
    for index, redshift in enumerate(design["snapshot_redshifts"]):
        snapshots.append(
            validate_snapshot(
                run / f"snapshot_{index:04d}.hdf5",
                float(redshift),
                int(design["particle_grid"]) ** 3,
                float(design["box_size_mpc"]),
            )
        )
    statistic_rows = [
        line for line in (run / "statistics.txt").read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    final_columns = statistic_rows[-1].split()
    final_scale_factor = float(final_columns[2])
    if abs(final_scale_factor - 1.0) > 1e-7:
        raise RuntimeError(f"{model}/{seed}: statistics did not reach a=1")
    elapsed = re.search(r"Elapsed \(wall clock\) time .*?:\s*(\S+)", log)
    memory = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", log)
    return {
        "model": model,
        "seed": seed,
        "snapshots": snapshots,
        "statistics_final_scale_factor": final_scale_factor,
        "elapsed_wall_clock": elapsed.group(1) if elapsed else None,
        "maximum_resident_kbytes": int(memory.group(1)) if memory else None,
    }


def main() -> None:
    design = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())
    report = {
        "scope": "model-aware numerical health only; no topology contrasts",
        "runs": [],
    }
    for seed in design["seeds"]:
        for model in MODELS:
            report["runs"].append(validate_run(model, seed, design))
    report["valid_triplets"] = len(design["seeds"])
    report["status"] = "pass"
    output = EXPERIMENT / "runs/science/output_validation.json"
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(output)
    print(f"PASS: {len(report['runs'])} runs -> {output}")


if __name__ == "__main__":
    main()
