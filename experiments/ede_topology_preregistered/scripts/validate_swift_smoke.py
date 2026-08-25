#!/usr/bin/env python3
"""Validate SWIFT smoke outputs and exercise the frozen topology pipeline."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENT))

from analysis.topology import (  # noqa: E402
    cic_density,
    periodic_gaussian_log_density,
    persistent_betti_auc,
    phase_surrogate,
    read_swift_snapshot,
    shell_cross_correlation,
)


MODELS = ("lcdm", "ede", "shifted_lcdm")


def validate_model(model: str) -> tuple[dict, np.ndarray]:
    run = EXPERIMENT / "runs" / "swift_smoke" / model
    snapshot_path = run / "snapshot_0000.hdf5"
    log_path = EXPERIMENT / "logs" / "swift_smoke" / f"{model}.log"
    snapshot = read_swift_snapshot(snapshot_path)
    if snapshot.positions.shape != (32**3, 3):
        raise RuntimeError(f"{model}: wrong particle count")
    if not np.isfinite(snapshot.positions).all() or not np.isfinite(snapshot.velocities).all():
        raise RuntimeError(f"{model}: non-finite phase-space coordinate")
    if len(np.unique(snapshot.particle_ids)) != 32**3:
        raise RuntimeError(f"{model}: duplicate particle ID")
    if abs(snapshot.box_size_mpc - 100.0) > 1e-6:
        raise RuntimeError(f"{model}: box mismatch")
    if abs(snapshot.scale_factor - 0.5) > 1e-12:
        raise RuntimeError(f"{model}: final scale-factor mismatch")
    log = log_path.read_text()
    if "Exit status: 0" not in log or "Error:" in log or "ERROR:" in log:
        raise RuntimeError(f"{model}: SWIFT log failure")
    density = cic_density(snapshot.positions, snapshot.box_size_mpc, 32)
    field = periodic_gaussian_log_density(density, snapshot.box_size_mpc, 5.0)
    topology = persistent_betti_auc(field, snapshot.box_size_mpc)
    surrogate, modulus_error, normalized_absolute_error = phase_surrogate(
        field, seed=910_000 + MODELS.index(model)
    )
    surrogate_topology = persistent_betti_auc(surrogate, snapshot.box_size_mpc)
    result = {
        "snapshot": str(snapshot_path.relative_to(EXPERIMENT)),
        "particle_count": int(snapshot.positions.shape[0]),
        "unique_particle_ids": int(len(np.unique(snapshot.particle_ids))),
        "box_size_mpc": snapshot.box_size_mpc,
        "scale_factor": snapshot.scale_factor,
        "redshift": snapshot.redshift,
        "mass_internal": float(snapshot.masses[0]),
        "mass_relative_spread": float(np.ptp(snapshot.masses) / snapshot.masses.mean()),
        "cic_sum": float(density.sum()),
        "field_min": float(field.min()),
        "field_max": float(field.max()),
        "essential_betti": topology["essential_betti"],
        "a1_per_mpc3": topology["a1_per_mpc3"],
        "surrogate_a1_per_mpc3": surrogate_topology["a1_per_mpc3"],
        "surrogate_modulus_max_relative_error": modulus_error,
        "surrogate_modulus_max_normalized_absolute_error": normalized_absolute_error,
    }
    return result, density


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output",
        type=Path,
        default=EXPERIMENT / "runs" / "analysis_smoke" / "validation.json",
    )
    args = parser.parse_args()
    results = {}
    densities = {}
    for model in MODELS:
        results[model], densities[model] = validate_model(model)
    correlations = {}
    for left, right in (("lcdm", "ede"), ("lcdm", "shifted_lcdm"), ("ede", "shifted_lcdm")):
        correlations[f"{left}__{right}"] = shell_cross_correlation(
            densities[left], densities[right]
        )
    report = {
        "scope": "integration and analysis smoke only; excluded from hypothesis tests",
        "models": results,
        "z1_density_cross_correlations": correlations,
        "status": "pass",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
