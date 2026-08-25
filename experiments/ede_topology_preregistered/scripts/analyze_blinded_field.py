#!/usr/bin/env python3
"""Compute one blinded real/surrogate topology summary atomically."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENT))

from analysis.randomization import surrogate_seed  # noqa: E402
from analysis.topology import (  # noqa: E402
    cic_density,
    periodic_gaussian_log_density,
    persistent_betti_auc,
    phase_surrogate,
    read_swift_snapshot,
)


def json_topology(result: dict) -> dict:
    return {
        "essential_betti": result["essential_betti"],
        "filling_fractions": result["filling_fractions"].tolist(),
        "beta0": result["beta0"].tolist(),
        "beta1": result["beta1"].tolist(),
        "beta2": result["beta2"].tolist(),
        "a0_per_mpc3": result["a0_per_mpc3"],
        "a1_per_mpc3": result["a1_per_mpc3"],
        "a2_per_mpc3": result["a2_per_mpc3"],
        "finite_interval_counts": result["finite_interval_counts"],
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("label", choices=("A", "B", "C"))
    parser.add_argument("seed", type=int)
    parser.add_argument("--redshift", type=float, default=1.0)
    parser.add_argument("--sigma", type=float, default=5.0)
    parser.add_argument("--grid", type=int, default=128)
    parser.add_argument("--surrogates", type=int, default=16, choices=(16,))
    args = parser.parse_args()

    redshift_token = format(args.redshift, "g")
    snapshot_path = (
        EXPERIMENT / "runs/blinded" / args.label / str(args.seed) / f"z{redshift_token}.hdf5"
    )
    snapshot = read_swift_snapshot(snapshot_path)
    if abs(snapshot.redshift - args.redshift) > 1e-8:
        raise RuntimeError("snapshot redshift mismatch")
    density = cic_density(snapshot.positions, snapshot.box_size_mpc, args.grid)
    field = periodic_gaussian_log_density(density, snapshot.box_size_mpc, args.sigma)
    real = persistent_betti_auc(field, snapshot.box_size_mpc)
    surrogate_results = []
    for index in range(args.surrogates):
        random_seed = surrogate_seed(
            args.seed, args.redshift, args.sigma, args.grid, index
        )
        surrogate, modulus_error, normalized_absolute_error = phase_surrogate(
            field, random_seed
        )
        topology = persistent_betti_auc(surrogate, snapshot.box_size_mpc)
        surrogate_results.append(
            {
                "index": index,
                "random_seed": random_seed,
                "modulus_max_relative_error": modulus_error,
                "modulus_max_normalized_absolute_error": normalized_absolute_error,
                "a0_per_mpc3": topology["a0_per_mpc3"],
                "a1_per_mpc3": topology["a1_per_mpc3"],
                "a2_per_mpc3": topology["a2_per_mpc3"],
                "essential_betti": topology["essential_betti"],
            }
        )
    mean_surrogate = {
        dim: sum(item[f"a{dim}_per_mpc3"] for item in surrogate_results)
        / len(surrogate_results)
        for dim in (0, 1, 2)
    }
    residuals = {
        dim: math.log(real[f"a{dim}_per_mpc3"] / mean_surrogate[dim])
        for dim in (0, 1, 2)
    }
    variant = f"z{redshift_token}_s{format(args.sigma, 'g')}_g{args.grid}"
    output_dir = EXPERIMENT / "runs/topology" / variant / args.label
    output_dir.mkdir(parents=True, exist_ok=True)
    output = output_dir / f"{args.seed}.json"
    report = {
        "scope": "blinded",
        "label": args.label,
        "seed": args.seed,
        "redshift": args.redshift,
        "sigma_mpc": args.sigma,
        "analysis_grid": args.grid,
        "box_size_mpc": snapshot.box_size_mpc,
        "real": json_topology(real),
        "surrogates": surrogate_results,
        "mean_surrogate_a0_per_mpc3": mean_surrogate[0],
        "mean_surrogate_a1_per_mpc3": mean_surrogate[1],
        "mean_surrogate_a2_per_mpc3": mean_surrogate[2],
        "r0": residuals[0],
        "r1": residuals[1],
        "r2": residuals[2],
    }
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(output)
    print(output.relative_to(EXPERIMENT), f"R1={residuals[1]:.8g}")


if __name__ == "__main__":
    main()
