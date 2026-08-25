#!/usr/bin/env python3
"""Execute one frozen blinded topology variant with bounded concurrency."""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import os
import subprocess
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parents[1]
PYTHON = EXPERIMENT.parents[1] / "envs/cosmic-web-topology/bin/python"
SCRIPT = EXPERIMENT / "scripts/analyze_blinded_field.py"


def token(value: float) -> str:
    return format(float(value), "g")


def valid_output(label: str, seed: int, redshift: float, sigma: float, grid: int) -> bool:
    variant = f"z{token(redshift)}_s{token(sigma)}_g{grid}"
    path = EXPERIMENT / "runs/topology" / variant / label / f"{seed}.json"
    if not path.exists():
        return False
    try:
        report = json.loads(path.read_text())
        return (
            report["label"] == label
            and report["seed"] == seed
            and len(report["surrogates"]) == 16
            and max(x["modulus_max_relative_error"] for x in report["surrogates"])
            < 1e-10
            and max(
                x["modulus_max_normalized_absolute_error"]
                for x in report["surrogates"]
            )
            < 1e-15
        )
    except (OSError, KeyError, ValueError, json.JSONDecodeError):
        return False


def analyze(job: tuple[str, int], redshift: float, sigma: float, grid: int) -> tuple:
    label, seed = job
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    completed = subprocess.run(
        [
            str(PYTHON),
            str(SCRIPT),
            label,
            str(seed),
            "--redshift",
            str(redshift),
            "--sigma",
            str(sigma),
            "--grid",
            str(grid),
        ],
        cwd=EXPERIMENT.parents[1],
        env=environment,
        check=False,
    )
    return label, seed, completed.returncode


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--redshift", type=float, required=True)
    parser.add_argument("--sigma", type=float, required=True)
    parser.add_argument("--grid", type=int, required=True)
    parser.add_argument("--labels", nargs="+", choices=("A", "B", "C"), required=True)
    parser.add_argument("--parallel", type=int, default=16)
    args = parser.parse_args()
    manifest = EXPERIMENT / "runs/blinded/manifest.json"
    if not manifest.exists():
        raise RuntimeError("Blinded snapshots have not been staged")
    design = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())
    jobs = [
        (label, seed)
        for label in args.labels
        for seed in design["seeds"]
        if not valid_output(label, seed, args.redshift, args.sigma, args.grid)
    ]
    jobs.sort(
        key=lambda job: hashlib.sha256(
            f"topology-order|{args.redshift}|{args.sigma}|{args.grid}|{job}".encode()
        ).digest()
    )
    print(f"Launching {len(jobs)} blinded topology jobs", flush=True)
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.parallel) as executor:
        futures = [
            executor.submit(analyze, job, args.redshift, args.sigma, args.grid)
            for job in jobs
        ]
        for future in concurrent.futures.as_completed(futures):
            label, seed, returncode = future.result()
            print(f"{label}/{seed}: exit {returncode}", flush=True)
            if returncode != 0:
                failures.append((label, seed, returncode))
    if failures:
        raise SystemExit(f"Topology failures: {failures}")


if __name__ == "__main__":
    main()
