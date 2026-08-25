#!/usr/bin/env python3
"""Run the frozen SWIFT suite with bounded concurrency and resumable skips."""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import os
import subprocess
from pathlib import Path

import h5py


EXPERIMENT = Path(__file__).resolve().parents[1]
SCRIPT = EXPERIMENT / "scripts/run_science_one.sh"


def complete(model: str, seed: int) -> bool:
    path = EXPERIMENT / "runs/science" / model / str(seed) / "snapshot_0002.hdf5"
    if not path.exists():
        return False
    try:
        with h5py.File(path, "r") as handle:
            redshift = float(handle["Header"].attrs["Redshift"].flat[0])
            count = int(handle["Header"].attrs["NumPart_Total"][1])
        return abs(redshift) < 1e-8 and count > 0
    except (OSError, KeyError, ValueError):
        return False


def run(model: str, seed: int, threads: int) -> tuple[str, int, int]:
    environment = os.environ.copy()
    environment["SWIFT_THREADS"] = str(threads)
    completed = subprocess.run(
        [str(SCRIPT), model, str(seed)],
        cwd=EXPERIMENT.parents[1],
        env=environment,
        check=False,
    )
    return model, seed, completed.returncode


def order_key(job: tuple[str, int]) -> bytes:
    return hashlib.sha256(f"ede-topology-run-order|{job[0]}|{job[1]}".encode()).digest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--parallel", type=int, default=4)
    parser.add_argument("--threads", type=int, default=28)
    args = parser.parse_args()
    validation = EXPERIMENT / "runs/science/ic_validation.json"
    if not validation.exists() or json.loads(validation.read_text()).get("status") != "pass":
        raise RuntimeError("Frozen IC validation must pass before launching SWIFT")
    design = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())
    jobs = [
        (model, seed)
        for seed in design["seeds"]
        for model in ("lcdm", "ede", "shifted_lcdm")
        if not complete(model, seed)
    ]
    jobs.sort(key=order_key)
    print(f"Launching {len(jobs)} incomplete runs", flush=True)
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.parallel) as executor:
        futures = [executor.submit(run, model, seed, args.threads) for model, seed in jobs]
        for future in concurrent.futures.as_completed(futures):
            model, seed, returncode = future.result()
            print(f"{model}/{seed}: exit {returncode}", flush=True)
            if returncode != 0:
                failures.append((model, seed, returncode))
    if failures:
        raise SystemExit(f"SWIFT failures: {failures}")


if __name__ == "__main__":
    main()
