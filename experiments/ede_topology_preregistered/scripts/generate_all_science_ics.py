#!/usr/bin/env python3
"""Generate the frozen IC ensemble with bounded local concurrency."""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import subprocess
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parents[1]
SCRIPT = EXPERIMENT / "scripts/generate_science_ics.sh"


def generate(model: str, seed: int, threads: int) -> tuple[str, int, int]:
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    completed = subprocess.run(
        [str(SCRIPT), model, str(seed)],
        cwd=EXPERIMENT.parents[1],
        env=environment,
        check=False,
    )
    return model, seed, completed.returncode


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--parallel", type=int, default=4)
    parser.add_argument("--threads", type=int, default=28)
    args = parser.parse_args()
    design = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())
    jobs = [
        (model, seed)
        for seed in design["seeds"]
        for model in ("lcdm", "ede", "shifted_lcdm")
    ]
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.parallel) as executor:
        futures = [executor.submit(generate, model, seed, args.threads) for model, seed in jobs]
        for future in concurrent.futures.as_completed(futures):
            model, seed, returncode = future.result()
            print(f"{model}/{seed}: exit {returncode}", flush=True)
            if returncode != 0:
                failures.append((model, seed, returncode))
    if failures:
        raise SystemExit(f"IC generation failures: {failures}")


if __name__ == "__main__":
    main()
