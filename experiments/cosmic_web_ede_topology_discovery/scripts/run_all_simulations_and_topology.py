#!/usr/bin/env python3
"""Master execution pipeline for running SWIFT simulations and topological extraction in parallel."""

import os
import sys
import json
import time
import subprocess
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

ROOT = Path("/data1/gushengda/cosweb")
EXP = ROOT / "experiments/cosmic_web_ede_topology_discovery"
SWIFT_BIN = str((ROOT / "build/constrained-dmo/swift").resolve())
PYTHON_BIN = str((ROOT / "envs/cosmic-web-topology/bin/python").resolve())

sys.path.insert(0, str((EXP / "analysis").resolve()))
from topology_engine import analyze_simulation_run

models = json.loads((EXP / "config/models.json").read_text())
seeds = json.loads((EXP / "config/design.json").read_text())["seeds"]

tasks = []
for model in models:
    for seed in seeds:
        tasks.append((model, seed))

print(f"Total science pipeline tasks: {len(tasks)}")

def process_one_simulation(task):
    model, seed = task
    run_dir = EXP / f"runs/{model}/{seed}"
    cfg = EXP / f"config/generated/{model}/{seed}/swift.yml"
    log = run_dir / "swift.log"
    topo_res_file = run_dir / "topology_results.json"
    
    # Check if already completed
    if topo_res_file.exists() and topo_res_file.stat().st_size > 1000:
        print(f"[{model}/{seed}] Already completed and analyzed, skipping.")
        return model, seed, 0, 0.0, "skipped"
        
    # Check if snapshots already exist
    snapshots = sorted(list(run_dir.glob("snapshot_*.hdf5")))
    t0 = time.time()
    
    if len(snapshots) < 4:
        print(f"[{model}/{seed}] Starting SWIFT simulation...")
        env = os.environ.copy()
        env["LD_LIBRARY_PATH"] = f"{ROOT}/envs/flamingo-build/lib:{ROOT}/envs/flamingo-build/lib64:{env.get('LD_LIBRARY_PATH', '')}"
        
        with open(log, "w") as f:
            res = subprocess.run(
                [SWIFT_BIN, "-c", "-G", "-t", "28", str(cfg)],
                cwd=str(run_dir),
                stdout=f,
                stderr=subprocess.STDOUT,
                env=env
            )
        t_sim = time.time() - t0
        if res.returncode != 0:
            print(f"[{model}/{seed}] SWIFT failed with return code {res.returncode}")
            return model, seed, res.returncode, t_sim, "swift_failed"
        print(f"[{model}/{seed}] SWIFT finished in {t_sim:.1f}s.")
    else:
        print(f"[{model}/{seed}] Snapshots already exist, proceeding directly to topology analysis.")
        
    # Run topology analysis
    t_topo_0 = time.time()
    print(f"[{model}/{seed}] Running multi-scale multi-redshift GUDHI topology...")
    try:
        analyze_simulation_run(run_dir, seed=seed, smoothing_scales=[3.0, 5.0, 8.0], n_surrogates=8)
        t_topo = time.time() - t_topo_0
        t_total = time.time() - t0
        print(f"[{model}/{seed}] Topology analysis complete in {t_topo:.1f}s. Total time: {t_total:.1f}s.")
        return model, seed, 0, t_total, "success"
    except Exception as e:
        print(f"[{model}/{seed}] Topology analysis error: {e}")
        return model, seed, 1, time.time() - t0, f"topo_error: {e}"

if __name__ == "__main__":
    t_start = time.time()
    max_workers = 4  # 4 concurrent SWIFT jobs x 28 threads = 112 cores
    
    print(f"Launching ProcessPoolExecutor with {max_workers} workers...")
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = {executor.submit(process_one_simulation, task): task for task in tasks}
        
        completed = 0
        for future in as_completed(futures):
            task = futures[future]
            try:
                model, seed, code, elapsed, status = future.result()
                completed += 1
                print(f"Progress: [{completed}/{len(tasks)}] {model}/{seed} -> {status} ({elapsed:.1f}s)")
            except Exception as exc:
                print(f"Task {task} generated an exception: {exc}")
                
    t_end = time.time()
    print(f"All {len(tasks)} tasks finished in {t_end - t_start:.2f}s.")
