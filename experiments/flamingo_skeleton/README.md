# FLAMINGO periodic skeleton analysis

This experiment extracts a three-dimensional periodic DisPerSE skeleton from
the six existing reduced FLAMINGO snapshots and measures the FOF-halo
environment. It does not rerun SWIFT and does not claim to reproduce the full
FLAMINGO volume.

Primary definition: 96³ CDM CIC density grid, periodic Gaussian smoothing of
2.5 cMpc, `log10(rho/rhobar)`, persistence cut 0.10 dex, and three DisPerSE
skeleton-smoothing iterations. Persistence cuts 0.05/0.20 dex are run at every
redshift; 64³/128³ grids and zero/six skeleton-smoothing iterations are checked
at z=0.

Run from the experiment directory:

```bash
python3 -m pytest -q test_pipeline.py
python3 run_pipeline.py
```

The pipeline is resumable: existing non-empty density and skeleton files are
reused. Command logs, exact commits, all parameters, tabular results, figures,
and the Chinese scientific report are written beneath `results/`.

The DisPerSE runtime needs the project-local GSL library; the pipeline adds
`envs/disperse-build/lib` to `LD_LIBRARY_PATH` for each subprocess.

DisPerSE 0.9.25 documents multiple values for `-cut`, but its skeleton-dump
loop overwrites the outer threshold index. The pipeline therefore invokes
`mse` independently for each persistence cut. Both raw and converted outputs
are staged and atomically promoted only after a successful subprocess.
The interrupted discovery run is preserved outside the formal results under
`diagnostics/invalid_first_attempt/` and is explicitly not scientific output.
