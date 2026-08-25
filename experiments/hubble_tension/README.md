# Hubble-tension falsification test

This experiment asks whether one base flat-LambdaCDM value of `H0` can describe
both the early-universe Planck inference and the local Cepheid--SN Ia distance
ladder.  It uses only official Pantheon+/SH0ES public data products and their
full released covariance matrices.

Run from the repository root:

```bash
python experiments/hubble_tension/analyze_hubble_tension.py
python -m unittest experiments/hubble_tension/test_hubble_tension.py
```

The complete analysis uses about 0.36 GB of peak memory and takes under a minute
on g53 because it refactors the covariance matrix for every leave-one-group-out
test. Use `--skip-leave-one-out` for a quick baseline check.

See `REPORT_ZH.md` for the scientific conclusion and `results/manifest.json`
for exact inputs and source versions.
