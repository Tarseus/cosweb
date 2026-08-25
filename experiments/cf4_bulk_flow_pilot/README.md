# Cosmicflows-4 bulk-flow pilot

This pilot validates the simulation-side measurement on the completed reduced
FLAMINGO run. It measures the mass-weighted CDM peculiar velocity in periodic
spherical top-hat windows around deterministic random observers.

It is **not** a Cosmicflows-4 anomaly test. The box is 100 Mpc (68.1
`h^-1 Mpc`) across, so its largest unambiguous spherical radius is only 34.05
`h^-1 Mpc`. The reported CF4 tension is at roughly 150–200 `h^-1 Mpc` and
requires a much larger ensemble of mock catalogues with the actual survey
selection, radial-velocity errors, and estimator.

Run:

```bash
MPLCONFIGDIR=/tmp/cosweb-mpl python3 analyze_bulk_flow.py \
  ../flamingo_l1_m10_z0_mpi/run_tmux/flamingo_0005/flamingo_0005.hdf5 \
  --output results --observers 128
python3 -m pytest -q test_bulk_flow.py

MPLCONFIGDIR=/tmp/cosweb-mpl python3 analyze_cf4_mle.py \
  data/cf4_table4.dat.gz --output results \
  --radii-hinv-mpc 25 50 75 100 150 200 300 600
python3 -m pytest -q test_cf4_mle.py

MPLCONFIGDIR=/tmp/cosweb-mpl python3 analyze_cf4_2026_bins.py \
  data/cf4_table2.dat.gz --output results \
  --sixdf data/6dfgsv_table1.dat.gz \
  --sdss data/SDSS_PV_public.dat
python3 -m pytest -q test_cf4_2026_bins.py
```

Simulation provenance: SWIFT Flamingo release commit
`c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`.

Primary observational catalogue: VizieR `J/ApJ/944/94`, especially `table4`
(group distances and peculiar velocities). The exact CF4 estimator comparison
should follow Whitford et al. (2023), MNRAS 526, 3051 and its public code rather
than comparing raw amplitudes from this pilot with a published number.
