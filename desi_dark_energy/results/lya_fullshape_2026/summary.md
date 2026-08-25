# DESI DR2 2026 Lyman-alpha full-shape update

## Result

The 2026 Lyman-alpha full-shape/AP distance measurement shifts every
2025 DESI DR2 w0waCDM posterior toward less negative wa and slightly
higher matter density. This is the direction expected from the official
2026 analysis, where the new high-redshift anchor is closer to LambdaCDM.

| Dataset | w0: baseline -> updated | wa: baseline -> updated | Omega_m: baseline -> updated | ESS retained | fixed-point Delta chi2: old -> updated |
|---|---:|---:|---:|---:|---:|
| DESI DR2 BAO + CMB | -0.415 -0.215/+0.211 -> -0.515 -0.209/+0.222 | -1.749 -0.613/+0.604 -> -1.460 -0.642/+0.577 | 0.353 -0.022/+0.021 -> 0.346 -0.021/+0.022 | 0.680 | 11.79 -> 8.41 |
| DESI DR2 BAO + CMB + Pantheon+ | -0.838 -0.054/+0.055 -> -0.851 -0.053/+0.055 | -0.610 -0.213/+0.197 -> -0.558 -0.210/+0.195 | 0.311 -0.006/+0.006 -> 0.312 -0.006/+0.006 | 0.831 | 9.93 -> 8.24 |
| DESI DR2 BAO + CMB + Union3 | -0.666 -0.088/+0.089 -> -0.691 -0.087/+0.088 | -1.081 -0.298/+0.285 -> -0.994 -0.301/+0.280 | 0.327 -0.008/+0.009 -> 0.327 -0.009/+0.009 | 0.783 | 16.62 -> 14.04 |
| DESI DR2 BAO + CMB + DES-Y5 SN | -0.753 -0.056/+0.058 -> -0.767 -0.056/+0.057 | -0.853 -0.230/+0.210 -> -0.800 -0.226/+0.211 | 0.319 -0.006/+0.006 -> 0.320 -0.006/+0.006 | 0.817 | 20.29 -> 17.94 |

The fixed-point Delta chi2 replaces only the Lyman-alpha likelihood at
the old 2025 best-fit coordinates; it is not re-optimized and must not be
reported as the new model significance. The ESS ratio diagnoses whether
the importance update has adequate overlap with the original chain.

## Measurement and method

- Source: DESI DR2 Results IV: Alcock-Paczynski Measurements from the Lyman Alpha Forest and Cosmological Constraints, arXiv:2607.27410v3.
- Effective redshift: z=2.33.
- New measurement: DM/rd=39.32+/-0.33, DH/rd=8.600+/-0.066,
  with correlation coefficient 0.225 (paper equation 26).
- The old two-dimensional DR2 Lyman-alpha BAO-only likelihood is divided
  out and the new joint BAO+full-shape Gaussian likelihood is multiplied in.
- All other 2025 likelihoods and priors are held fixed.

## Interpretation boundary

The 2026 paper also changes the CMB combination and uses DES-Dovekie,
updated Pantheon+, and Union3.1 supernova samples. Consequently this
isolated importance update explains the effect of the new Lyman-alpha
measurement but does not reproduce the paper's new 2.7-3.5 sigma results.
The published distance numbers are rounded; the paper states that the
full data products will accompany DESI DR2 and figure points will be on
Zenodo, but those machine-readable products were not linked in v3.
