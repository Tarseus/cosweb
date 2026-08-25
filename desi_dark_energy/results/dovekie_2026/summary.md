# DESI DR2 DES-Dovekie and 2026 Lyman-alpha update

This diagnostic starts from the official 2025 DESI+CMB+DES-Y5 w0waCDM
chain. It separately replaces DES-Y5 with DES-Dovekie and replaces the
Lyman-alpha BAO-only likelihood with the 2026 full-shape likelihood.
The 2025 CMB likelihood is held fixed.

| Variant | w0 median (16%,84%) | wa median (16%,84%) | Omega_m median (16%,84%) | ESS | ESS retention | max weight | Gaussian LCDM distance |
|---|---:|---:|---:|---:|---:|---:|---:|
| baseline_2025 | -0.7534 (-0.8092,-0.6950) | -0.8529 (-1.0825,-0.6428) | 0.3191 (0.3134,0.3246) | 37164 | 1.000 | 0.0001 | 4.325 |
| lya_fullshape_only | -0.7667 (-0.8232,-0.7100) | -0.7998 (-1.0255,-0.5883) | 0.3198 (0.3141,0.3253) | 30367 | 0.817 | 0.0002 | 4.100 |
| dovekie_only | -0.8069 (-0.8597,-0.7515) | -0.7271 (-0.9439,-0.5147) | 0.3133 (0.3082,0.3188) | 11562 | 0.311 | 0.0019 | 3.506 |
| lya_fullshape_and_dovekie | -0.8205 (-0.8742,-0.7649) | -0.6728 (-0.8844,-0.4444) | 0.3140 (0.3089,0.3195) | 7804 | 0.210 | 0.0027 | 3.232 |

## Numerical validation

- The 64-knot distance interpolation reproduces the official DES-Y5
  per-sample chi2 up to an irrelevant mean offset, with residual RMS
  0.000617488.
- The Dovekie inverse covariance is unpacked and absolute-magnitude
  marginalized following the public Cobaya DESDovekie likelihood.
- Low ESS or a concentrated maximum weight limits posterior conclusions.

## Interpretation boundary

This is still importance sampling, not an independently converged chain.
The 2026 DESI paper also updates the CMB likelihood and therefore remains
the authoritative source for its quoted parameter constraints and model
significances. This experiment isolates which direction and how strongly
the public DES-Dovekie and Lyman-alpha updates move the 2025 posterior.

## Provenance

- Parent chain: DESI DR2 BAO+CMB+DES-Y5, 2025 official release v1.0.
- DES-Dovekie data: pinned sn_data commit
  61d96434cafc2770928322c38e5a750e686368ae.
- Lyman-alpha update: arXiv:2607.27410v3, equation 26.
- DES-Dovekie likelihood format: Cobaya 3.6.1 DESDovekie implementation.
