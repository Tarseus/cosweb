# GPU cosmic-web surrogate feasibility result

Date: 2026-08-19 UTC  
Source simulation: completed reduced FLAMINGO m10 run at SWIFT commit
`c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`

## Result

The GPU pipeline works, and a small neural residual learns some nonlinear
field evolution, but this first single-realization model is not yet a
scientifically adequate replacement for the physical baseline.

The held-out transition is z=1 to z=0.5. It is excluded from training.

| Metric | Linear-growth baseline | Neural residual |
|---|---:|---:|
| Density-field correlation with SWIFT | 0.67766 | 0.69960 |
| Median relative power-spectrum error | 8.69% | 12.29% |

The neural correction improves spatial field correlation by 0.02194, but
worsens power-spectrum fidelity by 3.60 percentage points. This is a useful
feasibility result rather than a validated emulator.

## Data and method

- Six CDM snapshots at z = 5, 3, 2, 1, 0.5, 0.
- 729,000 CDM particles per snapshot.
- Periodic cloud-in-cell deposition on 96^3 grids, followed by fixed smoothing.
- Training transitions: 5->3, 3->2, 2->1, and 0.5->0.
- Physics baseline: density-contrast growth proportional to scale factor.
- Learned model: periodic 3-D CNN predicting a residual over the baseline.
- Losses: log-density, density, mean-mass, and Fourier-amplitude terms.
- Hardware: one NVIDIA GeForce RTX 3090 with PyTorch 2.6/CUDA 12.4.
- Final training: 500 steps in about 17 seconds (model timer).

## Interpretation

The model sharpens the temporal prediction enough to improve field-level
correlation, demonstrating that the installed GPU stack and the proposed
hybrid workflow are viable. Its degraded power spectrum shows why a visually
plausible field cannot yet be treated as a physical simulation.

A stronger-frequency-loss trial was also rejected because it was unstable and
produced a much larger power-spectrum error. The next scientifically meaningful
step requires multiple independent initial-condition realizations and a stable
radially binned spectral constraint, rather than more tuning on this one box.

This prototype cannot support or replace the full 1 cGpc FLAMINGO L1_m10 run.
