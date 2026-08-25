# GPU cosmic-web surrogate prototype

This bounded experiment tests whether a GPU neural residual can improve a
linear-growth density-field baseline on the completed reduced FLAMINGO run.

- Input data: six CDM snapshots at z = 5, 3, 2, 1, 0.5, 0.
- Representation: 96^3 periodic cloud-in-cell density grids.
- Physics baseline: linear growth of density contrast with scale factor.
- Learned component: small periodic 3-D CNN that predicts only the nonlinear
  residual, trained with field, mass, and Fourier-amplitude losses.
- Held-out transition: z = 1 to z = 0.5.

This is a feasibility prototype on one cosmological realization, not a model
that can generalize to new initial conditions or replace SWIFT/FLAMINGO.
