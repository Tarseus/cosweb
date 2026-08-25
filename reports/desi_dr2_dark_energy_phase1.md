# DESI DR2 dynamic dark-energy experiment: phase 1

Date: 2026-08-19

## Objective

Reproduce the chain-level preference for dynamic dark energy reported in DESI
DR2 Results II, and measure how the result changes between Pantheon+, Union3,
and DES-Y5 supernova samples before proposing any physical modification.

## Official inputs

- Paper: DESI Collaboration, arXiv:2503.14738.
- Product release: DESI DR2 BAO cosmology results v1.0.
- Models: flat LambdaCDM (`base`) and `w0waCDM` (`base_w_wa`).
- DESI baseline CMB: Planck PR3 low-ell TT/EE, Planck PR4 NPIPE CamSpec
  high-ell TTTEEE, and Planck PR4 + ACT DR6 lensing.
- Supernova alternatives: Pantheon+, Union3, and DES-Y5 SN.

The exact source URLs and expected MCMC chain sizes are recorded in
`desi_dark_energy/config/datasets.json`.

## Reproduction level

This phase downloads and analyzes official posterior chains and official
posterior-maximization outputs. It reproduces parameter contours, weighted
credible intervals, and best-fit Delta chi2. It does not rerun the underlying
Planck, ACT, BAO, or SN likelihoods.

## Resource inventory and estimate

- g53: 112 physical CPU cores / 224 hardware threads.
- RAM: 503 GiB total, about 470 GiB available at inventory time.
- Project filesystem: 14 TiB total, about 11 TiB available.
- Official MCMC chains selected here: 335,911,940 bytes (about 320.4 MiB).
- Expected peak analysis RAM: below 2 GiB.
- Expected runtime: a few minutes on one CPU core.

No scheduler allocation, GPU, SWIFT build, or FLAMINGO input is required.

## Acceptance criteria

1. All selected files match the expected byte sizes in the manifest.
2. The analysis reports weighted 68% intervals for `w` and `wa` for all four
   combinations.
3. The LambdaCDM-to-w0waCDM best-fit Delta chi2 is calculated from the official
   `chi2` columns.
4. A common-axis 68%/95% contour plot marks the LambdaCDM point (-1, 0).
5. Differences among the three SN samples are reported before any new physical
   model is introduced.

## Next decision

If the preference is stable across SN samples and is not driven by one DESI
redshift bin, proceed to redshift-resolved likelihood analysis. If it is
sample-specific, prioritize SN calibration and covariance diagnostics instead
of new dark-energy physics.

## Redshift diagnostic extension

The redshift-resolved extension pins and records the official Cobaya BAO and SN
data repositories. It performs BAO leave-one-bin-out importance reweighting and
SN leave-one-redshift-interval-out covariance analysis. Outputs are stored in
`desi_dark_energy/results/redshift_diagnostics/`.

