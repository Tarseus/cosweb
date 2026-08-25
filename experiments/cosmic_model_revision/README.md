# Minimal cosmological-model revision

The first stage localizes the Hubble tension in the calibration triangle
`M_B`--`r_d`--`H0`. It combines DESI DR2 BAO with uncalibrated Pantheon+ to
measure `H0*r_d`, then uses the independent SH0ES ladder to infer the required
sound horizon.

```bash
python experiments/cosmic_model_revision/triangle_calibration.py
python experiments/cosmic_model_revision/transient_early_energy.py
python -m unittest experiments/cosmic_model_revision/test_revision.py
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/evaluate_act_lite.py
repositories/AxiCLASS/class \
  experiments/cosmic_model_revision/config/lcdm_pact_lb2_mean.ini
repositories/AxiCLASS/class \
  experiments/cosmic_model_revision/config/ede_pact_lbs_map.ini
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/evaluate_ede_candidate.py
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/validate_dmde_mapping.py
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/scan_ede_dark_drag.py
repositories/AxiCLASS/class \
  experiments/cosmic_model_revision/config/ede_dark_drag_candidate.ini
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/evaluate_act_lensing.py
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/scan_dark_drag_with_lensing.py
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/summarize_model_revision.py
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/profile_common_parameters.py lcdm \
  --maxfev 130 --xatol 0.08 --fatol 0.05
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/profile_common_parameters.py ede \
  --maxfev 160 --xatol 0.08 --fatol 0.05
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/profile_common_parameters.py ede \
  --high-precision --restart-from-best --simplex-scale 0.25 \
  --maxfev 45 --xatol 0.12 --fatol 0.04
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/summarize_common_profiles.py
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/run_unwise_official_smoke.py
python experiments/cosmic_model_revision/summarize_unwise_smoke.py
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/validate_axiclass_unwise_spectra.py
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/export_unwise_solver_predictions.py \
  --solver axiclass --cosmology lcdm_profile
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/export_unwise_solver_predictions.py \
  --solver axiclass --cosmology ede_profile
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/profile_unwise_growth.py \
  --cosmology lcdm_profile
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/profile_unwise_growth.py \
  --cosmology ede_profile
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/summarize_unwise_growth.py
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/export_unwise_solver_predictions.py \
  --solver camb --likelihood three_x_two
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/export_unwise_solver_predictions.py \
  --solver axiclass --likelihood three_x_two
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/profile_unwise_growth.py \
  --cosmology lcdm_profile --likelihood three_x_two
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/profile_unwise_growth.py \
  --cosmology ede_profile --likelihood three_x_two
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/summarize_unwise_three_x_two_growth.py
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/evaluate_primary_path.py 0.900
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/profile_unwise_joint_path.py 0.900
experiments/cosmic_model_revision/.venv/bin/python \
  experiments/cosmic_model_revision/summarize_joint_path.py
```

The transient-energy scan is only a background-level filter. A model surviving
it must still be implemented in a Boltzmann code and tested against the full
CMB likelihood, BBN, lensing and structure growth before it can be called an
improvement over LambdaCDM.

The current fixed-point EDE comparison is in
`results/ede_candidate_fixed_points.json`. It uses no SH0ES information in the
fit. It is a falsification checkpoint rather than a replacement for profiling
the common cosmological parameters in both models.

The conditional corrected model is fixed-shape axion EDE plus late elastic
DM--DE momentum drag. Its implementation is cross-validated against the
authors' Class_DMDE solver in `results/dmde_mapping_validation.json`. The
official ACT DR6 lensing likelihood is pinned to v1.2.1 commit
`b386ddbb5821c1216c709f051c9289292f174d30`; the NASA LAMBDA v1.2 data tarball
has SHA-256
`bbcde3bcacd7c9a97138c4873c8a1217635a18504d15c4f86b1fba39d3601085`.

`results/model_revision_summary.json` is the current decision ledger. Strict
public likelihoods prefer no late drag at these fixed points. `Gamma_DMDE=0.6`
is retained only as a conditional, falsifiable growth-safe prediction because
the published ACT/Planck-lensing x DESI-galaxy `S8` compression is not a
model-consistent likelihood for the drag cosmology.

The main profiled comparison is now in
`results/common_profile_comparison.json`. With SH0ES held out, fixed-shape
one-parameter EDE gives `H0=70.945`, `r_d=142.513 Mpc`, and
`Delta chi2=-2.190`. Its `Delta AIC=-0.190` is a statistical tie with LCDM;
the honest three-parameter EDE penalty gives `Delta AIC=+3.810`. The minimum
revision therefore predicts the desired higher H0, but current public-data
model selection does not justify replacing LCDM or adding late dark drag.

The model-consistent growth test uses the official `unWISExLens_lklh` source pinned at
`6302c30d9e70f8e4ff2d4a84a9977b4471705179`; its v1.0 data archive SHA-256 is
`1b2d1563c5eb548ca6488ed8d60c5260d9e110b743a2e3a84620cfe46fbb6570`.
The documented `-62.1652` is reproduced to `1e-5` with the 2024-06-10 code.
The next-day upstream clustering-redshift correction changes the current-code
baseline to `-62.5462`, identically with CAMB 1.5.4 and 1.5.5. The smoke gate
therefore passes with a diagnosed stale README value; the comparison ledger is
`results/unwise_smoke_comparison.json`.

The AxiCLASS adapter now also passes: background and linear spectra agree with
CAMB within `0.292%`, and the maximum difference among the 26 final bandpowers
is `0.0534%` (`results/unwise_axiclass_validation.json`). Profiling 14 official
ACT x unWISE nuisance parameters at each primary-data cosmology gives
`chi2=36.978` for LCDM and `33.872` for fixed-shape 1pEDE. Thus this conservative
growth test does not falsify EDE and the late-drag gate remains closed. The
`Delta chi2=-3.106` cannot be added to the primary AIC because the XCorr data
share ACT lensing modes with the lensing-auto likelihood and no joint covariance
was used. See `results/unwise_growth_summary.json` and
`UNWISE_GROWTH_PROPOSAL_ZH.md`.

The overlap-safe upgrade uses the official joint `ThreeXTwoACTPlanck`
covariance. All CAMB/AxiCLASS bandpowers, including lensing auto spectra, agree
within `0.247%`. After profiling 28 ACT/Planck nuisance parameters, the joint
data give `chi2=85.256` for LCDM and `77.945` for fixed-shape 1pEDE
(`Delta chi2=-7.312`). An HMcode CMB-lensing sensitivity check retains
`Delta chi2=-6.058`. Replacing the old standalone lensing term gives a
fixed-point diagnostic `Delta(-2 log P)=-10.414`, but cosmological parameters
have not yet been re-profiled with the new joint likelihood, so this is a
priority signal rather than final model-selection evidence. See
`results/unwise_three_x_two_growth_summary.json`.

The next bounded check profiles all 28 nuisance parameters at eight points on
the continuous primary-data degeneracy path from LCDM to fixed-shape EDE. The
overlap-safe objective improves continuously by `0, 2.37, 4.16, 7.22, 9.32,
10.41` units between lambda `0` and `1`, remains improved by `10.35` at `1.1`,
and weakens to `7.87` at `1.25`. Thus the preference is continuous and has a
bounded minimum near `f_EDE~0.09`, `H0~71`, rather than being a two-endpoint or
scan-boundary artifact. The directly evaluated one-parameter AIC diagnostic is
`Delta AIC=-8.41` (`-4.41` if all three standard EDE shape parameters are
counted), but it is still not formal model selection: the scan is a
one-dimensional conditional path and the EDE shape was selected post hoc. See
`results/unwise_joint_path_summary.json`.

## Unified joint-objective decision (2026-08-24)

The earlier one-dimensional signal has now been checked in one Cobaya objective
containing ACT DR6 CMB-lite TT/TE/EE (`ell=600..6500`), DESI DR2 BAO,
uncalibrated Pantheon+, BBN, the `tau` prior, and the official
`ThreeXTwoACTPlanck` ACT+Planck-lensing x unWISE covariance. SH0ES is not used.
The split and integrated evaluations agree to `0.01497`, passing the
pre-specified `0.02` tolerance.

The fully re-profiled LambdaCDM baseline has data `chi2=244.2325` and official
nuisance-prior-penalized objective `Q=259.4277`, with
`H0=68.258 km/s/Mpc`, `Omega_m=0.30254`, and `S8=0.82243`. The validated axion
EDE point has `f_EDE=0.08956`, `log10(a_c)=-3.549`, `theta_i=2.708`, data
`chi2=238.4563`, and `Q=251.9882`, with `H0=70.945 km/s/Mpc`,
`r_d=142.513 Mpc`, and `S8=0.83265`.

Thus EDE improves the raw likelihood by `Delta chi2=-5.7762` and the objective
including official nuisance calibration priors by `Delta Q=-7.4395`. Counting
the honest three axion-EDE parameters gives `Delta AIC<=+0.224` from data alone
and `<=-1.440` with nuisance priors. The inequality holds because the tested
point belongs to the full 3pEDE space, so further optimization cannot worsen
the best fit. A naive three-degree-of-freedom conversion is only `p=0.123`, or
about `1.54 sigma`, and is not calibrated because `f_EDE=0` is a boundary where
the two shape parameters are unidentified.

The shape parameters are now passed to AxiCLASS rather than inferred along the
old interpolation path. The center is lower than all 13 fine/coarse neighbors;
the nearest points worsen the objective by `1.218..7.012`, and the broad points
by `5.126..45.843`. A small displacement suggested by a local quadratic fit was
also evaluated and was worse by `0.064`. The preference is therefore bounded
and reproducible, not an endpoint or shape-boundary artifact.

The final decision is deliberately narrower than “a more accurate cosmology
has been found”: axion EDE fits this public, non-overlapping data combination
better and raises H0 without SH0ES, but the standard three-parameter model is
an AIC tie rather than a detection or an established replacement for LambdaCDM.
No late dark drag is required. A stronger claim needs a pre-registered full
marginal posterior/evidence calculation and independent predictive data, not
more parameters.

The decision ledger is `results/integrated_joint_model_conclusion.json`; the
shape scan is `results/integrated_joint_ede_shape_scan.json`; and the objective
validation is `results/integrated_joint_objective_validation.json`.

```bash
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/export_act_lite_arrays.py
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/validate_integrated_joint_objective.py
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/profile_integrated_joint.py lcdm \
  --cycles 1 --nuisance-first --restart \
  --nuisance-maxiter 120 --nuisance-maxfun 1200 \
  --cosmology-maxiter 5 --cosmology-maxfun 90
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/scan_integrated_ede_shape.py
envs/unwise-smoke/bin/python \
  experiments/cosmic_model_revision/summarize_integrated_comparison.py
```

Pinned versions: AxiCLASS `ae9609e1f96ddebbb6cc8a46de94512514c68781`,
`unWISExLens_lklh` `6302c30d9e70f8e4ff2d4a84a9977b4471705179`, Cobaya
3.5.1, SciPy 1.13.1, and NumPy 1.26.4.
