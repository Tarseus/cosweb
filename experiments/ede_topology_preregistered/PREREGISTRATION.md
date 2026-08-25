# Preregistration: phase information in the axion-EDE cosmic web

Version 1.0, frozen 2026-08-24 UTC, before any EDENS data are inspected and
before any science-resolution local EDE simulation is run.

## Question and scope

Can the nonlinear topology of the three-dimensional matter field distinguish
the published EDENS best-fit axion early-dark-energy (EDE) cosmology from its
published best-fit Lambda-CDM comparator after conditioning on the one-point
rank distribution and the measured power spectrum?

This study tests a specified model pair; it does not fit a new cosmological
model.  The only mechanism control is a Lambda-CDM run with the EDE model's
standard cosmological parameters and no early scalar field.

## Frozen cosmologies

Parameters reproduce Table 1 of Hodgson et al. 2026, arXiv:2608.17212.  The
particle masses reported there imply massless rather than 0.06 eV massive
neutrinos, because Omega_m = Omega_cdm + omega_b/h^2 reproduces both masses and
the tabulated S8 values.

| parameter | LCDM | EDE | shifted-LCDM control |
|---|---:|---:|---:|
| H0 [km/s/Mpc] | 68.21 | 72.19 | 72.19 |
| omega_b | 0.02250 | 0.02253 | 0.02253 |
| Omega_cdm | 0.2530 | 0.2506 | 0.2506 |
| 1e9 A_s | 2.216 | 2.215 | 2.215 |
| n_s | 0.9686 | 0.9889 | 0.9889 |
| f_EDE(z_c) | 0 | 0.122 | 0 |
| log10(z_c) | -- | 3.562 | -- |
| theta_i | -- | 2.83 | -- |
| n in V proportional to [1-cos(theta)]^n | -- | 3 | -- |

All three models use N_ur=3.046, N_ncdm=0, flat geometry, and w=-1 at late
times.  For monofonIC/AxiCLASS, log10(a_c)=-3.562.  The local EDE run follows
the EDENS approximation: EDE affects the initial transfer functions; after the
start redshift, SWIFT evolves the corresponding matter cosmology with a late
cosmological constant.  This approximation must be quantified, not assumed,
before interpretation.

## Simulations and blinding

The science suite consists of 16 independent random seeds.  Within each seed,
all three models use the same Gaussian white-noise realization and identical
numerical settings.  The target configuration is a 300 physical Mpc periodic
box, 128^3 collisionless particles, 2LPT at z_start=99, evolved with the pinned
SWIFT Flamingo-release commit to z=1, 0.5, and 0.  The box length passed to
monofonIC is 300*h Mpc/h so every output box has the same physical length.

The 32^3 IC runs are integration smoke tests and are excluded from every
hypothesis test.  A timing pilot may change the target resolution or number of
seeds only through a dated amendment written before inspecting cosmology
contrasts.  A valid reduced design must retain at least 12 independent paired
seeds, at least 96^3 particles, and a box of at least 250 physical Mpc.

Model filenames used by the analysis are replaced by labels A, B, C.  The
label mapping is not read by the statistics/plotting program until it has
written the frozen primary-test result.  Numerical health checks may use the
mapping but may not inspect topology contrasts.

## Field construction

The primary snapshot is z=1.  Particles are deposited by periodic CIC onto a
128^3 grid, divided by the mean density, smoothed by a periodic Gaussian with
sigma=5 physical Mpc, and transformed to log10 density.  The filtration is the
high-density superlevel filtration indexed by volume filling fraction, so any
strictly monotone one-point remapping leaves the statistic unchanged.

Persistent homology is computed with GUDHI PeriodicCubicalComplex over GF(2).
The required topological unit check is the essential Betti vector [1,3,3,1]
for the three-torus.  A run failing this check is invalid.

## Power-spectrum-conditioned primary statistic

For each field and each seed, define

    A1 = integral from f=0.10 to 0.70 of beta_1(f)/V df,

evaluated at f=0.10,0.125,...,0.70 by the trapezoid rule.  H1 is fixed a priori
because it measures cosmic-web tunnels/loops and was the dominant connectivity
channel in the independent FLAMINGO pipeline validation.

Generate 16 real-valued Fourier-phase surrogates for every field.  A surrogate
keeps the measured Fourier modulus exactly, uses phases from a seeded real
Gaussian field (therefore satisfying Hermitian symmetry), and is analyzed with
the same filling-fraction filtration.  Define

    R1 = log(A1_real / mean(A1_surrogate_1..16)).

R1 removes the Gaussian-topology expectation associated with that realization's
measured power spectrum; because the filtration uses ranks, it is also
insensitive to the one-point density PDF.  The primary paired effect is

    D_s = R1_EDE,s - R1_LCDM,s

over the 16 independent seeds.

## Primary test and claim threshold

The null is symmetry of D_s about zero.  The sole primary p-value is the exact
two-sided paired sign-flip randomization p-value over all 2^16 sign patterns,
using the absolute studentized mean as the statistic.  No seed may be removed
based on its scientific value; exclusions require a model-blind numerical
failure rule below.

A "detected EDE topology difference beyond P(k)" may be claimed only if all of
the following hold:

1. exact two-sided p < 0.0027 at z=1;
2. the median paired effect has the same sign at sigma=4 and 6 Mpc;
3. the same sign is obtained at z=0.5;
4. the sign is unchanged in the 96^3 and 160^3 analysis-grid checks;
5. the held-out EDENS pair has the same sign, and a 4^3 matched subvolume block
   bootstrap 95% interval excludes zero;
6. no failed numerical-validity condition below applies.

If item 1 fails, the result is a null/constraint result and no discovery wording
is allowed.  If item 1 passes but any item 2--5 fails, the result is a numerical
or external-validation inconsistency, not a discovery.

## Mechanism and secondary analyses

The shifted-LCDM control decomposes the total EDE-vs-LCDM contrast into an early
scalar contribution (EDE minus shifted-LCDM) and the contribution of shifted
standard parameters (shifted-LCDM minus LCDM).  These are secondary and use
Benjamini-Hochberg FDR q=0.05 together with H0/H2, z=0, unconditioned A1, and
fixed-number-density halo-field topology.  They cannot rescue a failed primary
test.

The EDENS external analysis uses z=1 halo catalogs at fixed number density
3e-4 Mpc^-3, unweighted CIC on a 256^3 global grid, sigma=10 Mpc, and 64
non-overlapping 300 Mpc subvolumes.  If either catalog lacks the required number
of reliable M_200c halos, the density is lowered equally for both models to the
largest multiple of 1e-5 Mpc^-3 supported above 1e12 solar masses.  This is the
only allowed feasibility fallback.

## Numerical failure and exclusion rules

A seed is excluded as a whole triplet, before unblinding, only for a nonzero
process exit, missing/corrupt snapshot, nonfinite coordinate/velocity, wrong
particle count, box mismatch above 1e-6, essential Betti mismatch, or SWIFT
energy/time-integration error identified by a fixed log parser.  If fewer than
12 triplets remain, no primary claim is made.

Power-spectrum surrogate validation requires maximum relative Fourier-modulus
error below 1e-10 (excluding modes with zero modulus).  CIC particle-number
conservation must hold to relative 1e-12.  The initial paired cross-correlation
coefficient must exceed 0.999 for all populated bins below 0.7 times Nyquist.

## Stopping rule and reporting

No statistic, filling-fraction interval, smoothing scale, redshift, seed, or
cosmology parameter is optimized after model contrasts are seen.  Work stops
when the frozen primary and required validation checks are complete.  Positive,
negative, and null outcomes are all reported with effect sizes, exact p-values,
software commits, configuration files, raw summary tables, and all amendments.

## Amendment 1 -- neutrino convention (2026-08-24 UTC, pre-contrast)

The initial draft inferred massless neutrinos from the rounded EDENS particle
masses.  The parameter-source paper (Poulin et al. 2019, arXiv:1811.04083,
Methods) explicitly fixes two massless species and one 0.06 eV massive species.
No science-resolution run or topology contrast had been made when this was
found.  The frozen implementation is therefore corrected to N_ur=2.0328,
N_ncdm=1, m_ncdm=0.06 eV for all three models.  CLASS/monofonIC Omega_m includes
the massive-neutrino density, while the cold particle mass carries only
Omega_cdm+Omega_b, matching the particle masses reported by EDENS and SWIFT's
cosmology convention.  This replaces the sentence specifying N_ncdm=0 above;
all hypotheses, statistics, thresholds, and stopping rules are unchanged.

## Amendment 2 -- frozen randomization and flat SWIFT background

Frozen 2026-08-24T09:50:37Z, after 32^3 integration/analysis smoke tests but
before generating any science-resolution IC and before inspecting any
science-resolution cosmology contrast.

The 16 simulation seeds are fixed to the consecutive integers 26082401 through
26082416.  The same seed is used by all three models in a triplet.  Fourier
surrogate seeds are the first 64 bits of SHA-256 of the UTF-8 string
`ede-topology-v1|<simulation-seed>|<snapshot-redshift>|<sigma-Mpc>|<grid>|<index>`,
reduced modulo 2^63; thus the same surrogate phase set is used across models
within a paired comparison.  Indices are 0 through 15.

The randomly drawn blinded label order is frozen in
`runs/blinding/model_key.json`; primary-analysis code is forbidden to read that
file until it has atomically written its result with labels A/B/C.

The initial smoke YAML supplied `Omega_lambda=1-Omega_m`, which made SWIFT
report a curvature of minus the present radiation density, while monofonIC
internally enforces the registered flat geometry by subtracting radiation from
dark energy.  Science YAML (and corrected smoke YAML) therefore uses
`Omega_lambda=1-Omega_m-Omega_r`: 0.6971777135755639 for LCDM and
0.7048623425976572 for EDE/shifted-LCDM.  Here Omega_r is evaluated with the
same T_CMB=2.7255 K and N_ur=2.0328 convention as monofonIC.  This is an
implementation correction, not a fitted parameter change.

A resource-only 128^3, 300 Mpc LCDM timing pilot with seed 26082401 is allowed
and may be reused in the frozen suite.  The 128^3, 16-seed target is retained
if extrapolated full-suite cost is at most 36 wall-clock hours and 1 TiB on
g53.  Otherwise the already registered minimum (96^3, 250 Mpc, 12 seeds) is
selected without viewing any EDE-minus-LCDM topology contrast.

## Amendment 3 -- scope of the initial phase-correlation gate

Frozen 2026-08-24T10:38:57Z, after generating the science ICs and completing
the allowed single-model LCDM timing pilot, but before running any
science-resolution EDE or shifted-LCDM evolution and before calculating any
science-resolution topology statistic or model contrast.

The 0.7-Nyquist, r>0.999 initial-density phase gate is retained without change
for the registered primary EDE/LCDM pair.  All 16 primary pairs pass it (minimum
over seeds and populated shells 0.99908785).  It is clarified that this gate is
not an exclusion rule for the shifted-LCDM mechanism control.  That control has
the EDE standard parameters but no early scalar, giving sigma8=0.901723 rather
than 0.826347 for LCDM.  Applying CIC after finite 2LPT particle displacements
therefore measures legitimate amplitude-dependent second-order phase coupling,
not just equality of the input Gaussian phases: 13 of 16 LCDM/shifted pairs
fall slightly below the originally intended white-noise threshold, while all
EDE/shifted pairs pass.

For the shifted control, common phases are instead certified by identical
NGENIC seed, generator, grid, corner-mode setting, particle load, and ID
ordering in the frozen configurations; its displaced-field correlations are
reported but do not exclude a triplet.  No numerical threshold is fitted to
the observed shifted-control values.  The primary statistic, threshold,
EDE/LCDM validity rule, seed count, and all claim gates are unchanged.

## Amendment 4 -- numerical enforcement of the frozen surrogate gate

Frozen 2026-08-24T20:00:40Z after all science N-body runs passed model-blind output
validation and during the first blinded topology execution, but before any
per-field topology JSON or primary-test result was successfully written and
before the semantic model key was read by an analysis program.

The initial long-double Fourier surrogate implementation failed the already
registered relative-modulus gate for all 32 primary fields.  The maximum
round-trip residuals were of order 1e-10 to 1e-9 and arose in the weakest
non-zero modes after transforming the constrained spectrum to a real field and
back.  No R1 value or model contrast was inspected.  The implementation now
alternates the real-field constraint with the same exact target-modulus
projection for at most 64 deterministic iterations, retaining the original
seeded phases.  The original strict requirement, maximum relative error below
1e-10 over every non-zero target mode, remains unchanged.  No hypothesis,
statistic, field setting, seed, label, threshold, or claim rule is modified.

## Amendment 5 -- machine-resolvable Fourier modes

Frozen 2026-08-24T20:17:19Z after the 64-iteration Amendment 4 implementation
allowed 24 of 32 blinded fields to finish but left eight fields above the
literal all-nonzero-mode relative gate.  No primary aggregate or unblinded
result existed.  Individual R1 values under blind labels had been printed by
successful workers, so this is explicitly a post-single-field, pre-aggregate
numerical amendment rather than a pristine pre-analysis amendment.

Diagnosis of a failing mode found target amplitude 1.262e-7, only 1.225e-12 of
the largest mode, with absolute round-trip error 2.975e-17.  Relative error on
such Gaussian-damped tail modes is governed by long-double FFT absolute
roundoff and is not a realizable all-modes constraint.  “Non-zero” for the
relative gate is therefore operationally defined as machine-resolvable:
amplitude greater than sqrt(epsilon_longdouble) times the maximum amplitude.
The original maximum relative-error threshold of 1e-10 is retained on that
set.  A new complementary all-mode gate requires maximum absolute modulus
error divided by maximum target amplitude below 1e-15.  Fixed-coefficient
iterative refinement retains the originally seeded phases and target modulus.

This change is label-independent and was selected from numerical residuals,
not an EDE-minus-LCDM aggregate.  Nevertheless, the literal original
all-mathematically-nonzero gate was not attainable and is recorded as a
preregistration deviation.  Any positive result must disclose this deviation;
the untouched original protocol alone cannot support the strongest
“fully preregistered discovery” wording.
