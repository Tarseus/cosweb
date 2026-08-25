# CF4 bulk-flow pilot report

Date: 2026-08-19 UTC

## Result

The simulation-side spherical bulk-flow measurement works on the completed
reduced FLAMINGO snapshot. For 128 deterministic random observers, using
mass-weighted CDM peculiar velocities after removing the box centre-of-mass
drift, the median amplitude falls from 256 km/s at 3.405 `h^-1 Mpc` to 71
km/s at 30.645 `h^-1 Mpc`.

| Radius (`h^-1 Mpc`) | Median (km/s) | 16–84% (km/s) | 95% (km/s) |
|---:|---:|---:|---:|
| 3.405 | 256.4 | 160.3–373.6 | 421.6 |
| 6.810 | 230.4 | 152.7–332.0 | 363.1 |
| 10.215 | 206.3 | 126.5–294.0 | 338.3 |
| 13.620 | 181.6 | 125.7–243.9 | 290.0 |
| 20.430 | 132.4 | 96.4–173.9 | 203.2 |
| 27.240 | 92.1 | 62.8–115.6 | 132.1 |
| 30.645 | 71.4 | 51.7–92.8 | 101.8 |

This decreasing trend is physically sensible: averaging over a larger sphere
cancels progressively more small-scale velocity structure. It is a pipeline
check, not evidence for or against the reported Cosmicflows-4 anomaly.

## Provenance and scope

- Snapshot: reduced `FLAMINGO-L1_m10`, redshift 0, 729,000 CDM particles.
- Box: 100 Mpc; `h=0.681`.
- SWIFT commit: `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`.
- Window: periodic spherical top-hat, CDM mass weighted.
- Observer seed: `20260819`.

The largest geometrically valid radius in this box is 34.05 `h^-1 Mpc`.
Cosmicflows-4 claims of interest use approximately 150–200 `h^-1 Mpc`, so
this box lacks both the necessary volume and the long-wavelength modes.
Furthermore, the observational minimum-variance estimator acts on noisy radial
peculiar velocities with an anisotropic survey window; it is not identical to
the three-dimensional mass-weighted statistic used here.

## Observational data status

The primary catalogue was identified as VizieR `J/ApJ/944/94/table4`: 38,053
galaxy groups with group distances and peculiar velocities. The official file
is:

`https://cdsarc.cds.unistra.fr/ftp/J/ApJ/944/94/table4.dat.gz`

The first download attempt accidentally disabled the configured proxy and
therefore timed out during DNS resolution. A host-network retry through
`127.0.0.1:17898` succeeded: the proxy returned HTTP 204 on its connectivity
check and the complete official `table4.dat.gz` was downloaded. Its gzip stream
passes integrity validation and expands to 38,053 rows.

## Catalogue-level observational result

The fixed-width table has now been parsed and a Kaiser (1988) maximum-likelihood
radial-velocity estimator implemented using the same weighting equation as the
public Whitford et al. code. The calculation uses the catalogue's `Vpwf`
(Watkins--Feldman peculiar velocity), propagates `e_DMzp/5` as the log-distance
ratio error, and adds `sigma_star=300 km/s` in quadrature. A synthetic six-axis
test recovers a known three-dimensional flow to numerical precision.

For a simple maximum-distance cut, the measured amplitude is 129.3 km/s at
150 `h^-1 Mpc`, 127.5 km/s at 200 `h^-1 Mpc`, and 123.6 km/s for all 38,004
usable groups. This result does **not** reproduce the published large-amplitude
claim. Whitford et al. report a raw Kaiser value of 302 km/s and a mock-bias
corrected value of 408 km/s at an effective depth of 49 `h^-1 Mpc`. That
discrepancy is scientifically useful, but is not yet evidence
against the claim: the VizieR group table and a hard distance cut are not the
same input product or window as the EDD catalogue and minimum-variance ideal
survey used in the paper. The small component errors written to the CSV are
measurement-only Kaiser errors; they exclude cosmic variance and therefore
must not be used as a tension significance.

The author implementation was pinned at GitHub commit
`fc818a1632826b54975f7fd372ead28872b018fa`. Its MVE path constructs dense
survey covariance matrices, so running it naively for 38,000 groups would be a
substantial memory/time job. Reproducing the published number next requires the
paper's exact EDD input sample and selection/window, not merely more compute on
the VizieR table.

## 2026 reanalysis and targeted reproduction

Nusser & Tully (2026), arXiv:2608.14265v1, substantially changes the
interpretation. Its global All Individual result is only 2.29 sigma for the
dipole and 2.36 sigma jointly through 300 `h^-1 Mpc`. The strongest localized
feature is instead the 120--160 `h^-1 Mpc` bin: 628 +/- 82 km/s and 3.40 sigma.
Removing 6dFGS reduces that bin to 1.56 sigma, demonstrating strong survey-window
dependence. The paper releases neither new data products nor analysis code.

The official arXiv source and VizieR Table 2 were downloaded. We implemented
its Planck-2018 redshift placement, logarithmic distance-modulus velocity,
100 km/s error floor, non-overlapping bins, and joint monopole-plus-dipole
weighted fit. The synthetic joint-fit test passes.

Our bin counts nearly reproduce the paper (differences of 2--21 objects per
bin), but the 120--160 `h^-1 Mpc` amplitude is 411 +/- 80 km/s rather than
628 +/- 82 km/s. The 90--120 bin is closer: 548 +/- 61 km/s versus the paper's
578 km/s. This is not an interchangeable reproduction because the published
VizieR table omits the native EDD heliocentric-redshift and per-catalog
acceptance fields used by the authors; the paper explicitly says no processed
data or code were released. The near-identical counts make the residual
120--160 discrepancy a concrete reproducibility target rather than a vague
software failure.

Scientifically, current evidence does not support a uniform unexplained CF4
bulk flow. The defensible target is now the localized negative-SGX feature at
90--160 `h^-1 Mpc` and its dependence on 6dFGS/TFR calibration and angular
selection.

### Public-data leave-one-out result

Table 2 identifies membership in TFR, SN, and aggregate FP, so those removals
were run directly. Membership reproduction is very strong: in 90--120 the
public table selects exactly 1,654 TFR and 178 SN objects, identical to the
paper; in 120--160 it selects 500 TFR (paper 501) and 108 SN (identical).

| Bin (`h^-1 Mpc`) | Removed | This work: SGX / amplitude (km/s) | Paper: SGX / amplitude (km/s) |
|---|---|---:|---:|
| 90--120 | none | -508 / 548 | -545 / 578 |
| 90--120 | TFR | -415 / 449 | -461 / 479 |
| 90--120 | SN | -507 / 564 | -551 / 600 |
| 120--160 | none | -394 / 411 | -556 / 628 |
| 120--160 | TFR | -328 / 357 | -513 / 594 |
| 120--160 | SN | -391 / 413 | -633 / 724 |

The 90--120 response to removing TFR is qualitatively and quantitatively
similar: SGX shifts toward zero and the amplitude falls. The 120--160 result
does not reproduce even though the membership counts do. This sharply narrows
the discrepancy to velocity construction/calibration fields absent from the
VizieR table or to an unreleased analysis detail.

### Independent reconstruction of SDSS and 6dFGS membership

The official Springob et al. 6dFGSv catalogue (8,885 rows) was downloaded
from CDS and position-matched to CF4 at one arcsecond. It produces exactly
7,097 CF4 matches, equal to the 2026 paper's full 6dFGS count. The official
Howlett et al. SDSS PV catalogue was downloaded from Zenodo record 6824749;
its MD5 is the published `b5b6e31caf7ea469c2ac2cb775fa8d14`. PGC matching
finds 34,045 CF4 objects, versus 34,043 reported in the paper.

| Bin (`h^-1 Mpc`) | Removed | Remaining, this/paper | This work: SGX / amplitude | Paper: SGX / amplitude |
|---|---|---:|---:|---:|
| 90--120 | SDSS | 4,187 / 4,184 | -666 / 714 | -612 / 657 |
| 90--120 | 6dFGS | 4,668 / 4,670 | -405 / 435 | -510 / 537 |
| 120--160 | SDSS | 3,869 / 3,875 | -744 / 773 | -665 / 691 |
| 120--160 | 6dFGS | 5,403 / 5,384 | -149 / 195 | -411 / 471 |

Units for SGX and amplitude are km/s. The independently reconstructed masks
confirm the paper's qualitative window result: removing SDSS increases the
negative-SGX flow, while removing 6dFGS decreases it. In our public-data
calculation the 6dFGS dependence is even stronger, reducing the 120--160
amplitude from 411 to 195 km/s. Because the membership counts are essentially
identical, the remaining numerical disagreement is not explained by a failed
catalog cross-match. Removing all FP objects remains only a diagnostic and is
not a substitute for either named survey removal.

### Raw-spectrum acquisition pilot

A bounded target manifest was generated for the scientifically important
120--160 `h^-1 Mpc` shell. It contains the ten lowest formal velocity-error
CF4 matches from each of SDSS PV and 6dFGSv. SDSS `specObjID` values are parsed
as exact decimal integers (not floating point), decoded to plate/MJD/fibre, and
checked against the catalogue plate field. The machine-readable result is
`results/spectra_pilot_manifest.csv`.

Eight SDSS DR17 spectra were downloaded through the official SAS endpoint to
`data/spectra_pilot/sdss/` (5.05 MiB total). Astropy opened every FITS file
without structural errors; their header plate, MJD, and fibre values all match
the requested identifiers, and each contains 10 or 12 HDUs. These legacy files
do not carry FITS `CHECKSUM`/`DATASUM` keywords. The remaining two SDSS
targets use BOSS-era plates and therefore do not exist under the legacy
`redux/26` path; they remain in the manifest without claiming a successful
download.

The official 6dFGS WFAU service is reachable over HTTP. Its legacy SQL and
display interfaces were resolved to the official per-target DR3 FITS paths.
All ten selected 6dFGSv files were downloaded to
`data/spectra_pilot/6dfgs/` (2.46 MiB total) and opened successfully with
Astropy. Every file contains five imaging HDUs followed by at least one V, R,
and combined VR spectral triplet; repeated observations add further triplets.
The direct URLs are recorded in the manifest so this acquisition is repeatable.

### Raw-spectrum consistency test

Eighteen downloaded spectra (eight SDSS and ten 6dFGS) were tested. All SDSS
redshift warning flags are zero. Their FITS redshifts agree with the public
SDSS PV catalogue to a median `c Delta z` of -0.09 km/s and a maximum absolute
difference of 0.14 km/s. Thus this pilot finds no SDSS file/catalogue redshift
inconsistency.

All selected 6dFGS spectra have quality flag 4. The median pixel-level S/N proxy
is 16.9 (versus 38.2 for SDSS), but the values are not directly comparable
between instruments and reductions. The 6dFGS absorption-template redshift
differs from its adopted heliocentric redshift by a median 47.5 km/s and at
most 68.1 km/s. Differences between FITS heliocentric redshifts and catalogue
CMB-frame redshifts are sky dependent, as expected from the frame change, and
must not be interpreted as a survey zero-point offset.

One useful catalogue-level finding is that the ten matched CF4 velocities are
not always the original 6dFGSv galaxy velocities: the largest difference is
1,920 km/s for PGC 65661. Its 6dFGSv galaxy velocity is 12,474 km/s, while CF4
uses 14,394 km/s; the 6dFGSv group velocity is 13,823 km/s. This points to
group assignment/redshift homogenization as a concrete item to audit before
attributing the SDSS/6dFGS leave-one-out difference to raw spectral calibration.
Machine-readable per-object metrics and a JSON summary are in `results/`.

### Full-catalogue black-box calibration audit

The source-to-CF4 velocity mapping was then audited for all 34,045 SDSS and
7,097 6dFGS matches. CF4 preserves the source CMB-frame galaxy velocity within
10 km/s for 99.9765% of SDSS and 97.506% of 6dFGS matches. Median residuals are
effectively zero, and least-squares residual dipoles are only 0.08 and
1.39 km/s, respectively. There is therefore no evidence for a broad
direction-dependent redshift recalibration between these source catalogues and
CF4.

Only eight SDSS and 177 6dFGS matches differ by more than 10 km/s; one SDSS and
30 6dFGS matches differ by more than 100 km/s. PGC 65661 is the sole 6dFGS
case above 500 km/s and is an extreme exception. In the approximate velocity
range corresponding to the 120--160 `h^-1 Mpc` shell, only 1/5,085 SDSS and
27/3,192 6dFGS matches differ by more than 10 km/s. Consequently these rare
redshift substitutions cannot plausibly explain the survey-wide leave-one-out
bulk-flow response by themselves.

This negative result narrows the unknown calibration problem: the important
unreconstructed operations are now the FP/log-distance zero points, selection
corrections, grouping used for distance estimates, and final statistical
weights—not a general replacement of the measured redshifts. The complete
per-object audit is `results/catalog_calibration_audit.csv`, with aggregate
statistics in `results/catalog_calibration_audit.json`.

The PGC 65661 tail case was investigated separately using NED, its 6dFGS FITS
spectrum, CF4 group fields, and nearby redshift objects. The evidence indicates
a probable catalogue/H I beam-confusion association: the true optical galaxy is
at `z~0.042`, while two galaxies only 1.41 and 2.09 arcmin away are at
`z~0.0485`, consistent with the higher-redshift group CF4 assigned to it. The
full object-level evidence and interpretation boundary are recorded in
`PGC_65661_INVESTIGATION.md`.

### Constrained-initial-field forward-prediction prototype

A coarse linear forward model was tested before attempting a constrained
N-body run. CF4 velocities between 40 and 160 `h^-1 Mpc` constrain 728
continuity-equation Fourier coefficients in a 400 `h^-1 Mpc` box. The inferred
density-mode amplitudes are back-scaled to `z=49` and linearly grown to `z=0`.
The split is group-aware: all members of 2,303 held-out groups (3,197 galaxies)
are excluded from the 9,211-group training set, preventing same-group leakage.

On held-out objects the predicted and observed radial velocities have Pearson
correlation 0.228. RMSE is 1,775.8 km/s, versus 1,844.0 km/s for a weighted-mean
zero-information baseline, an improvement of 3.69%. Changing the retained mode
resolution from 342 to 1,330 coefficients gives correlations 0.2281--0.2275 and
RMSE improvements 3.68--3.63%, so the weak positive result is not specific to
one mode count. PGC 62934 is one illustrative held-out record: 791 km/s
predicted versus 835 km/s observed, with a 211 km/s catalogue error; individual
cases also include large misses, as expected from the aggregate RMSE.

This establishes measurable out-of-sample predictive information in the
surrounding velocity field, but not a precision prediction of individual
galaxies. The model is linear, with retained wavelengths of roughly
58 `h^-1 Mpc` and above, and the public CF4 table requires the documented
`z_hel=z_CMB` approximation. It is a gate for, not a substitute for, a proper
Wiener-filter/constrained-realization initial condition followed by PM or SWIFT
N-body evolution. The initial-mode file, held-out predictions, and summary are
in `results/`.

## Acceptance evidence

- Synthetic tests verify periodic wrapping, cumulative spherical membership,
  recovery of a known constant velocity, and recovery of a known radial MLE
  vector and joint monopole/dipole vector: `3 passed`.
- Actual snapshot analysis completed for all 128 observers.
- Catalogue-level Kaiser MLE completed for 38,004 usable CF4 groups.
- Nusser--Tully-style hard-bin fit completed for 51,523 individual objects in
  the six reported bins.
- Machine-readable samples, summary CSV, metadata, and plot are in `results/`.
