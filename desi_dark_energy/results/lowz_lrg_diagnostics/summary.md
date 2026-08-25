# DES-Y5 low-redshift survey and covariance-mode diagnostic

This is a fixed-official-best-fit influence diagnostic. It does not refit cosmological parameters.

## Full-sample survey removal

Full DES-Y5 SN-only fixed-fit support: Delta chi2 = 10.688616.
Official minimum-file value: Delta chi2 = 10.639300; residual = 0.049316.

| Survey | N | z range | influence on Delta chi2 | Delta chi2 after removal |
|---|---:|---:|---:|---:|
| Foundation | 118 | 0.0251-0.0929 | 8.771060 | 1.917556 |
| CfA4p2 | 19 | 0.0252-0.0610 | 0.892955 | 9.795661 |
| CfA3K | 31 | 0.0251-0.0752 | 0.677045 | 10.011571 |
| CfA3S | 15 | 0.0251-0.0589 | 0.091882 | 10.596733 |
| CfA4p3 | 3 | 0.0333-0.0532 | -0.005490 | 10.694106 |
| CSP | 8 | 0.0286-0.0565 | -0.305839 | 10.994455 |

Positive influence means that removing the survey weakens the w0waCDM preference at the two fixed official best fits. Values are non-additive because the covariance and magnitude offset couple surveys.

## External-low-z covariance modes

Objects: 194; low-z-only Delta chi2 = 0.609428; mode sum = 0.609428.

| Rank | Mode | Delta chi2 | eigenvalue (mag2) | dominant survey | loading |
|---:|---:|---:|---:|---|---:|
| 1 | 22 | 0.373850 | 8.434955e-03 | Foundation | 0.941 |
| 2 | 26 | 0.312891 | 8.792517e-03 | Foundation | 0.637 |
| 3 | 85 | 0.258909 | 1.188116e-02 | Foundation | 0.882 |
| 4 | 58 | 0.184105 | 1.048640e-02 | Foundation | 0.766 |
| 5 | 130 | 0.166629 | 1.593940e-02 | CfA3K | 0.494 |
| 6 | 88 | 0.133751 | 1.206829e-02 | Foundation | 0.528 |
| 7 | 139 | 0.132468 | 1.719258e-02 | Foundation | 0.314 |
| 8 | 124 | 0.132174 | 1.543670e-02 | Foundation | 0.508 |
| 9 | 40 | 0.127883 | 9.619993e-03 | Foundation | 0.634 |
| 10 | 167 | 0.108707 | 2.307970e-02 | Foundation | 0.492 |

The mode decomposition is restricted to the external low-z covariance block and is not numerically equivalent to the full-sample survey-removal statistic.

## Provenance

- DES-Y5 distances and covariance: repositories/sn_data, pinned commit 61d96434cafc2770928322c38e5a750e686368ae.
- Cosmologies: official DESI DR2 DES-Y5 iminuit bestfit.minimum.txt files.
- Survey labels: DES-SN5YR public README; ID 5 is CSP.
