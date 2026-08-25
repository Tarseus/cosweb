# DESI DR2 redshift-resolved diagnostics

## BAO chain calibration

| Dataset | mean computed-official chi2 | residual RMS |
|---|---:|---:|
| cmb | 0.0002 | 0.0001 |
| pantheonplus | 0.0001 | 0.0001 |
| union3 | 0.0002 | 0.0001 |
| desy5 | 0.0001 | 0.0001 |

## BAO fixed-best-fit support by redshift bin

Positive Delta chi2 supports w0waCDM over LambdaCDM at the two full-data best fits.

| Dataset | Bin | z | Delta chi2 |
|---|---|---:|---:|
| cmb | BGS | 0.295 | -0.208 |
| cmb | LRG z0 | 0.510 | 0.931 |
| cmb | LRG z1 | 0.706 | 4.946 |
| cmb | LRG+ELG | 0.934 | 0.760 |
| cmb | ELG | 1.321 | 0.413 |
| cmb | QSO | 1.484 | -0.115 |
| cmb | Lyman-alpha | 2.330 | -1.372 |
| pantheonplus | BGS | 0.295 | -0.050 |
| pantheonplus | LRG z0 | 0.510 | -0.506 |
| pantheonplus | LRG z1 | 0.706 | 2.804 |
| pantheonplus | LRG+ELG | 0.934 | 1.500 |
| pantheonplus | ELG | 1.321 | 0.379 |
| pantheonplus | QSO | 1.484 | -0.067 |
| pantheonplus | Lyman-alpha | 2.330 | -0.439 |
| union3 | BGS | 0.295 | 0.085 |
| union3 | LRG z0 | 0.510 | 0.091 |
| union3 | LRG z1 | 0.706 | 4.258 |
| union3 | LRG+ELG | 0.934 | 1.566 |
| union3 | ELG | 1.321 | 0.479 |
| union3 | QSO | 1.484 | -0.116 |
| union3 | Lyman-alpha | 2.330 | -0.803 |
| desy5 | BGS | 0.295 | 0.139 |
| desy5 | LRG z0 | 0.510 | -0.270 |
| desy5 | LRG z1 | 0.706 | 4.245 |
| desy5 | LRG+ELG | 0.934 | 2.029 |
| desy5 | ELG | 1.321 | 0.536 |
| desy5 | QSO | 1.484 | -0.127 |
| desy5 | Lyman-alpha | 2.330 | -0.652 |

## Supernova likelihood calibration

| Dataset | N | computed/official LambdaCDM chi2 | computed/official w0wa chi2 |
|---|---:|---:|---:|
| pantheonplus | 1590 | 1405.274/1405.274 | 1403.141/1403.141 |
| union3 | 22 | 27.952/27.952 | 21.566/21.566 |
| desy5 | 1829 | 1648.158/1648.158 | 1637.519/1637.519 |

## Supernova redshift-bin influence

The influence is the full fixed-best-fit Delta chi2 minus the Delta chi2 after deleting the interval and re-marginalizing absolute magnitude. Cross-bin covariance means the rows are not additive.

| Dataset | Removed z | N removed | Full Delta chi2 | Influence |
|---|---:|---:|---:|---:|
| pantheonplus | 0.01-0.1 | 630 | 2.132 | 1.844 |
| pantheonplus | 0.1-0.3 | 466 | 2.132 | 1.305 |
| pantheonplus | 0.3-0.6 | 365 | 2.132 | -1.667 |
| pantheonplus | 0.6-1 | 104 | 2.132 | 0.217 |
| pantheonplus | 1-3 | 25 | 2.132 | -0.479 |
| union3 | 0.01-0.1 | 1 | 6.386 | -0.257 |
| union3 | 0.1-0.3 | 4 | 6.386 | 5.663 |
| union3 | 0.3-0.6 | 6 | 6.386 | -2.359 |
| union3 | 0.6-1 | 7 | 6.386 | 0.408 |
| union3 | 1-3 | 4 | 6.386 | -0.253 |
| desy5 | 0.01-0.1 | 197 | 10.639 | 13.358 |
| desy5 | 0.1-0.3 | 206 | 10.639 | 3.524 |
| desy5 | 0.3-0.6 | 872 | 10.639 | 5.099 |
| desy5 | 0.6-1 | 534 | 10.639 | -8.423 |
| desy5 | 1-3 | 20 | 10.639 | -0.317 |

BAO leave-one-out posterior medians and effective sample sizes are in `bao_leave_one_out.csv`.
