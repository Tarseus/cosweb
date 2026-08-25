# DESI DR2 DES-Y5 leave-out posterior reweighting

These are likelihood-ratio importance-reweighted official MCMC samples, not independent MCMC runs.

| Variant | w0 median (16%,84%) | wa median (16%,84%) | ESS | ESS fraction | max weight | Gaussian LCDM distance |
|---|---:|---:|---:|---:|---:|---:|
| baseline | -0.7534 (-0.8092,-0.6950) | -0.8529 (-1.0825,-0.6428) | 37164 | 0.608 | 0.0001 | 4.325 |
| no_foundation | -0.7746 (-0.8453,-0.7003) | -0.7930 (-1.0498,-0.5549) | 15343 | 0.251 | 0.0041 | 3.195 |
| no_lrg_z0p706 | -0.7786 (-0.8475,-0.7166) | -0.7734 (-1.0185,-0.5046) | 864 | 0.014 | 0.0303 | 3.479 |
| no_foundation_no_lrg | -0.8147 (-0.8937,-0.7355) | -0.6868 (-0.9496,-0.3861) | 698 | 0.011 | 0.0275 | 2.522 |

## Method limits

- Foundation removal uses the full DES-Y5 covariance principal submatrix and re-marginalizes the common magnitude offset.
- The smooth SN distance-redshift relation is represented by a 48-node cubic spline; likelihood determinants omitted from ratios are cosmology-independent constants.
- LRG removal divides out the official two-dimensional z_eff=0.706 Gaussian BAO likelihood.
- Low ESS or a large maximum normalized weight indicates inadequate overlap with the target posterior and invalidates strong conclusions from that variant.

## Provenance

- Parent samples: official DESI DR2 DES-Y5 Cobaya chains.
- SN data: sn_data commit 61d96434cafc2770928322c38e5a750e686368ae.
- BAO data: bao_data commit bb0c1c9009dc76d1391300e169e8df38fd1096db.
