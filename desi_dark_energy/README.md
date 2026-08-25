# DESI DR2 dynamic dark-energy reproduction

This experiment reproduces the public chain-level evidence for dynamic dark
energy in DESI DR2 Results II. It compares flat LambdaCDM with the two-parameter
`w0waCDM` extension for DESI DR2 BAO + CMB, and then adds each of Pantheon+,
Union3, and DES-Y5 supernovae.

The experiment deliberately uses the official DESI posterior chains and
posterior-maximization products. It does not rerun the Planck, ACT, BAO, or SN
likelihoods, and therefore is a chain-level reproduction rather than a full
likelihood reproduction.

## Primary sources

- DESI Collaboration, "DESI DR2 Results II: Measurements of Baryon Acoustic
  Oscillations and Cosmological Constraints", arXiv:2503.14738.
- Official products:
  https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/
- Product documentation:
  https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/README.html

## Scope

The four combinations are:

1. DESI DR2 BAO + CMB.
2. DESI DR2 BAO + CMB + Pantheon+.
3. DESI DR2 BAO + CMB + Union3.
4. DESI DR2 BAO + CMB + DES-Y5 SN.

Here `CMB` is the DESI baseline combination of Planck PR3 low-ell TT/EE,
Planck PR4 NPIPE CamSpec high-ell TTTEEE, and Planck PR4 + ACT DR6 lensing.

## Resource estimate

- Download: about 321 MiB of MCMC chains plus small metadata and best-fit files.
- Analysis memory: less than 2 GiB.
- Analysis CPU: one core, normally a few minutes.
- Output: one contour figure, CSV summary, and Markdown summary.

The g53 host has 112 physical cores, 503 GiB RAM, and about 11 TiB free, so this
experiment is far below its resource limits.

## Run

From this directory, with the g53 reverse proxy available:

```bash
python3 scripts/download_official.py \
  --proxy http://127.0.0.1:17898

python3 scripts/analyze_chains.py
```

Outputs are written to `results/`. Downloaded official products and a download
receipt are written to `data/official/`.

## Interpretation boundary

The reported significance is derived from the best-fit improvement with two
additional parameters and Wilks' theorem. It is a diagnostic reproduction of
the published preference, not evidence that `w0waCDM` is the physical theory.
The dependence on the SN sample is itself a central result of this experiment.

## Redshift-resolved diagnostics

The follow-up diagnostic uses pinned Cobaya data repositories to locate the
redshift ranges that drive the preference:

```bash
python3 scripts/redshift_diagnostics.py
```

For BAO, each redshift block is removed from the official posterior by
importance reweighting. For SN, each broad redshift interval is removed from
the full covariance matrix and the absolute-magnitude direction is
re-marginalized. SN bin influences are fixed-best-fit diagnostics and are not
additive because the systematic covariance couples redshift intervals.

## 2026 Lyman-alpha full-shape update

DESI DR2 Results IV (arXiv:2607.27410v3) added a one-percent
Alcock-Paczynski constraint from the full shape of the Lyman-alpha forest.
The following bounded importance update removes the 2025 Lyman-alpha
BAO-only likelihood from each official chain and adds the new joint
BAO+full-shape distance likelihood:

```bash
python3 scripts/update_lya_fullshape_2026.py
```

Outputs are written to `results/lya_fullshape_2026/`. This isolates the effect
of the new high-redshift measurement while holding the 2025 CMB and supernova
likelihoods fixed; it is not a replacement for the new official 2026 chains.

The companion diagnostic also replaces the original DES-Y5 likelihood with
the public DES-Dovekie Hubble diagram and inverse covariance, both separately
and together with the Lyman-alpha update:

```bash
python3 scripts/update_dovekie_2026.py
```

Its outputs are written to `results/dovekie_2026/`. The combined importance
update closely reproduces the 2026 paper's DESI+CMB+DES-Dovekie location in
the `w0`-`wa` plane while still holding the older CMB likelihood fixed.
