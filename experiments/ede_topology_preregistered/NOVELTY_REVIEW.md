# Novelty review (frozen before science contrasts)

Search date: 2026-08-24 UTC.

## Primary target and nearest prior work

- Hodgson et al. (2026), [EDENS: effects of early dark energy on large-scale
  structure](https://arxiv.org/abs/2608.17212), provides the target same-phase
  LCDM/EDE gravity-only pair.  Its registered analyses are halo abundance and
  concentration, matter power, and HOD galaxy two-point clustering; it does not
  report persistent homology or an equivalent power-spectrum-conditioned
  cosmic-web topology statistic.
- Pranav et al. (2016), [persistent homology of the cosmic
  web](https://arxiv.org/abs/1608.04519), establishes the filtration/topology
  framework used here.
- Wilding et al. (2020/2021), [hierarchical persistent topology in LCDM
  simulations](https://arxiv.org/abs/2011.12851), is the closest LCDM cosmic-web
  methodology precedent.
- Calles et al. (2024), [persistent-homology cosmological parameter
  inference](https://arxiv.org/abs/2412.15405), demonstrates parameter
  sensitivity but does not test the EDENS axion-EDE pair with matched phases
  and exact power-modulus conditioning.
- Prat et al. (2025), [DES Y3 persistent-homology constraints on
  wCDM](https://arxiv.org/abs/2506.13439), applies spherical persistent
  homology to weak-lensing convergence maps.  It is an important observational
  precedent, but does not study three-dimensional axion-EDE cosmic-web
  connectivity or condition on the realized Fourier modulus.
- A 2026 [massive-neutrino persistent-homology
  study](https://arxiv.org/abs/2604.16853) is an important adjacent nonstandard
  cosmology result, but it concerns neutrino mass rather than axion EDE.

## Frozen novelty claim

The defensible novelty is narrow: a preregistered, matched-phase test of whether
the EDENS best-fit axion-EDE model changes H1 cosmic-web connectivity after
removing both monotone one-point information (rank filtration) and the measured
two-point spectrum (exact Fourier-modulus surrogates).  The project does not
claim that persistent homology, EDE simulations, or topology-based cosmological
inference are themselves new.

No directly duplicative primary-source paper was found in the search above.
That statement is a dated search result, not proof that no such work exists;
the search must be repeated immediately before submission.

The final direct-collision search used combinations of `early dark energy`,
`axion`, `persistent homology`, `Betti`, and `cosmic web` across arXiv and ADS.
It recovered EDE large-scale-structure constraints and the topology precedents
listed here, but no work combining the frozen model contrast and statistic.

## Reproduction boundary

EDENS uses one same-phase pair of 1200 Mpc, 2048^3-particle HACC runs, starts
at z=200 with the Zel'dovich approximation, and injects EDE through
CLASS-derived initial matter power before ordinary late-time gravity-only
evolution (paper Sec. 2.1).  The local ensemble is not presented as a bitwise
EDENS reproduction: it uses the pinned public SWIFT path, 2LPT at z=99, and
many smaller independent boxes to estimate paired sampling uncertainty.  The
released EDENS pair is therefore a deliberately different, held-out external
validation rather than another member of the local ensemble.
