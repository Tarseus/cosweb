# FLAMINGO periodic topology analysis

This experiment measures the three-dimensional topology of the completed
FLAMINGO L1_m10 CDM snapshots at `z=5, 3, 2, 1, 0.5, 0`.

It uses periodic cloud-in-cell density assignment, fixed-comoving Gaussian
smoothing (`sigma=2.5 cMpc` in the primary analysis), and GUDHI's periodic
cubical complex. The analysis computes exact
Betti curves and persistence intervals on the three-torus represented by the
simulation box.

Run from the project root:

```bash
MPLCONFIGDIR=/data1/gushengda/cosweb/experiments/flamingo_topology/.mpl-cache \
  envs/cosmic-web-topology/bin/python \
  experiments/flamingo_topology/analyze_topology.py
```

Pinned analysis dependency: GUDHI `3.12.0`, installed in
`envs/cosmic-web-topology`. NumPy, SciPy, h5py, and Matplotlib are inherited
from the existing project Python environment.

The scientific result and interpretation boundary are recorded in
[`REPORT.md`](REPORT.md). Machine-readable outputs and figures are under
`results/`.
