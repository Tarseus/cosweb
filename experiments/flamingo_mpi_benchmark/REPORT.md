# FLAMINGO local MPI scaling benchmark

Date: 2026-08-18 UTC  
SWIFT commit: `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`

All cases use the official L1_m10 configuration, the same ICs, `--steps=1`,
`--no-io`, and `Restarts:onexit:0`.

| Layout | Physical cores | Task launch at final measured step | Total wall time | Result |
|---|---:|---:|---:|---|
| 1 rank x 8 threads | 8 | 6.42 s | 47.58 s | PASS |
| 4 ranks x 14 threads | 56 | 1.19 s | 30.97 s | PASS |
| 4 ranks x 28 threads | 112 | 0.724 s | 29.00 s | PASS |

The total wall time includes roughly 23--24 seconds of input and table setup,
which does not scale like the integration kernel. For long evolution, 4 ranks
x 28 physical cores is the selected layout: one rank per socket, bound to all
28 physical cores on that socket. It speeds the measured task kernel by about
8.8x relative to the 8-thread case. Hyperthreads are not selected because the
particle load per rank is already small and initialization/communication now
dominate the one-step benchmark.

MPI requires the host network namespace for PMIx local listener sockets. Shared
memory transport is forced with `--mca pml ob1 --mca btl self,vader`; no external
network transport is used.
