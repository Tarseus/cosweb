# FLAMINGO L1_m10 evolution to z=5

Date: 2026-08-18 UTC  
Host: g53  
Result: **PASS**

## Reproducibility identity

- SWIFT exact commit: `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`
  (`Flamingo release`)
- Official base configuration:
  `repositories/SWIFT/examples/FLAMINGO/L1_m10/flamingo.yml`
- Box: 100 Mpc per side, periodic
- Initial particles: 729,000 gas, 729,000 CDM, 373,248 neutrino
- Evolution: `z=31` to `z=5`
- Scientific outputs: `z=20`, `z=10`, and `z=5`

The official FLAMINGO particle physics, gravity, cooling, star formation,
feedback, black holes, neutrinos, FOF, snapshot selection, and power-spectrum
settings were retained. Full-resolution lightcone map generation was omitted
from the runtime flags because its `nside=16384` low-redshift output programme
has not been storage-qualified on g53.

## Command

```sh
export OMP_NUM_THREADS=28
ulimit -v 67108864
timeout 30m /usr/bin/time -v \
  /data1/gushengda/cosweb/build/flamingo/swift \
  --flamingo --cosmology --power -t 28 -v 1 \
  -P Cosmology:a_end:0.1666666666666667 \
  -P Snapshots:output_list:../output_list_long.txt \
  -P PowerSpectrum:output_list:../output_list_ps_long.txt \
  -P Restarts:onexit:0 \
  -P Restarts:delta_hours:0.1 \
  -P Restarts:max_run_time:0.4 \
  -P Restarts:resubmit_on_exit:0 \
  flamingo.yml
```

## Measured resource use

- Exit status: 0 (`main: done. Bye.`)
- Wall time: 19 min 35.93 s
- User/system CPU: 23,756.14/1,799.51 s
- Mean CPU use: 2173% (about 21.7 cores of 28 requested)
- Peak RSS: 4,793,840 KiB (4.57 GiB)
- Swap: 0
- Final reported step: 601
- Output footprint including two retained restart generations: 2.2 GiB
- Each restart generation: about 974 MiB
- Selected-field snapshots: 67--70 MiB each

This establishes that the reduced official L1_m10 configuration fits g53 with
large memory headroom. At this scale the limiting factors are CPU efficiency,
checkpoint size, and optional output volume rather than RAM.

## Products

| Redshift | Snapshot | FOF groups | Gas | Stars | BH |
|---:|---|---:|---:|---:|---:|
| 20 | `run/flamingo_0000.hdf5` | 0 | 729,000 | 0 | 0 |
| 10 | `run/flamingo_0001.hdf5` | 0 | 729,000 | 0 | 0 |
| 5 | `run/flamingo_0002.hdf5` | 10 | 728,987 | 8 | 5 |

All saved gas/CDM/neutrino coordinates, velocities, and masses are finite at
all three epochs. The z=5 FOF catalogue contains 10 groups. The largest group
has 70 linked CDM particles, 130 particles after attachments, and mass
`368.04` internal mass units, approximately `3.68e12 Msun`.

## Physical evolution

### Matter clustering

The shot-noise-subtracted matter spectrum grows as expected on large scales:

| Redshift | P(k=0.08018 Mpc^-1) [Mpc^3] | P(k=0.19693 Mpc^-1) [Mpc^3] |
|---:|---:|---:|
| 20 | 55.71 | 10.28 |
| 10 | 203.90 | 39.67 |
| 5 | 679.89 | 134.20 |

The large-scale amplitude at `k=0.08018 Mpc^-1` increases by a factor of 12.2
from z=20 to z=5. The density-slab diagnostic shows the corresponding
transition from weak perturbations to a connected filamentary network.

### Gas and galaxy formation

| Redshift | Median gas T [K] | Maximum gas T [K] | Maximum density [internal] | Star-forming gas particles |
|---:|---:|---:|---:|---:|
| 20 | 264.5 | 534 | 1.70 | 0 |
| 10 | 148.8 | 1.28e6 | 20.72 | 0 |
| 5 | 9,248 | 9.31e6 | 317,952 | 75 |

The temperature rise by z=5 includes the configured hydrogen reionization at
z=7.5 as well as shock-heated dense gas. By z=5 the run has formed eight star
particles and seeded five black holes. These counts are small because this is
the official reduced-resolution example, but they demonstrate that the full
subgrid path is active.

## Assessment

This run reproduces a scientifically interpretable reduced FLAMINGO evolution:
initial perturbations grow into a visible cosmic web, the matter power spectrum
increases coherently, bound FOF structures appear, dense gas begins forming
stars, and the black-hole seeding path activates.

The proven server configuration is one SWIFT process with 28 task threads and
the official reduced L1_m10 particle load. Before increasing particle count,
the useful optimization experiment is MPI/NUMA scaling; before evolving to
z=0, the useful scientific experiment is to continue this same resolution with
sparse snapshots and restricted lightcone products.
