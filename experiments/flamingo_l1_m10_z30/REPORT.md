# FLAMINGO L1_m10 z=30 reproduction report

Date: 2026-08-18 UTC  
Host: g53  
Result: **PASS**

## Identity and configuration

- SWIFT commit: `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`
  (`Flamingo release`)
- Base file: official `examples/FLAMINGO/L1_m10/flamingo.yml`
- Box: 100 Mpc per side, periodic
- Initial and final expansion factors: `0.03125` and
  `0.03225806451612903` (`z=31` to `z=30`)
- Particles: 729,000 gas, 729,000 CDM, 373,248 neutrino
- Physics: official FLAMINGO hydrodynamics, gravity, cooling, star formation,
  feedback, black holes, FOF, neutrinos, power spectra, and lightcone setup
- Only runtime/output controls were overridden. The official YAML was not
  edited.

The successful command was:

```sh
export OMP_NUM_THREADS=28
ulimit -v 67108864
timeout 30m /usr/bin/time -v \
  /data1/gushengda/cosweb/build/flamingo/swift \
  --flamingo --cosmology --power --lightcone -t 28 -v 1 \
  -P Cosmology:a_end:0.03225806451612903 \
  -P Snapshots:output_list:../output_list_short.txt \
  -P PowerSpectrum:output_list:../output_list_ps_short.txt \
  -P Restarts:onexit:0 \
  -P Restarts:resubmit_on_exit:0 \
  flamingo.yml
```

The two output lists contain `z=30` plus `z=29`, because SWIFT requires at
least two entries. The latter is beyond this run's end and was not emitted.

## Resource measurements

- Wall time: 81.41 s
- User/system CPU time: 1211.99/50.19 s
- Mean CPU use: 1550% (about 15.5 cores despite 28 requested threads)
- Peak RSS: 4,570,108 KiB (4.36 GiB)
- Swap: 0
- Integration: four reported main steps to the target, about 3.0 s per step
  after initialization
- All 14 official power-spectrum combinations with six foldings: 32.20 s
- Snapshot write: 6.16 s
- Total output footprint: 64 MiB

The build lacks NUMA support, so SWIFT's `--pin` option exits before reading
the ICs. The proven local configuration is therefore one process with 28
un-pinned task threads. Multi-rank scaling has not yet been validated because
the local MPI runtime reports restricted network-interface discovery.

## Output and validation

- Selected-field snapshot: `run/flamingo_0000.hdf5` (65,588,862 bytes)
- FOF catalogue: `run/fof_output_0000.hdf5` (82,213 bytes)
- Stitched spectra: 14 text files under `run/power_spectra/`
- Per-fold spectra: 84 text files under `run/power_spectra/foldings/`
- Diagnostic figure: `diagnostics_z30.png`

The snapshot header reports `Redshift=30`, scale factor `1/31`, the 100 Mpc
box, and the exact expected particle counts. All saved coordinates, velocities,
masses, gas densities, gas temperatures, and smoothing lengths are finite.
The statistics file keeps total mass fixed at `3.920667e6` internal mass units.

At z=30:

- Gas temperature: median 269.5 K; range 261.5--284.5 K
- Gas density: median 0.640625 internal units; range 0.443848--1.119141
- Star-formation rate: zero for every gas particle
- FOF groups with at least 32 linked particles: zero
- Matter power at `k=0.08018 Mpc^-1`: `P(k)=25.186 Mpc^3`
- Corresponding dimensionless power: `Delta^2(k)=6.58e-4`

Shot-noise subtraction makes the high-k matter spectrum negative over part of
the resolved range, so those bins must not be interpreted as physical negative
power. The density projection still visibly retains the perturbed initial
particle lattice: at z=30 the cosmic web has not had enough time to become a
strong nonlinear filament network.

## What g53 can support

The official reduced L1_m10 example is comfortably supported: this full-physics
run used less than 1% of available RAM and only 64 MiB of output. For this
particle count, compute time and output products are the constraints, not RAM.

A practical next production configuration on the current build is:

- Keep the official L1_m10 100 Mpc box and resolution.
- Use 28 task threads per single-process run until MPI/NUMA scaling is tested.
- Evolve next to z=5 with sparse checkpoints/snapshots (for example z=20, 10,
  and 5), rather than all official output epochs.
- Retain FOF and matter/CDM/gas spectra at validation epochs.
- Do not enable the full low-redshift `nside=16384` lightcone map programme on
  the first long run; its map volume, not particle evolution, can dominate
  storage.
- Use periodic restart files for runs longer than a few minutes and do not use
  the official resubmission script.

Memory alone suggests much larger particle counts could fit, but no larger
configuration is labelled supported until its IC memory, MPI scaling, task
graph, and output cost are measured. The next evidence-producing step is a
restartable z=5 run at the proven L1_m10 resolution.
