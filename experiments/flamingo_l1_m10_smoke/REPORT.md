# FLAMINGO L1_m10 fixed-step smoke report

Date: 2026-08-18 UTC  
Host: g53 (`ubuntu`)  
Result: **PASS with one documented command-line workaround**

## Reproducibility identity

- SWIFT repository: `/data1/gushengda/cosweb/repositories/SWIFT`
- Exact checked-out commit: `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`
- Upstream label required by the project: `Flamingo release`
- SWIFT runtime version: `2026.01`
- Compiler: GCC 16.1.0
- HDF5: 1.14.6
- Build environment: `/data1/gushengda/cosweb/envs/flamingo-build`
- Executable: `/data1/gushengda/cosweb/build/flamingo/swift`

The runtime banner says `Revision: unknown` because this is an out-of-tree
build. The repository commit above was independently verified with
`git rev-parse HEAD` immediately after the run.

## Scope and resource guardrails

This is the official `examples/FLAMINGO/L1_m10` configuration and official
inputs, referenced by symbolic links. The official YAML and inputs were not
modified. It is a bounded software-path smoke test, not a reproduction of a
published FLAMINGO production volume and not yet a scientific validation run.

- Host inventory before launch: 224 logical CPUs, 503 GiB RAM (484 GiB
  available), about 11 TiB free project storage.
- Test allocation: 8 OpenMP threads, one process.
- Virtual-memory limit: 64 GiB (`ulimit -v 67108864`).
- Wall-time limit: 15 minutes (`timeout 15m`).
- Snapshot/restart payload output disabled with `--no-io`.
- IC counts: 729,000 gas, 729,000 dark matter, and 373,248 neutrino particles;
  1,831,248 gravity particles in total.

## Full-configuration dry run

Command (run from the official `L1_m10` directory):

```sh
export OMP_NUM_THREADS=8
ulimit -v 67108864
timeout 15m /usr/bin/time -v \
  /data1/gushengda/cosweb/build/flamingo/swift \
  --flamingo --cosmology --power --lightcone \
  --dry-run --no-io -t 8 flamingo.yml
```

Result: exit status 0, 21.58 seconds wall time, peak RSS 3,400,088 KiB
(3.24 GiB). SWIFT read all official inputs and ended with `End of dry-run`.

## Fixed-step smoke runs

### Attempt 1: unchanged official restart-on-exit semantics

Working directory: `run/`

```sh
export OMP_NUM_THREADS=8
ulimit -v 67108864
timeout 15m /usr/bin/time -v \
  /data1/gushengda/cosweb/build/flamingo/swift \
  --flamingo --cosmology --power --lightcone --no-io \
  --steps=1 -t 8 -v 1 flamingo.yml
```

The initialization and real integration work completed through reported step
1. The run then entered the forced restart-on-exit path and failed while
drifting back from scale factor `0.031883326` to `0.03167594015473`:

```text
lightcone_prepare_for_step(): Lightcone has rmin > rmax
```

Exit status was 1, wall time 48.00 seconds, and peak RSS 4,220,520 KiB
(4.03 GiB). This failure occurs during forced restart cleanup, not while
loading inputs or executing the hydrodynamics/gravity tasks. `--no-io` stops
the restart file write but does not bypass the preceding drift/flush path.

### Attempt 2: bounded diagnostic workaround

Working directory: `run_onexit0/`

```sh
export OMP_NUM_THREADS=8
ulimit -v 67108864
timeout 15m /usr/bin/time -v \
  /data1/gushengda/cosweb/build/flamingo/swift \
  --flamingo --cosmology --power --lightcone --no-io \
  --steps=1 -t 8 -v 1 -P Restarts:onexit:0 flamingo.yml
```

This changes no file; SWIFT reports the command-line override from `1` to `0`.
Result:

- Exit status: 0 (`main: done. Bye.`)
- Wall time: 47.58 seconds
- CPU utilization: 469%
- Peak RSS: 4,227,052 KiB (4.03 GiB)
- Swap: 0
- Final reported scale factor: `0.031883326`
- Final reported redshift: `30.5697023`
- Gas updates: 729,000
- Gravity updates: 1,831,248
- No snapshots or restart payloads were written.

SWIFT reports initialization as step 0 and reaches reported step 2 around the
fixed-step stopping boundary; therefore `--steps=1` should be treated as a
bounded smoke-control option, not interpreted as exactly one printed row.

## Assessment

The build-dependency blocker is cleared. The pinned executable can load and
execute the official smallest FLAMINGO example on g53 with substantial memory
headroom. The smoke run validates the software/configuration/input path and a
short numerical advance. It does **not** yet validate scientific observables,
long-run stability, snapshot contents, restart correctness, or convergence.

The next scientifically useful stage should use a separately documented,
resource-scaled official configuration with intentional snapshot output and
validation criteria. A normal evolution should not blindly reuse
`Restarts:onexit:0`; the override is specifically for this fixed-step,
no-payload smoke test. Do not invoke the official `run.sh` for that stage.
