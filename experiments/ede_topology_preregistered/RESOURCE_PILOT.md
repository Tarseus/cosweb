# Frozen design decision from the resource pilot

Decision time: 2026-08-24T10:30:09Z, before any science-resolution model
contrast was generated or inspected.

The allowed pilot was the LCDM seed 26082401 member of the frozen target suite:
300 physical Mpc, 128^3 particles, 2LPT at z=99, evolved to z=0 with snapshots
at z=1, 0.5, and 0 using 28 SWIFT threads.

Measured resources:

- wall time: 36 minutes 46.87 seconds;
- mean CPU utilization: 2711% (27.11 cores);
- maximum resident memory: 670,908 KiB;
- run-directory storage including IC, three snapshots, logs, and restart:
  555,316,198 bytes;
- all three snapshots contain 2,097,152 particles at their requested redshift;
- process exit status: 0.

Four-way concurrency projects the complete 48-run suite to roughly 7.36 hours
of wall time and 26.65 GB of storage.  Both are far below the preregistered
limits of 36 hours and 1 TiB.  The decision is therefore to retain the full
128^3, 300 Mpc, 16-seed target design.  The 96^3/12-seed fallback is not used.
