# FLAMINGO L1_m10 MPI evolution to z=0

- SWIFT commit: `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`
- Official L1_m10 physics and particle load
- Layout: 4 MPI ranks x 28 task threads, one rank per socket
- Outputs: z=5, 3, 2, 1, 0.5, 0
- Restart interval: 0.15 hour; per invocation budget: 0.9 hour
- Automatic resubmission disabled
- Full-resolution lightcone maps disabled; snapshots, FOF, and power spectra enabled
