# FLAMINGO L1_m10 evolution to z=5

- Exact SWIFT commit: `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`
- Official base configuration: `examples/FLAMINGO/L1_m10/flamingo.yml`
- Evolution: z=31 to z=5, with products at z=20, z=10, and z=5
- Allocation: one process, 28 task threads, 64 GiB virtual-memory limit
- Checkpoint interval: 0.1 hour; graceful runtime budget: 0.4 hour
- External wall-time guard: 30 minutes
- Automatic resubmission disabled
- Full-resolution lightcone maps disabled for this stage; particle evolution,
  FOF, snapshots, and official power-spectrum combinations remain enabled
