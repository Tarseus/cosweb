# FLAMINGO L1_m10 z=30 short evolution

- SWIFT commit: `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`
- Base configuration: official `examples/FLAMINGO/L1_m10/flamingo.yml`
- Evolution interval: `a=0.03125` (`z=31`) to `a=1/31`
  (`z=30`)
- Physics and resolution: unchanged official L1_m10 values
- Requested products at z=30: selected-field snapshot, power spectra, and FOF
- Runtime allocation: one process, 28 task threads, 64 GiB virtual-memory cap,
  30-minute wall-time cap
- Restart-on-exit and automatic resubmission are disabled for this bounded run
- The official `run.sh` is not used

The run command and measured results will be added to `REPORT.md`.
