# FLAMINGO L1_m10 smoke experiment

This experiment uses the official `examples/FLAMINGO/L1_m10/flamingo.yml`
configuration and inputs through symbolic links. The official files are not
modified.

- `run/`: first one-step attempt with the official restart-on-exit setting.
- `run_onexit0/`: diagnostic repeat overriding only `Restarts:onexit:0` on the
  command line, to avoid the known interaction between a fixed step limit and
  lightcone preparation during the forced restart path.

The complete commands and results are recorded in `REPORT.md`.
