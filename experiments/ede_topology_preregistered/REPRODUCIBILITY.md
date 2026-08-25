# Reproducibility guide

All paths below are relative to `/data1/gushengda/cosweb`. The completed
experiment occupies about 25 GiB. Raw ICs, snapshots, and logs are retained
locally but deliberately excluded from the compact evidence hash; configurations,
code, field-level topology summaries, locked tests, tables, and figures are
included.

## Fixed software

- SWIFT Flamingo release: `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`
- monofonIC: `a48a4f2456ec7afd0cc3f3359fc009cf6dee1739` plus `LOCAL_PATCHES.md`
- AxiCLASS: `ae9609e1f96ddebbb6cc8a46de94512514c68781`
- GUDHI: 3.12.0

The complete captured environment is in `VERSIONS.md` and
`runs/version_capture/`.

## Verify the retained result

The locked aggregation scripts intentionally refuse to overwrite their output.
On the retained result tree, run the non-mutating tests first:

```bash
envs/cosmic-web-topology/bin/python -m pytest -q \
  experiments/ede_topology_preregistered/tests
```

Inspect these authoritative outputs:

```text
experiments/ede_topology_preregistered/runs/science/output_validation.json
experiments/ede_topology_preregistered/runs/reporting/topology_output_validation.json
experiments/ede_topology_preregistered/runs/primary/blinded_primary_result.json
experiments/ede_topology_preregistered/runs/primary/unblinded_primary_result.json
experiments/ede_topology_preregistered/runs/primary/blinded_robustness_result.json
experiments/ede_topology_preregistered/runs/secondary/blinded_mechanism_result.json
experiments/ede_topology_preregistered/runs/reporting/semantic_results.json
experiments/ede_topology_preregistered/runs/reporting/evidence_sha256.json
```

To verify file integrity independently, recompute SHA-256 for each path in
`evidence_sha256.json` and compare with its recorded digest. Do not regenerate
the manifest in place, because the final report is itself part of the retained
provenance chain.

## Fresh end-to-end reproduction

Use a separate copy of this experiment directory so immutable outputs cannot be
overwritten. The execution order is:

1. run `prepare_science_suite.py` and compare the frozen configuration hashes;
2. run `generate_all_science_ics.py`, then `validate_science_ics.py`;
3. run `run_science_suite.py`, then `validate_science_outputs.py`;
4. run `stage_blinded_snapshots.py`;
5. generate the primary B/C fields and run `primary_blinded_test.py` exactly once;
6. unblind with `unblind_primary.py` only after the primary JSON exists;
7. generate the five registered B/C robustness variants and run
   `systematics_blinded_test.py` exactly once;
8. generate z=1 A and z=0 A/B/C fields, then run
   `secondary_blinded_test.py` exactly once;
9. run `validate_all_topology_outputs.py`, the two export scripts, and finally
   `build_evidence_manifest.py`.

The exact variant arguments are encoded in `systematics_blinded_test.py` and
`secondary_blinded_test.py`. The blind mapping must be newly randomized for a
genuine fresh analysis; it must not be copied from the completed run.

## External extension

The held-out EDENS protocol is frozen in `PREREGISTRATION.md`. It was not run
because OpenCosmo access requires eligible credentials. Authorized future work
must apply that protocol unchanged and report it as a separate external
validation, not alter the local locked result.
