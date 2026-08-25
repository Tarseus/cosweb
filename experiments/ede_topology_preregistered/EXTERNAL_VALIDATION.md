# Held-out EDENS validation

The EDENS paper releases z = 0, 0.1, 0.5, and 1 snapshots through the Argonne
cosmology portal, but downloading full snapshots requires authentication with a
Globus identity.  Its OpenCosmo compute portal is currently restricted to
NERSC, ALCF, or DOE-laboratory account holders.  These access conditions are
stated in Section 4 of the primary paper:
<https://arxiv.org/html/2608.17212#S4>.

No EDENS file has been inspected while the local statistic is being developed
or tested.  If the blinded local primary threshold passes, obtaining authorized
Globus access is a mandatory dependency before any discovery wording.  If the
primary threshold fails, EDENS validation is scientifically useful but is not
allowed to reverse the registered null conclusion.

The frozen EDENS analysis specification remains the one in
`PREREGISTRATION.md`: z=1 fixed-number-density M200c halo fields, 256^3 global
grid, 10 Mpc smoothing, and 4^3 matched subvolume blocks.

## Access audit, 2026-08-24 UTC

The local primary and all internal robustness checks passed, so the external
gate was audited. The public OpenCosmo landing page offers only `Sign in` and
`Request an account`; the account form requires a valid NERSC or ALCF account,
or a `.gov` email address. The public dataset documentation currently lists
Frontier-E, SCIDAC, Last Journey, Diffsky, Discovery LCDM, and Discovery w0wa,
but no anonymous EDENS snapshot or halo-catalog download. Web and repository
searches found no separate public EDENS file endpoint.

Status: **NOT RUN — access controlled**. This is an external-data dependency,
not a failed scientific test. Because the shifted-LCDM mechanism control does
not detect an EDE-specific R1 contribution, the final local claim is a
model-pair difference and an EDE-specific null rather than a discovery claim.
If eligible credentials are later supplied, the held-out EDENS protocol above
must be run unchanged and reported as an independent extension.
