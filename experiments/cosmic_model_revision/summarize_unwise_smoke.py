#!/usr/bin/env python3
"""Record the stale README smoke value and corrected-code baseline."""

from __future__ import annotations

import json
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parent
RESULTS = EXPERIMENT / "results"


def read_point(name: str) -> dict[str, float]:
    lines = [
        line
        for line in (RESULTS / name).read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    values = [float(value) for value in lines[-1].split()]
    return {
        "log_posterior": -values[1],
        "Omega_m": values[2],
        "sigma8": values[3],
        "S8": values[4],
        "chi2_3x2pt": values[-1],
    }


def main() -> None:
    legacy = read_point("unwise_official_point_20240610.1.txt")
    current = read_point("unwise_official_point.1.txt")
    documented = -62.1652
    payload = {
        "data": {
            "version": "1.0",
            "bytes": 1506924510,
            "sha256": "1b2d1563c5eb548ca6488ed8d60c5260d9e110b743a2e3a84620cfe46fbb6570",
        },
        "environment": {
            "python": "3.11.16",
            "numpy": "1.26.4",
            "scipy": "1.13.1",
            "astropy": "6.1.0",
            "healpy": "1.17.1",
            "CAMB": "1.5.4",
            "Cobaya_commit": "c8c9b49c913ba3569ecb87c9650e48215d0e2d22",
        },
        "legacy_code": {
            "commit": "a5ee1496aa8a0145e235db64ebfc19f856c7fcf1",
            "date": "2024-06-10",
            "README_expected_log_posterior": documented,
            **legacy,
            "absolute_difference_from_README": abs(
                legacy["log_posterior"] - documented
            ),
        },
        "current_code": {
            "commit": "6302c30d9e70f8e4ff2d4a84a9977b4471705179",
            **current,
            "also_observed_with_CAMB_1_5_5": -62.5462,
        },
        "diagnosis": {
            "first_relevant_fix_after_README": {
                "commit": "8ed5bff22a5b51c6750427f28e20c45e4ae0197f",
                "message": "fix to clustering redshift cosmo correction",
                "date": "2024-06-11",
            },
            "current_minus_legacy_log_posterior": current["log_posterior"]
            - legacy["log_posterior"],
            "README_value_is_stale_for_current_code": True,
            "smoke_gate_passed": abs(legacy["log_posterior"] - documented) < 0.02,
            "current_reference_log_posterior": current["log_posterior"],
        },
    }
    output = RESULTS / "unwise_smoke_comparison.json"
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
