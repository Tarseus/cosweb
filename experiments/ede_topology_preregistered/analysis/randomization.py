"""Frozen randomization utilities with no access to cosmology identities."""

from __future__ import annotations

import hashlib

import numpy as np


def surrogate_seed(
    simulation_seed: int,
    redshift: float,
    sigma_mpc: float,
    grid: int,
    index: int,
) -> int:
    """Derive one common-across-label surrogate seed from the frozen rule."""
    if not 0 <= index < 16:
        raise ValueError("surrogate index must be in [0, 15]")
    payload = "|".join(
        (
            "ede-topology-v1",
            str(int(simulation_seed)),
            format(float(redshift), "g"),
            format(float(sigma_mpc), "g"),
            str(int(grid)),
            str(int(index)),
        )
    )
    return int.from_bytes(hashlib.sha256(payload.encode("utf-8")).digest()[:8], "big") % 2**63


def exact_studentized_sign_flip(differences: np.ndarray) -> dict:
    """Exact two-sided paired sign-flip test of a studentized mean."""
    differences = np.asarray(differences, dtype=np.float64)
    if differences.ndim != 1 or differences.size < 2:
        raise ValueError("differences must be a one-dimensional paired sample")
    if not np.isfinite(differences).all():
        raise ValueError("differences contain non-finite values")

    def studentized(values: np.ndarray, axis: int = -1) -> np.ndarray:
        mean = np.mean(values, axis=axis)
        standard_error = np.std(values, axis=axis, ddof=1) / np.sqrt(values.shape[axis])
        return np.divide(
            np.abs(mean),
            standard_error,
            out=np.full_like(np.asarray(mean), np.inf, dtype=np.float64),
            where=standard_error > 0.0,
        )

    observed = float(studentized(differences))
    n = differences.size
    patterns = np.arange(2**n, dtype=np.uint64)[:, None]
    bit_positions = np.arange(n, dtype=np.uint64)[None, :]
    signs = 1.0 - 2.0 * ((patterns >> bit_positions) & 1).astype(np.float64)
    randomized = studentized(signs * differences[None, :], axis=1)
    exceedances = int(np.count_nonzero(randomized >= observed - 1e-14))
    return {
        "n_pairs": int(n),
        "observed_abs_studentized_mean": observed,
        "exact_two_sided_p": exceedances / float(2**n),
        "exceedances": exceedances,
        "sign_patterns": int(2**n),
    }
