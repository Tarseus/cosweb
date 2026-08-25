#!/usr/bin/env python3

import sys
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENT))

from analysis.topology import (  # noqa: E402
    cic_density,
    persistent_betti_auc,
    phase_surrogate,
    superlevel_rank_filtration,
)
from analysis.randomization import exact_studentized_sign_flip, surrogate_seed  # noqa: E402


def test_periodic_cic_conserves_particles() -> None:
    rng = np.random.default_rng(12)
    positions = rng.uniform(-50.0, 150.0, size=(4096, 3))
    density = cic_density(positions, box_size=100.0, ngrid=16)
    assert abs(density.sum() - 16**3) < 1e-10
    assert abs(density.mean() - 1.0) < 1e-14


def test_rank_filtration_is_monotone_invariant() -> None:
    rng = np.random.default_rng(13)
    field = rng.normal(size=(8, 8, 8))
    assert np.array_equal(
        superlevel_rank_filtration(field),
        superlevel_rank_filtration(np.exp(field)),
    )


def test_three_torus_and_phase_surrogate() -> None:
    field = np.random.default_rng(14).normal(size=(8, 8, 8))
    result = persistent_betti_auc(field, box_size=80.0)
    assert result["essential_betti"] == [1, 3, 3, 1]
    surrogate, error, normalized_absolute_error = phase_surrogate(field, seed=15)
    assert surrogate.shape == field.shape
    assert error < 1e-10
    assert normalized_absolute_error < 1e-15


def test_frozen_surrogate_seed_is_label_independent() -> None:
    assert surrogate_seed(26082401, 1.0, 5.0, 128, 0) == 4514617102037656237
    assert surrogate_seed(26082401, 1.0, 5.0, 128, 0) != surrogate_seed(
        26082401, 1.0, 5.0, 128, 1
    )


def test_exact_sign_flip_enumerates_all_patterns() -> None:
    result = exact_studentized_sign_flip(np.array([1.0, 2.0, 3.0, 4.0]))
    assert result["sign_patterns"] == 16
    assert result["exceedances"] >= 2
    assert result["exact_two_sided_p"] == result["exceedances"] / 16
