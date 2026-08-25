"""Frozen numerical primitives for the EDE cosmic-web topology study.

This module deliberately contains no cosmology labels or hypothesis-test
logic.  The same functions are used for every blinded field.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import gudhi
import h5py
import numpy as np
from scipy import fft


FILLING_FRACTIONS = np.arange(0.10, 0.7000001, 0.025, dtype=np.float64)


@dataclass(frozen=True)
class Snapshot:
    positions: np.ndarray
    velocities: np.ndarray
    particle_ids: np.ndarray
    masses: np.ndarray
    box_size_mpc: float
    scale_factor: float
    redshift: float


def read_swift_snapshot(path: str | Path) -> Snapshot:
    """Read the collisionless component of one single-file SWIFT snapshot."""
    with h5py.File(path, "r") as handle:
        header = handle["Header"].attrs
        box = np.asarray(header["BoxSize"], dtype=np.float64)
        if not np.allclose(box, box[0], rtol=0.0, atol=1e-10):
            raise ValueError(f"Non-cubic box in {path}: {box}")
        particles = handle["PartType1"]
        return Snapshot(
            positions=np.asarray(particles["Coordinates"], dtype=np.float64),
            velocities=np.asarray(particles["Velocities"], dtype=np.float64),
            particle_ids=np.asarray(particles["ParticleIDs"], dtype=np.uint64),
            masses=np.asarray(particles["Masses"], dtype=np.float64),
            box_size_mpc=float(box[0]),
            scale_factor=float(np.asarray(header["Scale-factor"]).flat[0]),
            redshift=float(np.asarray(header["Redshift"]).flat[0]),
        )


def cic_density(positions: np.ndarray, box_size: float, ngrid: int) -> np.ndarray:
    """Deposit equal-weight particles by periodic cloud-in-cell assignment."""
    positions = np.asarray(positions, dtype=np.float64)
    if positions.ndim != 2 or positions.shape[1] != 3:
        raise ValueError("positions must have shape (n, 3)")
    if not np.isfinite(positions).all():
        raise ValueError("positions contain non-finite values")
    scaled = np.mod(positions, box_size) * (ngrid / box_size)
    lower = np.floor(scaled).astype(np.int64)
    fraction = scaled - lower
    flat = np.zeros(ngrid**3, dtype=np.float64)
    for ox in (0, 1):
        wx = (1.0 - fraction[:, 0]) if ox == 0 else fraction[:, 0]
        ix = (lower[:, 0] + ox) % ngrid
        for oy in (0, 1):
            wy = (1.0 - fraction[:, 1]) if oy == 0 else fraction[:, 1]
            iy = (lower[:, 1] + oy) % ngrid
            for oz in (0, 1):
                wz = (1.0 - fraction[:, 2]) if oz == 0 else fraction[:, 2]
                iz = (lower[:, 2] + oz) % ngrid
                index = (ix * ngrid + iy) * ngrid + iz
                flat += np.bincount(
                    index, weights=wx * wy * wz, minlength=ngrid**3
                )
    deposited = float(flat.sum())
    relative_error = abs(deposited - positions.shape[0]) / positions.shape[0]
    if relative_error >= 1e-12:
        raise RuntimeError(f"CIC conservation failure: {relative_error:.3e}")
    density = flat.reshape((ngrid, ngrid, ngrid))
    density /= density.mean(dtype=np.float64)
    return density


def periodic_gaussian_log_density(
    density: np.ndarray, box_size: float, sigma_mpc: float
) -> np.ndarray:
    """Apply an exact periodic Fourier-space Gaussian and return log10 rho."""
    density = np.asarray(density, dtype=np.float64)
    if density.ndim != 3 or len(set(density.shape)) != 1:
        raise ValueError("density must be a cubic three-dimensional array")
    ngrid = density.shape[0]
    spacing = box_size / ngrid
    kx = 2.0 * np.pi * np.fft.fftfreq(ngrid, d=spacing)
    ky = 2.0 * np.pi * np.fft.fftfreq(ngrid, d=spacing)
    kz = 2.0 * np.pi * np.fft.rfftfreq(ngrid, d=spacing)
    kernel = np.exp(
        -0.5
        * sigma_mpc**2
        * (
            kx[:, None, None] ** 2
            + ky[None, :, None] ** 2
            + kz[None, None, :] ** 2
        )
    )
    smoothed = np.fft.irfftn(
        np.fft.rfftn(density) * kernel, s=density.shape
    ).real
    if smoothed.min() <= 0.0:
        raise RuntimeError(
            f"Gaussian-smoothed density is not positive (min={smoothed.min():.3e})"
        )
    return np.log10(smoothed)


def superlevel_rank_filtration(field: np.ndarray) -> np.ndarray:
    """Map high-to-low cell values to unique volume-filling-fraction ranks."""
    flat = np.asarray(field, dtype=np.float64).ravel()
    if not np.isfinite(flat).all():
        raise ValueError("field contains non-finite values")
    order = np.argsort(-flat, kind="mergesort")
    ranks = np.empty(flat.size, dtype=np.float64)
    ranks[order] = (np.arange(flat.size, dtype=np.float64) + 1.0) / flat.size
    return ranks.reshape(np.asarray(field).shape)


def persistent_betti_auc(
    field: np.ndarray,
    box_size: float,
    filling_fractions: np.ndarray = FILLING_FRACTIONS,
) -> dict:
    """Compute periodic persistent homology and the preregistered H1 AUC."""
    filtration = superlevel_rank_filtration(field)
    dimensions = list(filtration.shape)
    complex_ = gudhi.PeriodicCubicalComplex(
        dimensions=dimensions,
        top_dimensional_cells=filtration.ravel(),
        periodic_dimensions=[True, True, True],
    )
    complex_.persistence(homology_coeff_field=2, min_persistence=0.0)
    intervals = {
        dim: complex_.persistence_intervals_in_dimension(dim) for dim in range(4)
    }
    essential = [int(np.isinf(intervals[d][:, 1]).sum()) for d in range(4)]
    if essential != [1, 3, 3, 1]:
        raise RuntimeError(f"Periodic topology unit check failed: {essential}")
    fractions = np.asarray(filling_fractions, dtype=np.float64)
    betti = {}
    auc = {}
    for dim in (0, 1, 2):
        current = intervals[dim]
        curve = np.asarray(
            [
                np.count_nonzero(
                    (current[:, 0] <= fraction) & (current[:, 1] > fraction)
                )
                for fraction in fractions
            ],
            dtype=np.float64,
        )
        betti[dim] = curve
        auc[dim] = float(np.trapz(curve / box_size**3, fractions))
    return {
        "essential_betti": essential,
        "filling_fractions": fractions,
        "beta0": betti[0],
        "beta1": betti[1],
        "beta2": betti[2],
        "a0_per_mpc3": auc[0],
        "a1_per_mpc3": auc[1],
        "a2_per_mpc3": auc[2],
        "finite_interval_counts": [
            int(np.isfinite(intervals[d][:, 1]).sum()) for d in range(4)
        ],
    }


def phase_surrogate(field: np.ndarray, seed: int) -> tuple[np.ndarray, float, float]:
    """Return a real phase-randomized field with the exact measured modulus."""
    # Long-double pocketfft is required here: after Gaussian smoothing, the
    # weakest retained Fourier modes make a 1e-10 *relative* validation too
    # strict for ordinary double-precision forward/inverse round trips.
    field = np.asarray(field, dtype=np.longdouble)
    target = fft.rfftn(field)
    amplitude = np.abs(target)
    random_fourier = fft.rfftn(
        np.random.default_rng(seed).normal(size=field.shape).astype(np.longdouble)
    )
    random_amplitude = np.abs(random_fourier)
    phase = np.ones_like(random_fourier)
    nonzero_random = random_amplitude > 0.0
    phase[nonzero_random] = random_fourier[nonzero_random] / random_amplitude[nonzero_random]
    resolvability_floor = np.sqrt(np.finfo(np.longdouble).eps) * amplitude.max()
    resolvable_target = amplitude > resolvability_floor
    desired_coefficients = amplitude * phase
    desired_coefficients.flat[0] = target.flat[0]
    # A real-space round trip perturbs the weakest non-zero modes by a few
    # ulps relative to the much larger DC/large-scale modes. Fixed-coefficient
    # iterative refinement removes that FFT round-trip residual while retaining
    # the original seeded phases as well as the exact target modulus.
    surrogate = fft.irfftn(desired_coefficients, s=field.shape).real
    for _ in range(64):
        recovered_coefficients = fft.rfftn(surrogate)
        recovered = np.abs(recovered_coefficients)
        absolute_values = np.abs(recovered - amplitude)
        relative_values = (
            absolute_values[resolvable_target]
            / amplitude[resolvable_target]
        )
        relative_error = float(np.max(relative_values))
        normalized_absolute_error = float(
            np.max(absolute_values) / amplitude.max()
        )
        if relative_error < 1e-10 and normalized_absolute_error < 1e-15:
            return surrogate, relative_error, normalized_absolute_error
        correction = fft.irfftn(
            desired_coefficients - recovered_coefficients, s=field.shape
        ).real
        surrogate = surrogate + correction
    relative_grid = np.full(amplitude.shape, -1.0, dtype=np.longdouble)
    relative_grid[resolvable_target] = relative_values
    worst = np.unravel_index(int(np.argmax(relative_grid)), amplitude.shape)
    raise RuntimeError(
        "Fourier-modulus preservation failure after refinement: "
        f"relative={relative_error:.3e}, mode={worst}, "
        f"target={float(amplitude[worst]):.3e}, "
        f"absolute={float(abs(recovered[worst] - amplitude[worst])):.3e}, "
        f"target/max={float(amplitude[worst] / amplitude.max()):.3e}, "
        f"normalized_absolute={normalized_absolute_error:.3e}"
    )


def shell_cross_correlation(
    field_a: np.ndarray, field_b: np.ndarray, max_k_fraction: float = 0.7
) -> dict:
    """Measure phase agreement in integer Fourier shells below a Nyquist cut."""
    if field_a.shape != field_b.shape or field_a.ndim != 3:
        raise ValueError("fields must be equal-size three-dimensional arrays")
    ngrid = field_a.shape[0]
    fa = np.fft.rfftn(field_a - np.mean(field_a))
    fb = np.fft.rfftn(field_b - np.mean(field_b))
    kx = np.fft.fftfreq(ngrid) * ngrid
    ky = np.fft.fftfreq(ngrid) * ngrid
    kz = np.fft.rfftfreq(ngrid) * ngrid
    kmag = np.sqrt(
        kx[:, None, None] ** 2
        + ky[None, :, None] ** 2
        + kz[None, None, :] ** 2
    )
    shell = np.floor(kmag + 0.5).astype(np.int64)
    limit = int(np.floor(max_k_fraction * (ngrid / 2.0)))
    values = []
    for index in range(1, limit + 1):
        mask = shell == index
        denominator = np.sqrt(
            np.sum(np.abs(fa[mask]) ** 2) * np.sum(np.abs(fb[mask]) ** 2)
        )
        if denominator > 0.0:
            values.append(
                [index, float(np.real(np.sum(fa[mask] * np.conj(fb[mask]))) / denominator)]
            )
    return {
        "shells": values,
        "minimum_correlation": float(min(value for _, value in values)),
    }
