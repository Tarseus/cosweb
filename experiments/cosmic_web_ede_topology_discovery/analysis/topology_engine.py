"""High-precision multi-scale multi-redshift cosmic web topological analysis engine."""

from __future__ import annotations

import json
import time
from pathlib import Path
import numpy as np
import h5py
import scipy.fft as fft
import gudhi

FILLING_FRACTIONS = np.linspace(0.05, 0.95, 46, dtype=np.float64)

def read_snapshot(path: Path | str):
    with h5py.File(path, "r") as f:
        header = f["Header"].attrs
        box = float(np.asarray(header["BoxSize"]).flat[0])
        z = float(np.asarray(header["Redshift"]).flat[0])
        a = float(np.asarray(header["Scale-factor"]).flat[0])
        coords = np.asarray(f["PartType1/Coordinates"], dtype=np.float64)
        vels = np.asarray(f["PartType1/Velocities"], dtype=np.float64)
    return {
        "box_size": box,
        "redshift": z,
        "scale_factor": a,
        "coordinates": coords,
        "velocities": vels,
        "n_particles": coords.shape[0]
    }

def cic_density(positions: np.ndarray, box_size: float, ngrid: int) -> np.ndarray:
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
                flat += np.bincount(index, weights=wx * wy * wz, minlength=ngrid**3)
    density = flat.reshape((ngrid, ngrid, ngrid))
    density /= density.mean(dtype=np.float64)
    return density

def smooth_density(density: np.ndarray, box_size: float, sigma_mpc: float) -> np.ndarray:
    ngrid = density.shape[0]
    spacing = box_size / ngrid
    kx = 2.0 * np.pi * np.fft.fftfreq(ngrid, d=spacing)
    ky = 2.0 * np.pi * np.fft.fftfreq(ngrid, d=spacing)
    kz = 2.0 * np.pi * np.fft.rfftfreq(ngrid, d=spacing)
    kernel = np.exp(-0.5 * sigma_mpc**2 * (
        kx[:, None, None]**2 + ky[None, :, None]**2 + kz[None, None, :]**2
    ))
    smoothed = np.fft.irfftn(np.fft.rfftn(density) * kernel, s=density.shape).real
    smoothed = np.clip(smoothed, 1e-10, None)
    return np.log10(smoothed)

def superlevel_rank_filtration(field: np.ndarray) -> np.ndarray:
    flat = np.asarray(field, dtype=np.float64).ravel()
    order = np.argsort(-flat, kind="mergesort")
    ranks = np.empty(flat.size, dtype=np.float64)
    ranks[order] = (np.arange(flat.size, dtype=np.float64) + 1.0) / flat.size
    return ranks.reshape(field.shape)

def compute_persistent_homology(field: np.ndarray, box_size: float, filling_fractions: np.ndarray = FILLING_FRACTIONS):
    filtration = superlevel_rank_filtration(field)
    complex_ = gudhi.PeriodicCubicalComplex(
        dimensions=list(filtration.shape),
        top_dimensional_cells=filtration.ravel(),
        periodic_dimensions=[True, True, True]
    )
    complex_.persistence(homology_coeff_field=2, min_persistence=0.0)
    intervals = {d: complex_.persistence_intervals_in_dimension(d) for d in range(4)}
    essential = [int(np.isinf(intervals[d][:, 1]).sum()) for d in range(4)]
    
    betti = {}
    auc = {}
    entropy = {}
    
    for d in (0, 1, 2):
        cur = intervals[d]
        curve = np.asarray([
            np.count_nonzero((cur[:, 0] <= frac) & (cur[:, 1] > frac))
            for frac in filling_fractions
        ], dtype=np.float64)
        betti[d] = curve
        auc[d] = float(np.trapz(curve / box_size**3, filling_fractions))
        
        finite_mask = np.isfinite(cur[:, 1])
        if finite_mask.sum() > 0:
            lifetimes = cur[finite_mask, 1] - cur[finite_mask, 0]
            total_l = np.sum(lifetimes)
            if total_l > 0:
                p_i = lifetimes / total_l
                p_i = p_i[p_i > 0]
                entropy[d] = float(-np.sum(p_i * np.log(p_i)))
            else:
                entropy[d] = 0.0
        else:
            entropy[d] = 0.0
            
    euler_curve = betti[0] - betti[1] + betti[2]
    
    return {
        "essential_betti": essential,
        "beta0": betti[0].tolist(),
        "beta1": betti[1].tolist(),
        "beta2": betti[2].tolist(),
        "euler": euler_curve.tolist(),
        "a0": auc[0],
        "a1": auc[1],
        "a2": auc[2],
        "entropy0": entropy[0],
        "entropy1": entropy[1],
        "entropy2": entropy[2]
    }

def generate_phase_surrogates(field: np.ndarray, n_surrogates: int = 16, seed: int = 42):
    field_ld = np.asarray(field, dtype=np.longdouble)
    target = fft.rfftn(field_ld)
    amplitude = np.abs(target)
    resolvability_floor = np.sqrt(np.finfo(np.longdouble).eps) * amplitude.max()
    resolvable_target = amplitude > resolvability_floor
    
    surrogates = []
    rng = np.random.default_rng(seed)
    
    for i in range(n_surrogates):
        random_fourier = fft.rfftn(rng.normal(size=field.shape).astype(np.longdouble))
        random_amplitude = np.abs(random_fourier)
        phase = np.ones_like(random_fourier)
        nonzero_random = random_amplitude > 0.0
        phase[nonzero_random] = random_fourier[nonzero_random] / random_amplitude[nonzero_random]
        
        desired_coefficients = amplitude * phase
        desired_coefficients.flat[0] = target.flat[0]
        
        surr = fft.irfftn(desired_coefficients, s=field.shape).real
        for _ in range(32):
            rec_coeffs = fft.rfftn(surr)
            rec_amp = np.abs(rec_coeffs)
            abs_err = np.abs(rec_amp - amplitude)
            rel_err = float(np.max(abs_err[resolvable_target] / amplitude[resolvable_target]))
            if rel_err < 1e-8:
                break
            surr = surr + fft.irfftn(desired_coefficients - rec_coeffs, s=field.shape).real
            
        surrogates.append(np.asarray(surr, dtype=np.float64))
        
    return surrogates

def analyze_simulation_run(run_dir: Path | str, seed: int, smoothing_scales: list[float] = [3.0, 5.0, 8.0], n_surrogates: int = 16):
    run_dir = Path(run_dir)
    snapshots = sorted(list(run_dir.glob("snapshot_*.hdf5")))
    if len(snapshots) < 4:
        raise ValueError(f"Expected 4 snapshots in {run_dir}, found {len(snapshots)}")
        
    results_by_redshift = {}
    
    for snap_path in snapshots:
        snap_data = read_snapshot(snap_path)
        z = round(snap_data["redshift"], 2)
        box = snap_data["box_size"]
        
        # CIC on 96^3
        dens = cic_density(snap_data["coordinates"], box, 96)
        
        scale_results = {}
        for sigma in smoothing_scales:
            smoothed = smooth_density(dens, box, sigma)
            real_topo = compute_persistent_homology(smoothed, box)
            
            surrs = generate_phase_surrogates(smoothed, n_surrogates=n_surrogates, seed=seed)
            surr_topos = [compute_persistent_homology(s, box) for s in surrs]
            
            mean_a0_surr = float(np.mean([st["a0"] for st in surr_topos]))
            mean_a1_surr = float(np.mean([st["a1"] for st in surr_topos]))
            mean_a2_surr = float(np.mean([st["a2"] for st in surr_topos]))
            
            r0 = float(np.log(real_topo["a0"] / mean_a0_surr))
            r1 = float(np.log(real_topo["a1"] / mean_a1_surr))
            r2 = float(np.log(real_topo["a2"] / mean_a2_surr))
            
            scale_results[f"sigma_{sigma:.1f}"] = {
                "real": real_topo,
                "surrogate_mean": {
                    "a0": mean_a0_surr,
                    "a1": mean_a1_surr,
                    "a2": mean_a2_surr
                },
                "excess": {
                    "R0": r0,
                    "R1": r1,
                    "R2": r2
                }
            }
            
        results_by_redshift[f"z_{z:.2f}"] = {
            "scale_factor": snap_data["scale_factor"],
            "redshift": z,
            "scales": scale_results
        }
        
    output_file = run_dir / "topology_results.json"
    output_file.write_text(json.dumps(results_by_redshift, indent=2))
    return results_by_redshift
