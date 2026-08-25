#!/usr/bin/env python3
"""Group-held-out test of a coarse linear constrained-initial-field surrogate."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupShuffleSplit

from analyze_cf4_2026_bins import A_MAG, C_KM_S, background, read_table2, sky_vectors


def read_groups(path: Path) -> np.ndarray:
    groups = []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for line in stream:
            pgc, dominant = int(line[0:7]), int(line[8:15])
            groups.append(dominant if dominant > 0 else pgc)
    return np.asarray(groups)


def modes(nmax: int, box: float) -> np.ndarray:
    result = []
    for nx in range(-nmax, nmax + 1):
        for ny in range(-nmax, nmax + 1):
            for nz in range(-nmax, nmax + 1):
                if (nx, ny, nz) == (0, 0, 0):
                    continue
                # Retain exactly one vector from each +/- pair.
                first = next(v for v in (nx, ny, nz) if v != 0)
                if first > 0:
                    result.append((nx, ny, nz))
    return 2 * np.pi / box * np.asarray(result, dtype=float)


def velocity_features(position: np.ndarray, radial: np.ndarray, kvec: np.ndarray) -> np.ndarray:
    phase = position @ kvec.T
    projection = radial @ kvec.T / np.sum(kvec**2, axis=1)
    growth_velocity = 100.0 * 0.524  # H0 in h-scaled units times f(Omega_m=0.3111)
    return growth_velocity * np.column_stack((-projection * np.sin(phase), projection * np.cos(phase)))


def metrics(observed: np.ndarray, predicted: np.ndarray) -> dict:
    residual = observed - predicted
    return {
        "n": len(observed), "rmse_km_s": float(np.sqrt(np.mean(residual**2))),
        "mae_km_s": float(np.mean(np.abs(residual))),
        "correlation": float(np.corrcoef(observed, predicted)[0, 1]),
        "prediction_std_km_s": float(np.std(predicted)),
        "observed_std_km_s": float(np.std(observed)),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cf4", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--box", type=float, default=400.0)
    parser.add_argument("--nmax", type=int, default=4)
    parser.add_argument("--seed", type=int, default=65661)
    args = parser.parse_args()

    data = read_table2(args.cf4); groups = read_groups(args.cf4)
    z = np.clip(data["vcmb"] / C_KM_S, 0, None); dc, kfac = background(z)
    radius = 0.6766 * dc
    dm_z = 5*np.log10(np.maximum((1+z)*dc, 1e-30))+25
    velocity = -kfac*A_MAG*(data["dm"]-dm_z)
    error = np.sqrt((kfac*A_MAG*data["edm"])**2 + 100.0**2)
    radial = sky_vectors(data["ra"], data["dec"]); position = radius[:, None]*radial
    valid = np.isfinite(velocity+error+radius+data["ra"]+data["dec"])
    valid &= (data["vcmb"] > 4000) & (data["edm"] > 0) & (radius >= 40) & (radius < 160)
    valid &= error < 3000
    index = np.flatnonzero(valid)

    splitter = GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=args.seed)
    train_local, test_local = next(splitter.split(index, groups=groups[index]))
    train, test = index[train_local], index[test_local]
    kvec = modes(args.nmax, args.box)
    x_train = velocity_features(position[train], radial[train], kvec)
    x_test = velocity_features(position[test], radial[test], kvec)

    # Weighted ridge is the MAP solution for Gaussian observation errors and
    # an isotropic Gaussian prior on the retained large-scale mode amplitudes.
    weights = 1/error[train]
    model = RidgeCV(alphas=np.logspace(-2, 8, 15), fit_intercept=True)
    model.fit(x_train*weights[:, None], velocity[train]*weights)
    # Weighted fitting changes the intercept convention; refit at selected
    # regularization with native sample weights for correct predictions.
    from sklearn.linear_model import Ridge
    final = Ridge(alpha=float(model.alpha_), fit_intercept=True)
    final.fit(x_train, velocity[train], sample_weight=1/error[train]**2)
    prediction = final.predict(x_test)
    baseline = np.full(len(test), np.average(velocity[train], weights=1/error[train]**2))
    result = {
        "model": "linear continuity-equation Fourier constrained realization surrogate",
        "forward_evolution": "mode amplitudes back-scaled to z=49 and grown to z=0 with scale-independent linear growth",
        "box_hinv_mpc": args.box, "nmax": args.nmax, "n_mode_pairs": len(kvec),
        "n_coefficients": x_train.shape[1], "train_groups": int(len(np.unique(groups[train]))),
        "test_groups": int(len(np.unique(groups[test]))), "selected_alpha": float(model.alpha_),
        "train": metrics(velocity[train], final.predict(x_train)),
        "held_out": metrics(velocity[test], prediction),
        "zero_information_baseline": metrics(velocity[test], baseline),
    }
    result["held_out"]["rmse_improvement_over_baseline_percent"] = 100*(result["zero_information_baseline"]["rmse_km_s"]-result["held_out"]["rmse_km_s"])/result["zero_information_baseline"]["rmse_km_s"]
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output/"constrained_linear_forward_summary.json").write_text(json.dumps(result, indent=2)+"\n")
    with (args.output/"constrained_linear_forward_holdout.csv").open("w", newline="") as stream:
        fields=["pgc","group","radius_hinv_mpc","observed_km_s","predicted_km_s","error_km_s","residual_km_s"]
        writer=csv.DictWriter(stream,fieldnames=fields); writer.writeheader()
        for i,p in zip(test,prediction): writer.writerow(dict(pgc=int(data["pgc"][i]),group=int(groups[i]),radius_hinv_mpc=radius[i],observed_km_s=velocity[i],predicted_km_s=p,error_km_s=error[i],residual_km_s=velocity[i]-p))
    # At z=49, D~1/(1+z); growing these coefficients by 50 recovers z=0.
    np.savez_compressed(args.output/"constrained_linear_initial_modes_z49.npz", kvec_h_mpc=kvec, delta_mode_coefficients_z49=final.coef_/50.0, intercept_z0=final.intercept_)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
