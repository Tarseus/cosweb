#!/usr/bin/env python3
"""Evaluate pinned AxiCLASS spectra with the official ACT DR6 lite likelihood.

This evaluates three fixed cosmological points and profiles the two ACT
calibration nuisance parameters. It is not yet a global six/seven-parameter
optimization, but it converts the spectral comparison into an actual DR6 chi2.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import numpy as np
import sacc
from scipy import optimize


T_CMB_UK = 2.7255e6


def load_likelihood(path: Path):
    data = sacc.Sacc.load_fits(str(path))
    metadata = []
    culls = []
    index_max = 0
    pol_to_type = {"t": "0", "e": "e"}
    for polarization in ("TT", "TE", "EE"):
        p1, p2 = polarization.lower()
        data_type = f"cl_{pol_to_type[p1]}{pol_to_type[p2]}"
        for tracer1, tracer2 in data.get_tracer_combinations(data_type):
            ell, spectrum, indices = data.get_ell_cl(
                data_type, tracer1, tracer2, return_ind=True
            )
            mask = (ell >= 600) & (ell <= 6500)
            culls.append(indices[~mask])
            if np.any(mask):
                window = data.get_bandpower_windows(indices[mask])
                metadata.append(
                    {
                        "polarization": polarization.lower(),
                        "spectrum": spectrum[mask],
                        "indices": indices[mask],
                        "window_ell": window.values.astype(int),
                        "window": window.weight.T,
                    }
                )
                index_max = max(index_max, int(indices.max()))
    vector = np.zeros(index_max + 1)
    for item in metadata:
        vector[item["indices"]] = item["spectrum"]
    covariance = data.covariance.covmat.copy()
    for indices in culls:
        covariance[indices, :] = 0.0
        covariance[:, indices] = 0.0
        covariance[indices, indices] = 1e10
    return metadata, vector, np.linalg.inv(covariance)


def load_class_spectra(path: Path) -> dict[str, np.ndarray]:
    table = np.loadtxt(path)
    ell_max = int(table[-1, 0])
    spectra = {key: np.zeros(ell_max + 1) for key in ("tt", "ee", "te")}
    ell = table[:, 0].astype(int)
    conversion = T_CMB_UK**2
    spectra["tt"][ell] = table[:, 1] * conversion
    spectra["ee"][ell] = table[:, 2] * conversion
    spectra["te"][ell] = table[:, 3] * conversion
    return spectra


def profile_chi2(metadata, data_vector, inverse_covariance, spectra):
    def chi2(nuisance):
        amplitude, polarization = nuisance
        prediction = np.zeros_like(data_vector)
        for item in metadata:
            values = spectra[item["polarization"]][item["window_ell"]] / amplitude**2
            if "e" in item["polarization"]:
                values = values / polarization
            if item["polarization"] == "ee":
                values = values / polarization
            prediction[item["indices"]] = item["window"] @ values
        residual = data_vector - prediction
        return float(residual @ inverse_covariance @ residual)

    fit = optimize.minimize(
        chi2,
        x0=np.array([1.0, 1.0]),
        method="Nelder-Mead",
        options={"xatol": 1e-9, "fatol": 1e-7},
    )
    if not fit.success:
        raise RuntimeError(fit.message)
    return {
        "chi2": float(fit.fun),
        "A_act": float(fit.x[0]),
        "P_act": float(fit.x[1]),
    }


def main() -> None:
    experiment = Path(__file__).resolve().parent
    root = experiment.parents[1]
    likelihood_repo = root / "repositories/DR6-ACT-lite"
    data_path = experiment / "data/v1.0/dr6_data_cmbonly.fits"
    metadata, vector, inverse = load_likelihood(data_path)
    output_dir = experiment / "results/axiclass"
    results = {}
    for name in ("lcdm", "varying_me_direct", "varying_me_correlated"):
        spectra = load_class_spectra(output_dir / f"{name}__cl_lensed.dat")
        results[name] = profile_chi2(metadata, vector, inverse, spectra)
    baseline = results["lcdm"]["chi2"]
    for result in results.values():
        result["delta_chi2_vs_lcdm"] = result["chi2"] - baseline
    payload = {
        "act_lite_commit": subprocess.check_output(
            ["git", "-C", str(likelihood_repo), "rev-parse", "HEAD"], text=True
        ).strip(),
        "data_file": str(data_path.relative_to(root)),
        "fixed_cosmology_points": True,
        "profiled_nuisance_parameters": ["A_act", "P_act"],
        "results": results,
    }
    (experiment / "results/act_lite_fixed_points.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
