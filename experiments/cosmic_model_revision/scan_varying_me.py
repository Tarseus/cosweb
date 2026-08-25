#!/usr/bin/env python3
"""One-dimensional real-data profile of the minimal varying-me correction.

For each delta_e this script follows the approximate ACT+DESI degeneracy
direction reported by Toda & Seto (2026), runs the pinned AxiCLASS binary,
profiles ACT calibration parameters, and adds the exact DESI DR2 BAO plus
uncalibrated Pantheon+ likelihood. SH0ES is never included in the fit.
"""

from __future__ import annotations

import csv
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy import linalg


EXPERIMENT = Path(__file__).resolve().parent
WORKSPACE = EXPERIMENT.parents[1]
if str(WORKSPACE) not in sys.path:
    sys.path.insert(0, str(WORKSPACE))

from experiments.cosmic_model_revision.evaluate_act_lite import (
    load_class_spectra,
    load_likelihood,
    profile_chi2,
)
from experiments.cosmic_model_revision.triangle_calibration import (
    bao_shape,
    distance_shape_wcdm,
    read_bao,
)


BASE_H = 0.674
BASE_OMEGA_B = 0.02237
BASE_OMEGA_CDM = 0.1200
BASE_NS = 0.9649


class LowZLikelihood:
    def __init__(self) -> None:
        sn_path = WORKSPACE / "repositories/sn_data/PantheonPlus/Pantheon+SH0ES.dat"
        cov_path = WORKSPACE / "repositories/sn_data/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov"
        data = np.genfromtxt(sn_path, names=True, dtype=None, encoding=None)
        covariance = np.loadtxt(cov_path, skiprows=1).reshape(len(data), len(data))
        mask = data["IS_CALIBRATOR"] == 0
        self.sn = data[mask]
        self.cho = linalg.cho_factor(
            covariance[np.ix_(mask, mask)], lower=True, check_finite=False
        )
        self.ones = np.ones(len(self.sn))
        self.ci_ones = linalg.cho_solve(self.cho, self.ones, check_finite=False)
        self.normal = float(self.ones @ self.ci_ones)
        bao_dir = WORKSPACE / "repositories/bao_data/desi_bao_dr2"
        self.redshifts, self.observed, self.quantities = read_bao(
            bao_dir / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
        )
        self.bao_inverse = linalg.inv(
            np.loadtxt(bao_dir / "desi_gaussian_bao_ALL_GCcomb_cov.txt"),
            check_finite=False,
        )
        self.reference_minimum = json.loads(
            (EXPERIMENT / "results/triangle_calibration.json").read_text()
        )["minimum_chi2"]

    def chi2(self, omega_m: float, h0_rd: float, w0: float = -1.0) -> float:
        y = self.sn["m_b_corr"] - distance_shape_wcdm(
            self.sn["zHD"], self.sn["zHEL"], omega_m, w0
        )
        ci_y = linalg.cho_solve(self.cho, y, check_finite=False)
        intercept = float(self.ones @ ci_y / self.normal)
        residual = y - intercept
        sn_chi2 = float(
            residual @ linalg.cho_solve(self.cho, residual, check_finite=False)
        )
        prediction = (
            bao_shape(omega_m, self.redshifts, self.quantities, w0) / h0_rd
        )
        bao_residual = prediction - self.observed
        bao_chi2 = float(bao_residual @ self.bao_inverse @ bao_residual)
        return sn_chi2 + bao_chi2


def write_ini(path: Path, root: Path, delta_e: float) -> dict[str, float]:
    params = {
        "h": BASE_H * (1.0 + 2.0 * delta_e),
        "omega_b": BASE_OMEGA_B * (1.0 + delta_e),
        "omega_cdm": BASE_OMEGA_CDM * (1.0 + 2.0 * delta_e),
        "n_s": BASE_NS * (1.0 - 0.5 * delta_e),
        "varying_me": 1.0 + delta_e,
    }
    text = f"""output = tCl,pCl,lCl
lensing = yes
l_max_scalars = 9000
h = {params['h']:.12g}
T_cmb = 2.7255
omega_b = {params['omega_b']:.12g}
omega_cdm = {params['omega_cdm']:.12g}
Omega_k = 0
N_ur = 2.0328
N_ncdm = 1
m_ncdm = 0.06
YHe = 0.2454
recombination = HyRec
tau_reio = 0.0544
varying_fundamental_constants = instantaneous
varying_transition_redshift = 50
varying_alpha = 1
varying_me = {params['varying_me']:.12g}
A_s = 2.10e-9
n_s = {params['n_s']:.12g}
k_pivot = 0.05
root = {root}
overwrite_root = yes
write_background = yes
write_thermodynamics = yes
write_parameters = no
write_warnings = yes
"""
    path.write_text(text, encoding="utf-8")
    return params


def rd_from_outputs(root: Path) -> float:
    thermo_path = Path(str(root) + "_thermodynamics.dat")
    background_path = Path(str(root) + "_background.dat")

    def column(path: Path, label: str) -> int:
        # CLASS records the complete numbered schema in the last header line.
        # Optional species (for example IDM) insert columns, so fixed offsets are
        # not portable across otherwise valid model configurations.
        header = ""
        with path.open(encoding="utf-8") as handle:
            for line in handle:
                if not line.startswith("#"):
                    break
                if re.search(r"\b\d+:", line):
                    header = line
        match = re.search(rf"(?:^|\s)(\d+):{re.escape(label)}(?:\s|$)", header)
        if match is None:
            raise ValueError(f"column {label!r} not found in {path}")
        return int(match.group(1)) - 1

    thermo = np.loadtxt(thermo_path)
    background = np.loadtxt(background_path)
    thermo_z = column(thermo_path, "z")
    tau_drag = column(thermo_path, "tau_d")
    background_z = column(background_path, "z")
    sound_horizon = column(background_path, "comov.snd.hrz.")
    order = np.argsort(thermo[:, tau_drag])
    z_drag = float(
        np.interp(1.0, thermo[order, tau_drag], thermo[order, thermo_z])
    )
    background_order = np.argsort(background[:, background_z])
    return float(
        np.interp(
            z_drag,
            background[background_order, background_z],
            background[background_order, sound_horizon],
        )
    )


def main() -> None:
    data_path = EXPERIMENT / "data/v1.0/dr6_data_cmbonly.fits"
    metadata, vector, inverse = load_likelihood(data_path)
    lowz = LowZLikelihood()
    class_binary = WORKSPACE / "repositories/AxiCLASS/class"
    rows = []
    deltas = np.linspace(-0.004, 0.020, 25)

    with tempfile.TemporaryDirectory(prefix="varying_me_scan_", dir=EXPERIMENT / "results") as tmp:
        temp = Path(tmp)
        for index, delta_e in enumerate(deltas):
            model_root = temp / f"model_{index}_"
            ini = temp / f"model_{index}.ini"
            params = write_ini(ini, model_root, float(delta_e))
            subprocess.run(
                [str(class_binary), str(ini)],
                cwd=WORKSPACE,
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
            )
            spectra = load_class_spectra(Path(str(model_root) + "_cl_lensed.dat"))
            act = profile_chi2(metadata, vector, inverse, spectra)
            rd = rd_from_outputs(model_root)
            h0 = 100.0 * params["h"]
            omega_nu = 0.06 / 93.14
            omega_m = (params["omega_b"] + params["omega_cdm"] + omega_nu) / params["h"] ** 2
            lowz_chi2 = lowz.chi2(omega_m, h0 * rd)
            rows.append(
                {
                    "delta_e": float(delta_e),
                    "h0": h0,
                    "omega_m": omega_m,
                    "rd_mpc": rd,
                    "h0_rd_km_s": h0 * rd,
                    "act_chi2": act["chi2"],
                    "A_act": act["A_act"],
                    "P_act": act["P_act"],
                    "lowz_chi2": lowz_chi2,
                    "lowz_delta_chi2": lowz_chi2 - lowz.reference_minimum,
                    "combined_chi2_offset": act["chi2"] + lowz_chi2 - lowz.reference_minimum,
                }
            )
            print(f"{index + 1}/{len(deltas)} delta_e={delta_e:+.3f}", flush=True)

    baseline = next(row for row in rows if abs(row["delta_e"]) < 1e-12)
    for row in rows:
        row["delta_combined_chi2_vs_lcdm"] = (
            row["combined_chi2_offset"] - baseline["combined_chi2_offset"]
        )
        row["delta_aic_vs_lcdm"] = (
            0.0 if abs(row["delta_e"]) < 1e-12 else row["delta_combined_chi2_vs_lcdm"] + 2.0
        )

    output = EXPERIMENT / "results/varying_me_profile.csv"
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    best = min(rows, key=lambda row: row["combined_chi2_offset"])
    fit_mask = np.abs(deltas - best["delta_e"]) <= 0.004
    coefficients = np.polyfit(
        deltas[fit_mask],
        np.array([row["combined_chi2_offset"] for row in rows])[fit_mask],
        2,
    )
    profile_delta = float(-coefficients[1] / (2.0 * coefficients[0]))
    profile_delta_sigma = float(1.0 / np.sqrt(coefficients[0]))
    profile_min_chi2 = float(np.polyval(coefficients, profile_delta))
    profile_h0 = 100.0 * BASE_H * (1.0 + 2.0 * profile_delta)
    profile_h0_sigma = 200.0 * BASE_H * profile_delta_sigma
    shoes_h0 = 73.04281910199185
    shoes_sigma = 1.007147851338456
    heldout_tension = abs(profile_h0 - shoes_h0) / np.hypot(profile_h0_sigma, shoes_sigma)
    summary = {
        "best_grid_point": best,
        "lcdm_grid_point": baseline,
        "quadratic_profile": {
            "delta_e": profile_delta,
            "delta_e_sigma": profile_delta_sigma,
            "delta_chi2_vs_lcdm": profile_min_chi2 - baseline["combined_chi2_offset"],
            "delta_aic_vs_lcdm": profile_min_chi2 - baseline["combined_chi2_offset"] + 2.0,
            "predicted_h0": profile_h0,
            "predicted_h0_sigma_from_profile": profile_h0_sigma,
            "heldout_shoes_tension_sigma": heldout_tension,
        },
        "profile_is_one_dimensional_published_degeneracy_direction": True,
        "shoes_not_used_in_fit": True,
    }
    (EXPERIMENT / "results/varying_me_profile_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
