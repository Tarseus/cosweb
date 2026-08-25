#!/usr/bin/env python3
"""Fixed-point screen of axion EDE plus late DM-DE momentum drag.

The early sector is held at the published no-SH0ES P-ACT-LBS EDE MAP.  The
scan varies the constant late-DE equation of state and the Class_DMDE drag
rate.  This is a falsification screen, not a posterior or evidence calculation.
"""

from __future__ import annotations

import csv
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


EXPERIMENT = Path(__file__).resolve().parent
WORKSPACE = EXPERIMENT.parents[1]
if str(WORKSPACE) not in sys.path:
    sys.path.insert(0, str(WORKSPACE))

from experiments.cosmic_model_revision.evaluate_act_lite import (
    load_class_spectra,
    load_likelihood,
    profile_chi2,
)
from experiments.cosmic_model_revision.evaluate_ede_candidate import sigma8_from_pk
from experiments.cosmic_model_revision.scan_varying_me import (
    LowZLikelihood,
    rd_from_outputs,
)


H0 = 70.98
OMEGA_B = 0.02273
OMEGA_IDM = 0.1272
MNU = 0.06
C_KM_S = 299792.458
BBN_CHI2 = ((OMEGA_B - 0.02218) / 0.00055) ** 2
GROWTH_S8 = 0.765
GROWTH_SIGMA = 0.032


def write_ini(path: Path, root: Path, w0: float, gamma: float) -> None:
    interaction = gamma * (H0 / C_KM_S) ** 3
    content = f"""output = tCl,pCl,lCl,mPk
lensing = yes
l_max_scalars = 9000
P_k_max_h/Mpc = 10
z_pk = 0
gauge = synchronous
H0 = {H0}
T_cmb = 2.7255
omega_b = {OMEGA_B}
omega_cdm = 0
omega_idm = {OMEGA_IDM}
Omega_k = 0
Omega_Lambda = 0
fluid_equation_of_state = CLP
w0_fld = {w0:.12g}
wa_fld = 0
cs2_fld = 1
use_ppf = no
N_ur = 2.0328
N_ncdm = 1
deg_ncdm = 1
m_ncdm = {MNU}
T_ncdm = 0.71611
YHe = 0.2454
recombination = HyRec
tau_reio = 0.0608
A_s = 2.150e-9
n_s = 0.9853
k_pivot = 0.05
scf_potential = axion
n_axion = 3
log10_axion_ac = -3.549
fraction_axion_ac = 0.0902
scf_parameters = 2.708,0.0
scf_evolve_as_fluid = no
scf_evolve_like_axionCAMB = no
do_shooting = yes
do_shooting_scf = yes
scf_has_perturbations = yes
attractor_ic_scf = no
loop_over_background_for_closure_relation = yes
include_scf_in_delta_m = yes
include_scf_in_delta_cb = yes
tol_shooting_deltax = 1e-3
tol_shooting_deltaF = 1e-3
DMDE_interaction = {interaction:.15g}
index_DMDE_interaction = 1
DMEDE_TCA_threshold = 1e9
root = {root}
overwrite_root = yes
write_background = yes
write_thermodynamics = yes
write_parameters = no
write_warnings = yes
"""
    path.write_text(content, encoding="utf-8")


def main() -> None:
    metadata, vector, inverse = load_likelihood(
        EXPERIMENT / "data/v1.0/dr6_data_cmbonly.fits"
    )
    lowz = LowZLikelihood()
    class_binary = WORKSPACE / "repositories/AxiCLASS/class"
    baseline = json.loads(
        (EXPERIMENT / "results/ede_candidate_fixed_points.json").read_text()
    )["models"]["ede_pact_lbs_map"]
    w_values = [-0.99, -0.995, -0.999]
    gamma_values = [0.0, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]
    rows: list[dict] = []
    failures: list[dict] = []
    omega_m = (OMEGA_B + OMEGA_IDM + MNU / 93.14) / (H0 / 100.0) ** 2

    with tempfile.TemporaryDirectory(
        prefix="ede_dark_drag_", dir=EXPERIMENT / "results"
    ) as temporary:
        temp = Path(temporary)
        count = len(w_values) * len(gamma_values)
        index = 0
        for w0 in w_values:
            for gamma in gamma_values:
                index += 1
                root = temp / f"model_{index}_"
                ini = temp / f"model_{index}.ini"
                write_ini(ini, root, w0, gamma)
                try:
                    subprocess.run(
                        [str(class_binary), str(ini)],
                        cwd=WORKSPACE,
                        check=True,
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.PIPE,
                        text=True,
                    )
                    act = profile_chi2(
                        metadata,
                        vector,
                        inverse,
                        load_class_spectra(Path(str(root) + "_cl_lensed.dat")),
                    )
                    rd = rd_from_outputs(root)
                    lowz_chi2 = lowz.chi2(omega_m, H0 * rd, w0)
                    sigma8 = sigma8_from_pk(Path(str(root) + "_pk.dat"))
                    s8 = sigma8 * math.sqrt(omega_m / 0.3)
                    reduced = (
                        act["chi2"]
                        + lowz_chi2
                        - lowz.reference_minimum
                        + BBN_CHI2
                    )
                    growth_chi2 = ((s8 - GROWTH_S8) / GROWTH_SIGMA) ** 2
                    rows.append(
                        {
                            "w0": w0,
                            "Gamma_DMDE": gamma,
                            "DMDE_interaction_Mpc_minus_3": gamma
                            * (H0 / C_KM_S) ** 3,
                            "Omega_m": omega_m,
                            "rd_mpc": rd,
                            "H0_rd_km_s": H0 * rd,
                            "sigma8": sigma8,
                            "S8": s8,
                            "act_chi2": act["chi2"],
                            "lowz_delta_chi2": lowz_chi2
                            - lowz.reference_minimum,
                            "bbn_chi2": BBN_CHI2,
                            "reduced_joint_offset": reduced,
                            "delta_reduced_chi2_vs_ede_lambda": reduced
                            - baseline["reduced_joint_offset"],
                            "growth_residual_sigma_vs_linear_ACTxDESI": abs(
                                s8 - GROWTH_S8
                            )
                            / GROWTH_SIGMA,
                            "growth_chi2_vs_linear_ACTxDESI": growth_chi2,
                            "screen_chi2_including_linear_growth": reduced
                            + growth_chi2,
                        }
                    )
                except subprocess.CalledProcessError as error:
                    failures.append(
                        {
                            "w0": w0,
                            "Gamma_DMDE": gamma,
                            "stderr_tail": error.stderr[-2000:],
                        }
                    )
                print(f"{index}/{count} w0={w0} Gamma={gamma}", flush=True)

    if not rows:
        raise RuntimeError("all dark-drag scan points failed")
    best_reduced = min(rows, key=lambda row: row["reduced_joint_offset"])
    best_growth = min(
        rows, key=lambda row: row["screen_chi2_including_linear_growth"]
    )
    csv_path = EXPERIMENT / "results/ede_dark_drag_scan.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    payload = {
        "axiCLASS_commit": subprocess.check_output(
            [
                "git",
                "-C",
                str(WORKSPACE / "repositories/AxiCLASS"),
                "rev-parse",
                "HEAD",
            ],
            text=True,
        ).strip(),
        "fixed_ede_point": "Poulin et al. arXiv:2505.08051v2 Table 1 P-ACT-LBS no-SH0ES MAP",
        "shoes_used": False,
        "mapping_validated_by": "results/dmde_mapping_validation.json",
        "rows": rows,
        "failures": failures,
        "best_act_bao_sn_bbn": best_reduced,
        "best_screen_including_linear_growth": best_growth,
        "parameter_count_note": "Standard EDE3+DMDE2 has five extra parameters vs flat LCDM; fixed-shape EDE+DMDE still adds Gamma and w0 unless w0 is theory-fixed.",
        "not_a_global_fit": True,
    }
    output = EXPERIMENT / "results/ede_dark_drag_scan.json"
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
