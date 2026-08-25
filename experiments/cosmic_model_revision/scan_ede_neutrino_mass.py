#!/usr/bin/env python3
"""Screen whether allowed neutrino mass can compensate EDE structure growth.

The scan holds the total physical matter density fixed by replacing CDM with
massive neutrinos.  This isolates free-streaming suppression from the low-z
geometry.  It is a fixed-point screen, not a joint posterior.
"""

from __future__ import annotations

import csv
import json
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


BASE_MNU = 0.06
BASE_OMEGA_CDM = 0.1272
H0 = 70.98
OMEGA_B = 0.02273
BBN_CHI2 = ((OMEGA_B - 0.02218) / 0.00055) ** 2


def write_ini(path: Path, root: Path, mnu: float) -> float:
    omega_cdm = BASE_OMEGA_CDM - (mnu - BASE_MNU) / 93.14
    content = f"""output = tCl,pCl,lCl,mPk
lensing = yes
l_max_scalars = 9000
P_k_max_h/Mpc = 10
z_pk = 0
H0 = {H0}
T_cmb = 2.7255
omega_b = {OMEGA_B}
omega_cdm = {omega_cdm:.12g}
Omega_k = 0
N_ur = 2.0328
N_ncdm = 1
deg_ncdm = 1
m_ncdm = {mnu:.12g}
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
root = {root}
overwrite_root = yes
write_background = yes
write_thermodynamics = yes
write_parameters = no
write_warnings = yes
"""
    path.write_text(content, encoding="utf-8")
    return omega_cdm


def main() -> None:
    metadata, vector, inverse = load_likelihood(
        EXPERIMENT / "data/v1.0/dr6_data_cmbonly.fits"
    )
    lowz = LowZLikelihood()
    class_binary = WORKSPACE / "repositories/AxiCLASS/class"
    masses = [0.06, 0.077, 0.09, 0.10]
    rows = []
    with tempfile.TemporaryDirectory(
        prefix="ede_mnu_", dir=EXPERIMENT / "results"
    ) as temporary:
        temp = Path(temporary)
        for index, mnu in enumerate(masses):
            root = temp / f"model_{index}_"
            ini = temp / f"model_{index}.ini"
            omega_cdm = write_ini(ini, root, mnu)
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
            omega_m = (OMEGA_B + omega_cdm + mnu / 93.14) / (H0 / 100.0) ** 2
            lowz_chi2 = lowz.chi2(omega_m, H0 * rd)
            sigma8 = sigma8_from_pk(Path(str(root) + "_pk.dat"))
            s8 = sigma8 * np.sqrt(omega_m / 0.3)
            rows.append(
                {
                    "sum_mnu_ev": mnu,
                    "omega_cdm": omega_cdm,
                    "Omega_m": omega_m,
                    "rd_mpc": rd,
                    "H0_rd_km_s": H0 * rd,
                    "sigma8": sigma8,
                    "S8": s8,
                    "act_chi2": act["chi2"],
                    "lowz_delta_chi2": lowz_chi2 - lowz.reference_minimum,
                    "bbn_chi2": BBN_CHI2,
                    "growth_residual_sigma_vs_linear_ACTxDESI": abs(s8 - 0.765)
                    / 0.032,
                }
            )
            print(f"{index + 1}/{len(masses)} sum_mnu={mnu:.3f} eV", flush=True)

    baseline = rows[0]
    for row in rows:
        row["delta_reduced_chi2_vs_0p06"] = (
            row["act_chi2"]
            + row["lowz_delta_chi2"]
            - baseline["act_chi2"]
            - baseline["lowz_delta_chi2"]
        )
    csv_path = EXPERIMENT / "results/ede_neutrino_mass_scan.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    payload = {
        "rows": rows,
        "fixed_total_physical_matter": True,
        "fixed_ede_point": True,
        "shoes_used": False,
        "current_PACT_DESI_DR2_95pct_upper_eV": 0.077,
        "upper_limit_source": "Garcia-Quintero et al. arXiv:2504.18464",
        "acceptance_target": "lower growth residual without degrading ACT+low-z chi2",
    }
    (EXPERIMENT / "results/ede_neutrino_mass_scan.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
