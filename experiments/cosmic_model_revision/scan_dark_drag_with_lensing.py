#!/usr/bin/env python3
"""One-dimensional Gamma screen including the official ACT+Planck lens likelihood."""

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

from experiments.cosmic_model_revision.evaluate_act_lensing import (
    LIKE_REPO,
    class_cmb_cls,
    class_convergence_cl,
    lenslike,
)
from experiments.cosmic_model_revision.evaluate_act_lite import (
    load_class_spectra,
    load_likelihood,
    profile_chi2,
)
from experiments.cosmic_model_revision.evaluate_ede_candidate import sigma8_from_pk
from experiments.cosmic_model_revision.scan_ede_dark_drag import (
    BBN_CHI2,
    GROWTH_S8,
    GROWTH_SIGMA,
    H0,
    MNU,
    OMEGA_B,
    OMEGA_IDM,
    write_ini,
)
from experiments.cosmic_model_revision.scan_varying_me import LowZLikelihood, rd_from_outputs


W0 = -0.999


def main() -> None:
    metadata, vector, inverse = load_likelihood(
        EXPERIMENT / "data/v1.0/dr6_data_cmbonly.fits"
    )
    lens_data = lenslike.load_data(
        "actplanck_baseline",
        ddir=str(LIKE_REPO / "act_dr6_lenslike/data/v1.2"),
        lens_only=False,
        like_corrections=True,
    )
    lowz = LowZLikelihood()
    class_binary = WORKSPACE / "repositories/AxiCLASS/class"
    gamma_values = [0.0, 0.2, 0.4, 0.55, 0.6, 0.65, 0.7, 0.8, 1.0, 1.2]
    omega_m = (OMEGA_B + OMEGA_IDM + MNU / 93.14) / (H0 / 100.0) ** 2
    rows = []

    with tempfile.TemporaryDirectory(
        prefix="dark_drag_lensing_", dir=EXPERIMENT / "results"
    ) as temporary:
        temp = Path(temporary)
        for index, gamma in enumerate(gamma_values):
            root = temp / f"model_{index}_"
            ini = temp / f"model_{index}.ini"
            write_ini(ini, root, W0, gamma)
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
            ell_kk, cl_kk = class_convergence_cl(Path(str(root) + "_cl.dat"))
            ell_cmb, tt, ee, te, bb = class_cmb_cls(
                Path(str(root) + "_cl_lensed.dat")
            )
            lens_chi2 = -2.0 * lenslike.generic_lnlike(
                lens_data, ell_kk, cl_kk, ell_cmb, tt, ee, te, bb
            )
            rd = rd_from_outputs(root)
            lowz_delta = lowz.chi2(omega_m, H0 * rd, W0) - lowz.reference_minimum
            sigma8 = sigma8_from_pk(Path(str(root) + "_pk.dat"))
            s8 = sigma8 * math.sqrt(omega_m / 0.3)
            growth_chi2 = ((s8 - GROWTH_S8) / GROWTH_SIGMA) ** 2
            strict = act["chi2"] + lowz_delta + BBN_CHI2 + lens_chi2
            rows.append(
                {
                    "w0": W0,
                    "Gamma_DMDE": gamma,
                    "rd_mpc": rd,
                    "H0_rd_km_s": H0 * rd,
                    "sigma8": sigma8,
                    "S8": s8,
                    "act_primary_chi2": act["chi2"],
                    "lowz_delta_chi2": lowz_delta,
                    "bbn_chi2": BBN_CHI2,
                    "actplanck_lensing_chi2": float(lens_chi2),
                    "strict_public_joint_offset": float(strict),
                    "linear_growth_proxy_chi2": growth_chi2,
                    "joint_plus_growth_proxy": float(strict + growth_chi2),
                }
            )
            print(f"{index + 1}/{len(gamma_values)} Gamma={gamma}", flush=True)

    strict_zero = rows[0]["strict_public_joint_offset"]
    proxy_zero = rows[0]["joint_plus_growth_proxy"]
    for row in rows:
        row["delta_strict_vs_Gamma0"] = row["strict_public_joint_offset"] - strict_zero
        row["delta_proxy_vs_Gamma0"] = row["joint_plus_growth_proxy"] - proxy_zero
    with (EXPERIMENT / "results/dark_drag_lensing_scan.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    payload = {
        "w0": W0,
        "rows": rows,
        "best_strict_public_likelihood": min(
            rows, key=lambda row: row["strict_public_joint_offset"]
        ),
        "best_with_linear_growth_proxy": min(
            rows, key=lambda row: row["joint_plus_growth_proxy"]
        ),
        "growth_proxy_is_not_model_consistent_likelihood": True,
        "shoes_used": False,
    }
    (EXPERIMENT / "results/dark_drag_lensing_scan.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
