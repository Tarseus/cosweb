#!/usr/bin/env python3
"""Cross-check the linear AxiCLASS ingredients needed by the unWISE likelihood.

The official likelihood is CAMB-only.  This script validates a deliberately
small adapter path before any EDE inference: AxiCLASS supplies the two auto
spectra and, for one adiabatic scalar mode, the signed cross spectrum is the
geometric mean of those perfectly correlated linear transfer functions.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import camb
import numpy as np
from classy import Class
from scipy.interpolate import RectBivariateSpline


EXPERIMENT = Path(__file__).resolve().parent
DEFAULT_OUTPUT = EXPERIMENT / "results/axiclass_unwise_spectra_validation.json"
AXICLASS_COMMIT = "ae9609e1f96ddebbb6cc8a46de94512514c68781"


def class_interpolator(z: np.ndarray, k: np.ndarray, pk_kz: np.ndarray):
    """Return a P(z,k) callable from CLASS' P[k,z] arrays."""
    z_order = np.argsort(z)
    k_order = np.argsort(k)
    spline = RectBivariateSpline(
        z[z_order], np.log(k[k_order]), pk_kz[np.ix_(k_order, z_order)].T
    )
    return lambda z_eval, k_eval: spline(z_eval, np.log(k_eval), grid=True)


def error_summary(candidate: np.ndarray, reference: np.ndarray) -> dict[str, float]:
    fractional = candidate / reference - 1.0
    return {
        "rms_relative_difference_percent": float(
            100.0 * np.sqrt(np.mean(fractional**2))
        ),
        "max_relative_difference_percent": float(
            100.0 * np.max(np.abs(fractional))
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()

    point = {
        "H0": 67.0,
        "ombh2": 0.02242,
        "omch2": 0.1193535,
        "mnu": 0.06,
        "nnu": 3.046,
        "As": 2.15086e-9,
        "ns": 0.9665,
    }
    z_eval = np.asarray([0.0, 0.25, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0])
    k_eval = np.geomspace(1.0e-3, 0.5, 80)

    camb_pars = camb.CAMBparams()
    camb_pars.set_cosmology(
        H0=point["H0"],
        ombh2=point["ombh2"],
        omch2=point["omch2"],
        mnu=point["mnu"],
        nnu=point["nnu"],
        num_massive_neutrinos=1,
    )
    camb_pars.InitPower.set_params(As=point["As"], ns=point["ns"])
    camb_pars.set_matter_power(redshifts=z_eval[::-1], kmax=0.7)
    camb_pars.NonLinear = camb.model.NonLinear_none
    camb_results = camb.get_results(camb_pars)
    camb_interpolators = {
        name: camb_results.get_matter_power_interpolator(
            nonlinear=False,
            hubble_units=False,
            k_hunit=False,
            var1=pair[0],
            var2=pair[1],
            extrap_kmax=0.7,
        )
        for name, pair in {
            "delta_nonu": ("delta_nonu", "delta_nonu"),
            "Weyl": ("Weyl", "Weyl"),
            "Weyl_delta_nonu": ("Weyl", "delta_nonu"),
        }.items()
    }

    axiclass = Class()
    axiclass.set(
        {
            "H0": point["H0"],
            "omega_b": point["ombh2"],
            "omega_cdm": point["omch2"],
            # One 0.06 eV massive neutrino in the standard CLASS convention.
            "N_ur": 2.0328,
            "N_ncdm": 1,
            "m_ncdm": point["mnu"],
            "T_ncdm": 0.71611,
            "A_s": point["As"],
            "n_s": point["ns"],
            "output": "mPk,mTk",
            "P_k_max_1/Mpc": 0.7,
            "z_max_pk": 3.2,
        }
    )
    axiclass.compute()
    pcb, k_cb, z_cb = axiclass.get_pk_and_k_and_z(
        nonlinear=False, only_clustering_species=True, h_units=False
    )
    pww, k_w, z_w = axiclass.get_Weyl_pk_and_k_and_z(
        nonlinear=False, h_units=False
    )
    class_pcb = class_interpolator(z_cb, k_cb, pcb)(z_eval, k_eval)
    class_pww = class_interpolator(z_w, k_w, pww)(z_eval, k_eval)
    # For one adiabatic scalar mode the two linear fields have correlation
    # coefficient -1 in the conventions used by CAMB/unWISE.
    class_pwc = -np.sqrt(class_pww * class_pcb)

    camb_pcb = camb_interpolators["delta_nonu"].P(z_eval, k_eval, grid=True)
    camb_pww = camb_interpolators["Weyl"].P(z_eval, k_eval, grid=True)
    camb_pwc = camb_interpolators["Weyl_delta_nonu"].P(
        z_eval, k_eval, grid=True
    )

    class_background = axiclass.get_background()
    background_order = np.argsort(class_background["z"])
    background_z = class_background["z"][background_order]
    class_h = np.interp(
        z_eval, background_z, class_background["H [1/Mpc]"][background_order]
    )
    class_chi = np.interp(
        z_eval, background_z, class_background["comov. dist."][background_order]
    )
    camb_h = camb_results.h_of_z(z_eval)
    camb_chi = camb_results.comoving_radial_distance(z_eval)

    recombination = axiclass.get_current_derived_parameters(["z_rec"])
    result = {
        "purpose": "AxiCLASS-to-unWISE linear adapter validation at LCDM",
        "axiclass_commit": AXICLASS_COMMIT,
        "adapter_patch": "python/classy.pyx uses d_tot in get_Weyl_pk_and_k_and_z",
        "camb_version": camb.__version__,
        "point": point,
        "comparison_domain": {
            "z": z_eval.tolist(),
            "k_1_Mpc": [float(k_eval.min()), float(k_eval.max())],
            "n_k": int(k_eval.size),
        },
        "background": {
            "H": error_summary(class_h, camb_h),
            # chi(0)=0 is exact and excluded from a relative comparison.
            "chi": error_summary(class_chi[1:], camb_chi[1:]),
            "z_rec_axiclass": float(recombination["z_rec"]),
        },
        "linear_power": {
            "delta_nonu_delta_nonu": error_summary(class_pcb, camb_pcb),
            "Weyl_Weyl": error_summary(class_pww, camb_pww),
            "Weyl_delta_nonu": error_summary(class_pwc, camb_pwc),
            "camb_cross_correlation_coefficient": {
                "min": float(np.min(camb_pwc / np.sqrt(camb_pww * camb_pcb))),
                "max": float(np.max(camb_pwc / np.sqrt(camb_pww * camb_pcb))),
            },
        },
        "gates": {
            "background_max_percent": 0.1,
            "linear_power_max_percent": 1.0,
        },
    }
    result["gates"]["background_pass"] = bool(
        max(
            result["background"]["H"]["max_relative_difference_percent"],
            result["background"]["chi"]["max_relative_difference_percent"],
        )
        < result["gates"]["background_max_percent"]
    )
    result["gates"]["linear_power_pass"] = bool(
        max(
            spectrum["max_relative_difference_percent"]
            for spectrum in result["linear_power"].values()
            if "max_relative_difference_percent" in spectrum
        )
        < result["gates"]["linear_power_max_percent"]
    )
    result["gates"]["pass"] = bool(
        result["gates"]["background_pass"]
        and result["gates"]["linear_power_pass"]
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    axiclass.struct_cleanup()
    axiclass.empty()


if __name__ == "__main__":
    main()
