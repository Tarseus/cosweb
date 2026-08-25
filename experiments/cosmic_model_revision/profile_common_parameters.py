#!/usr/bin/env python3
"""Local common-parameter profile for flat LCDM and fixed-shape axion EDE.

Every objective call runs the pinned AxiCLASS executable and evaluates the same
public reduced likelihood.  SH0ES is deliberately absent.  Results are cached
per exact physical point so an interrupted optimization can be restarted.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy import optimize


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
from experiments.cosmic_model_revision.scan_varying_me import LowZLikelihood


AXICLASS_COMMIT = "ae9609e1f96ddebbb6cc8a46de94512514c68781"
LENSLIKE_COMMIT = "b386ddbb5821c1216c709f051c9289292f174d30"
CACHE_SCHEMA = "common-profile-v2"
MNU = 0.06
OMEGA_NU = MNU / 93.14
BBN_OMEGA_B = 0.02218
BBN_SIGMA = 0.00055
TAU_MEAN = 0.0566
TAU_SIGMA = 0.0058


COMMON_NAMES = ["H0", "omega_b", "omega_cdm", "ln10_10_As", "n_s", "tau_reio"]
SCALES = {
    "H0": 0.15,
    "omega_b": 0.00010,
    "omega_cdm": 0.00050,
    "ln10_10_As": 0.010,
    "n_s": 0.005,
    "tau_reio": 0.003,
    "f_ede": 0.003,
}
INITIAL_DIRECTIONS = {
    "H0": 1.0,
    "omega_b": -1.0,
    "omega_cdm": 1.0,
    "ln10_10_As": -1.0,
    "n_s": 1.0,
    "tau_reio": -1.0,
    "f_ede": -1.0,
}
BOUNDS = {
    "H0": (64.0, 75.0),
    "omega_b": (0.0205, 0.0245),
    "omega_cdm": (0.105, 0.145),
    "ln10_10_As": (2.85, 3.25),
    "n_s": (0.93, 1.03),
    "tau_reio": (0.035, 0.090),
    "f_ede": (0.001, 0.18),
}
STARTS = {
    "lcdm": {
        "H0": 68.43,
        "omega_b": 0.02258,
        "omega_cdm": 0.1174,
        "ln10_10_As": 3.062,
        "n_s": 0.9752,
        "tau_reio": 0.0643,
    },
    "ede": {
        "H0": 70.98,
        "omega_b": 0.02273,
        "omega_cdm": 0.1272,
        "ln10_10_As": math.log(2.150e-9 * 1e10),
        "n_s": 0.9853,
        "tau_reio": 0.0608,
        "f_ede": 0.0902,
    },
}


def parameter_names(model: str) -> list[str]:
    return COMMON_NAMES + (["f_ede"] if model == "ede" else [])


def decode(model: str, scaled: np.ndarray) -> dict[str, float]:
    start = STARTS[model]
    return {
        name: float(start[name] + SCALES[name] * value)
        for name, value in zip(parameter_names(model), scaled)
    }


def scaled_bounds(model: str) -> list[tuple[float, float]]:
    start = STARTS[model]
    return [
        (
            (BOUNDS[name][0] - start[name]) / SCALES[name],
            (BOUNDS[name][1] - start[name]) / SCALES[name],
        )
        for name in parameter_names(model)
    ]


def write_ini(
    path: Path,
    root: Path,
    model: str,
    p: dict[str, float],
    include_pk: bool = False,
    high_precision: bool = False,
) -> None:
    a_s = math.exp(p["ln10_10_As"]) / 1e10
    ede = ""
    if model == "ede":
        shooting_tolerance = 1e-4 if high_precision else 1e-3
        background_precision = "background_Nloga = 200000\n" if high_precision else ""
        ede = f"""
{background_precision}scf_potential = axion
n_axion = 3
log10_axion_ac = -3.549
fraction_axion_ac = {p['f_ede']:.15g}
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
tol_shooting_deltax = {shooting_tolerance}
tol_shooting_deltaF = {shooting_tolerance}
"""
    outputs = "tCl,pCl,lCl,mPk" if include_pk else "tCl,pCl,lCl"
    content = f"""output = {outputs}
lensing = yes
l_max_scalars = 9000
{('P_k_max_h/Mpc = 10' + chr(10) + 'z_pk = 0') if include_pk else ''}
H0 = {p['H0']:.15g}
T_cmb = 2.7255
omega_b = {p['omega_b']:.15g}
omega_cdm = {p['omega_cdm']:.15g}
Omega_k = 0
N_ur = 2.0328
N_ncdm = 1
deg_ncdm = 1
m_ncdm = {MNU}
T_ncdm = 0.71611
YHe = 0.2454
recombination = HyRec
tau_reio = {p['tau_reio']:.15g}
A_s = {a_s:.15g}
n_s = {p['n_s']:.15g}
k_pivot = 0.05
{ede}
root = {root}
overwrite_root = yes
write_parameters = no
write_warnings = yes
thermodynamics_verbose = 1
"""
    path.write_text(content, encoding="utf-8")


def parse_rd(stdout: str) -> float:
    matches = re.findall(
        r"with comoving sound horizon rs\s*=\s*([0-9.eE+-]+)\s*Mpc", stdout
    )
    if not matches:
        raise ValueError("AxiCLASS stdout did not contain the baryon-drag sound horizon")
    return float(matches[-1])


class ProfileLikelihood:
    def __init__(self, model: str, objective_high_precision: bool = False) -> None:
        self.model = model
        self.objective_high_precision = objective_high_precision
        self.class_binary = WORKSPACE / "repositories/AxiCLASS/class"
        self.cache_dir = EXPERIMENT / f"results/profile_cache/{model}"
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.metadata, self.vector, self.inverse = load_likelihood(
            EXPERIMENT / "data/v1.0/dr6_data_cmbonly.fits"
        )
        self.lowz = LowZLikelihood()
        self.lens_data = lenslike.load_data(
            "actplanck_baseline",
            ddir=str(LIKE_REPO / "act_dr6_lenslike/data/v1.2"),
            lens_only=False,
            like_corrections=True,
        )
        self.calls = 0
        self.new_calls = 0
        self.best: dict | None = None

    def cache_path(
        self, p: dict[str, float], include_pk: bool, high_precision: bool
    ) -> Path:
        identity = {
            "schema": CACHE_SCHEMA,
            "model": self.model,
            "axiclass": AXICLASS_COMMIT,
            "lenslike": LENSLIKE_COMMIT,
            "include_pk": include_pk,
            "high_precision": high_precision,
            "parameters": {name: round(p[name], 13) for name in parameter_names(self.model)},
        }
        digest = hashlib.sha256(
            json.dumps(identity, sort_keys=True).encode("utf-8")
        ).hexdigest()[:20]
        return self.cache_dir / f"{digest}.json"

    def evaluate_physical(
        self,
        p: dict[str, float],
        include_pk: bool = False,
        high_precision: bool = False,
    ) -> dict:
        cache_path = self.cache_path(p, include_pk, high_precision)
        if cache_path.exists():
            return json.loads(cache_path.read_text(encoding="utf-8"))

        self.new_calls += 1
        with tempfile.TemporaryDirectory(
            prefix=f"profile_{self.model}_", dir=EXPERIMENT / "results"
        ) as temporary:
            temp = Path(temporary)
            root = temp / "model_"
            ini = temp / "model.ini"
            write_ini(
                ini,
                root,
                self.model,
                p,
                include_pk=include_pk,
                high_precision=high_precision,
            )
            environment = os.environ.copy()
            environment["OMP_NUM_THREADS"] = "16"
            run = subprocess.run(
                [str(self.class_binary), str(ini)],
                cwd=WORKSPACE,
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                env=environment,
            )
            rd = parse_rd(run.stdout)
            lensed_path = Path(str(root) + "_cl_lensed.dat")
            cl_path = Path(str(root) + "_cl.dat")
            act = profile_chi2(
                self.metadata,
                self.vector,
                self.inverse,
                load_class_spectra(lensed_path),
            )
            ell_kk, cl_kk = class_convergence_cl(cl_path)
            ell_cmb, tt, ee, te, bb = class_cmb_cls(lensed_path)
            lens_chi2 = float(
                -2.0
                * lenslike.generic_lnlike(
                    self.lens_data, ell_kk, cl_kk, ell_cmb, tt, ee, te, bb
                )
            )
            h = p["H0"] / 100.0
            omega_m = (p["omega_b"] + p["omega_cdm"] + OMEGA_NU) / h**2
            lowz_chi2 = self.lowz.chi2(omega_m, p["H0"] * rd)
            lowz_delta = lowz_chi2 - self.lowz.reference_minimum
            bbn_chi2 = ((p["omega_b"] - BBN_OMEGA_B) / BBN_SIGMA) ** 2
            tau_chi2 = ((p["tau_reio"] - TAU_MEAN) / TAU_SIGMA) ** 2
            sigma8 = None
            s8 = None
            if include_pk:
                sigma8 = sigma8_from_pk(Path(str(root) + "_pk.dat"))
                s8 = sigma8 * math.sqrt(omega_m / 0.3)
            total = act["chi2"] + lens_chi2 + lowz_delta + bbn_chi2 + tau_chi2
            result = {
                "model": self.model,
                "parameters": p,
                "derived": {
                    "Omega_m": omega_m,
                    "rd_mpc": rd,
                    "H0_rd_km_s": p["H0"] * rd,
                    "sigma8": sigma8,
                    "S8": s8,
                },
                "chi2": {
                    "act_primary": act["chi2"],
                    "actplanck_lensing": lens_chi2,
                    "lowz_delta": lowz_delta,
                    "bbn": bbn_chi2,
                    "tau_prior": tau_chi2,
                    "total_offset": total,
                },
                "act_nuisance": {"A_act": act["A_act"], "P_act": act["P_act"]},
                "high_precision": high_precision,
            }
            cache_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
            return result

    def __call__(self, scaled: np.ndarray) -> float:
        self.calls += 1
        p = decode(self.model, scaled)
        try:
            result = self.evaluate_physical(
                p, high_precision=self.objective_high_precision
            )
            value = float(result["chi2"]["total_offset"])
        except (subprocess.CalledProcessError, ValueError, OSError) as error:
            value = 1e9
            result = {"error": str(error), "parameters": p}
        if self.best is None or value < self.best[0]:
            self.best = (value, result)
        print(
            f"call={self.calls} new={self.new_calls} model={self.model} "
            f"chi2={value:.6f} H0={p['H0']:.4f} oc={p['omega_cdm']:.6f} "
            f"ns={p['n_s']:.5f}"
            + (f" fEDE={p['f_ede']:.5f}" if self.model == "ede" else ""),
            flush=True,
        )
        return value


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("model", choices=["lcdm", "ede"])
    parser.add_argument("--maxfev", type=int, default=120)
    parser.add_argument("--xatol", type=float, default=0.04)
    parser.add_argument("--fatol", type=float, default=0.03)
    parser.add_argument("--high-precision", action="store_true")
    parser.add_argument("--restart-from-best", action="store_true")
    parser.add_argument("--simplex-scale", type=float, default=1.0)
    args = parser.parse_args()

    likelihood = ProfileLikelihood(
        args.model, objective_high_precision=args.high_precision
    )
    names = parameter_names(args.model)
    x0 = np.zeros(len(names))
    if args.restart_from_best:
        previous_path = EXPERIMENT / f"results/common_profile_{args.model}.json"
        previous = json.loads(previous_path.read_text(encoding="utf-8"))["best"][
            "parameters"
        ]
        x0 = np.asarray(
            [
                (previous[name] - STARTS[args.model][name]) / SCALES[name]
                for name in names
            ]
        )
    simplex = np.vstack(
        [
            x0,
            *[
                x0
                + args.simplex_scale
                * INITIAL_DIRECTIONS[name]
                * np.eye(len(names))[i]
                for i, name in enumerate(names)
            ],
        ]
    )
    fit = optimize.minimize(
        likelihood,
        x0,
        method="Nelder-Mead",
        bounds=scaled_bounds(args.model),
        options={
            "adaptive": True,
            "initial_simplex": simplex,
            "maxfev": args.maxfev,
            "xatol": args.xatol,
            "fatol": args.fatol,
        },
    )
    best_parameters = decode(args.model, fit.x)
    best = likelihood.evaluate_physical(
        best_parameters,
        include_pk=True,
        high_precision=args.high_precision,
    )
    high_precision = None
    if args.model == "ede" and not args.high_precision:
        high_precision = likelihood.evaluate_physical(
            best_parameters, include_pk=True, high_precision=True
        )
    payload = {
        "model": args.model,
        "fixed_shape": (
            {"log10_zc": 3.549, "theta_i": 2.708, "n_axion": 3}
            if args.model == "ede"
            else None
        ),
        "shoes_used": False,
        "common_profiled_parameters": COMMON_NAMES,
        "extra_profiled_parameters": ["f_ede"] if args.model == "ede" else [],
        "tau_prior": {
            "mean": TAU_MEAN,
            "sigma": TAU_SIGMA,
            "source": "ACT DR6 primary paper arXiv:2503.14452v2 Sroll2-equivalent prior",
        },
        "optimizer": {
            "method": "Nelder-Mead",
            "success": bool(fit.success),
            "message": str(fit.message),
            "nfev": int(fit.nfev),
            "new_solver_evaluations": likelihood.new_calls,
            "xatol_scaled": args.xatol,
            "fatol_chi2": args.fatol,
            "high_precision": args.high_precision,
            "restart_from_best": args.restart_from_best,
            "simplex_scale": args.simplex_scale,
        },
        "best": best,
        "best_high_precision_validation": high_precision,
    }
    suffix = "_high_precision" if args.high_precision else ""
    output = EXPERIMENT / f"results/common_profile_{args.model}{suffix}.json"
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
