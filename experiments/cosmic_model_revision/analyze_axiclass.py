#!/usr/bin/env python3
"""Summarize pinned AxiCLASS spectra for the minimal recombination correction."""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import numpy as np


def parameter(path: Path, name: str) -> float:
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.split("=", 1)[0].strip() == name:
            return float(line.split("=", 1)[1].split("#", 1)[0].strip())
    raise KeyError(f"{name} absent from {path}")


def thermodynamic_summary(directory: Path, stem: str) -> dict[str, float]:
    thermo = np.loadtxt(directory / f"{stem}__thermodynamics.dat")
    background = np.loadtxt(directory / f"{stem}__background.dat")
    visibility_index = int(np.argmax(thermo[:, 6]))
    drag_index = int(np.argmin(np.abs(thermo[:, 11] - 1.0)))
    z_drag = float(thermo[drag_index, 1])
    rd = float(np.interp(z_drag, background[::-1, 0], background[::-1, 7]))
    params = directory / f"{stem}__parameters.ini"
    h0 = 100.0 * parameter(params, "h")
    return {
        "h0": h0,
        "omega_b": parameter(params, "omega_b"),
        "omega_cdm": parameter(params, "omega_cdm"),
        "n_s": parameter(params, "n_s"),
        "z_recombination_visibility_peak": float(thermo[visibility_index, 1]),
        "z_drag": z_drag,
        "rd_mpc": rd,
        "h0_times_rd_km_s": h0 * rd,
    }


def main() -> None:
    experiment = Path(__file__).resolve().parent
    root = experiment.parents[1]
    directory = experiment / "results/axiclass"
    triangle = json.loads((experiment / "results/triangle_calibration.json").read_text())
    observed_product = triangle["h0_times_rd_km_s"]
    observed_sigma = triangle["h0_times_rd_sigma_km_s"]
    names = ("lcdm", "varying_me_direct", "varying_me_correlated")
    summaries = {name: thermodynamic_summary(directory, name) for name in names}

    baseline_cl = np.loadtxt(directory / "lcdm__cl_lensed.dat")
    baseline_pk = np.loadtxt(directory / "lcdm__pk.dat")
    for name in names:
        cl = np.loadtxt(directory / f"{name}__cl_lensed.dat")
        pk = np.loadtxt(directory / f"{name}__pk.dat")
        baseline_pk_at_model_k = np.interp(pk[:, 0], baseline_pk[:, 0], baseline_pk[:, 1])
        multipole_mask = (cl[:, 0] >= 30) & (cl[:, 0] <= 4000)
        linear_mask = (pk[:, 0] >= 0.01) & (pk[:, 0] <= 0.20)
        summaries[name].update(
            {
                "h0rd_residual_sigma": (
                    summaries[name]["h0_times_rd_km_s"] - observed_product
                )
                / observed_sigma,
                "tt_fractional_rms_l30_4000": float(
                    np.sqrt(
                        np.mean(
                            ((cl[multipole_mask, 1] / baseline_cl[multipole_mask, 1]) - 1.0)
                            ** 2
                        )
                    )
                ),
                "ee_fractional_rms_l30_4000": float(
                    np.sqrt(
                        np.mean(
                            ((cl[multipole_mask, 2] / baseline_cl[multipole_mask, 2]) - 1.0)
                            ** 2
                        )
                    )
                ),
                "pk_fractional_rms_k0p01_0p2": float(
                    np.sqrt(
                        np.mean(
                            ((pk[linear_mask, 1] / baseline_pk_at_model_k[linear_mask]) - 1.0)
                            ** 2
                        )
                    )
                ),
            }
        )

    commit = subprocess.check_output(
        ["git", "-C", str(root / "repositories/AxiCLASS"), "rev-parse", "HEAD"],
        text=True,
    ).strip()
    result = {
        "axiclass_commit": commit,
        "observed_h0_times_rd_km_s": observed_product,
        "observed_h0_times_rd_sigma_km_s": observed_sigma,
        "models": summaries,
        "interpretation": (
            "Spectral forward calculation only; residual spectra are not a CMB likelihood. "
            "The correlated varying-me point follows the published ACT+DESI degeneracy direction."
        ),
    }
    (experiment / "results/axiclass_comparison.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )

    os.environ.setdefault("MPLCONFIGDIR", str(experiment / "results/.matplotlib"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 1, figsize=(8.0, 9.0), sharex=False)
    colors = {"varying_me_direct": "#d97706", "varying_me_correlated": "#b91c1c"}
    labels = {"varying_me_direct": "vary $m_e$ only", "varying_me_correlated": "correlated correction"}
    for name in names[1:]:
        cl = np.loadtxt(directory / f"{name}__cl_lensed.dat")
        pk = np.loadtxt(directory / f"{name}__pk.dat")
        baseline_pk_at_model_k = np.interp(pk[:, 0], baseline_pk[:, 0], baseline_pk[:, 1])
        axes[0].plot(cl[:, 0], 100 * (cl[:, 1] / baseline_cl[:, 1] - 1), color=colors[name], label=labels[name])
        axes[1].plot(cl[:, 0], 100 * (cl[:, 2] / baseline_cl[:, 2] - 1), color=colors[name])
        axes[2].semilogx(pk[:, 0], 100 * (pk[:, 1] / baseline_pk_at_model_k - 1), color=colors[name])
    axes[0].set(xlim=(30, 4000), ylabel=r"$\Delta TT/TT$ [%]")
    axes[1].set(xlim=(30, 4000), ylabel=r"$\Delta EE/EE$ [%]", xlabel=r"multipole $\ell$")
    axes[2].set(xlim=(0.001, 1.0), ylabel=r"$\Delta P/P$ [%]", xlabel=r"$k$ [$h$ Mpc$^{-1}$]")
    for ax in axes:
        ax.axhline(0, color="black", lw=0.8)
        ax.grid(alpha=0.25)
    axes[0].legend()
    fig.tight_layout()
    fig.savefig(experiment / "results/axiclass_spectral_residuals.png", dpi=180)
    plt.close(fig)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
