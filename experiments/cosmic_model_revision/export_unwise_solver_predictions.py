#!/usr/bin/env python3
"""Export matched CAMB/AxiCLASS unWISE bandpower predictions for validation."""

from __future__ import annotations

import argparse
import json

import numpy as np
from cobaya.model import get_model

from experiments.cosmic_model_revision.run_unwise_solver_point import (
    EXPERIMENT,
    REPOSITORY,
    apply_profile_cosmology,
    build_info,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--solver", choices=("camb", "axiclass"), required=True)
    parser.add_argument(
        "--cosmology",
        choices=("test", "lcdm_profile", "ede_profile"),
        default="test",
    )
    parser.add_argument(
        "--likelihood", choices=("xcorr", "three_x_two"), default="xcorr"
    )
    args = parser.parse_args()

    info = build_info(
        args.solver,
        (REPOSITORY / "data/v1.0").resolve(),
        (EXPERIMENT / "results/unused_prediction_export").resolve(),
        likelihood=args.likelihood,
    )
    info.pop("sampler")
    info.pop("output")
    if args.cosmology != "test" and args.solver != "axiclass":
        parser.error("profile cosmologies currently use the validated AxiCLASS path")
    info = apply_profile_cosmology(info, args.cosmology)

    with get_model(info) as model:
        posterior = model.logposterior({})
        likelihood = next(iter(model.likelihood.values()))
        values = model.parameterization.constant_params()

        bias = [values[f"b_{sample}"] for sample in likelihood.samples]
        shot_noise = [
            10 ** values[f"log10SN_{sample}"] for sample in likelihood.samples
        ]
        magnification = [
            values[f"s_{sample}"] for sample in likelihood.samples
        ]
        pca = [
            np.asarray(
                [
                    values[f"{sample}_pca_{index}"]
                    for index in range(likelihood._n_pca[sample])
                ]
            )
            for sample in likelihood.samples
        ]
        gg, kg = likelihood.provider.get_cls(
            ell=likelihood._ell_vals,
            bias=bias,
            s_mag=magnification,
            pca_coeff=pca,
            cleft_coeff=None,
            samples=[sample.split("_")[0] for sample in likelihood.samples],
            do_dndz_pca=likelihood.do_pca_dndz_marg,
            **likelihood.theory_eval_kwargs,
        )

        predictions = {}
        for index, sample in enumerate(likelihood.samples):
            gg_input_ell = likelihood._binning_function_gg[index].get_input_ells()
            kg_input_ell = likelihood._binning_function_kg[index].get_input_ells()
            binned_gg = likelihood._binning_function_gg[index](
                np.interp(gg_input_ell, likelihood._ell_vals, gg[index])
                * likelihood._pixwin_correction_gg[gg_input_ell],
                white_noise=shot_noise[index],
            )[likelihood._ell_conds[index][0]]
            binned_kg = likelihood._binning_function_kg[index](
                np.interp(kg_input_ell, likelihood._ell_vals, kg[index])
                * likelihood._pixwin_correction_kg[kg_input_ell]
            )[likelihood._ell_conds[index][1]]
            predictions[sample] = {
                "gg": np.asarray(binned_gg).tolist(),
                "kg": np.asarray(binned_kg).tolist(),
            }

        if likelihood.include_lensing_auto_spectrum:
            cls = likelihood.provider.get_Cl(ell_factor=False, units="FIRASmuK2")
            all_ells = cls["ell"]
            clkk = cls["pp"] * (all_ells * (all_ells + 1.0)) ** 2 / 4.0
            for index, sample in enumerate(
                likelihood.lensing_auto_spectrum_samples
            ):
                input_ells = likelihood._binning_function_kk[index].get_input_ells()
                clkk_to_bin = np.zeros_like(input_ells, dtype=float)
                selected = np.where(
                    np.isclose(input_ells[:, None], all_ells[None, :])
                )
                clkk_to_bin[selected[0]] = clkk[selected[1]]
                binned_kk = likelihood._binning_function_kk[index](clkk_to_bin)[
                    likelihood._ell_conds_kk[index]
                ]
                predictions[f"{sample}_lensing_auto"] = {
                    "kk": np.asarray(binned_kk).tolist()
                }

        result = {
            "solver": args.solver,
            "cosmology": args.cosmology,
            "likelihood": args.likelihood,
            "logposterior": float(posterior.logpost),
            "loglikes": np.asarray(posterior.loglikes).tolist(),
            "predictions": predictions,
        }

    suffix = "" if args.cosmology == "test" else f"_{args.cosmology}"
    likelihood_suffix = "" if args.likelihood == "xcorr" else "_three_x_two"
    output = (
        EXPERIMENT
        / f"results/unwise_{args.solver}{suffix}{likelihood_suffix}_linear_predictions.json"
    )
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
