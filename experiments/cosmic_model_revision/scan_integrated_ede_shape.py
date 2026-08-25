#!/usr/bin/env python3
"""Small conditional shape scan around the fixed axion-EDE solution."""

from __future__ import annotations

import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from cobaya.model import get_model


WORKSPACE = Path(__file__).resolve().parents[2]
if str(WORKSPACE) not in sys.path:
    sys.path.insert(0, str(WORKSPACE))

from experiments.cosmic_model_revision.joint_fit_setup import (
    EXPERIMENT,
    build_joint_info,
    starting_point,
)


POINTS = (
    ("center", -3.549, 2.708),
    ("quadratic_optimum_check", -3.537008, 2.699133),
    ("fine_early", -3.609, 2.708),
    ("fine_late", -3.489, 2.708),
    ("fine_low_theta", -3.549, 2.608),
    ("fine_high_theta", -3.549, 2.808),
    ("fine_early_low", -3.609, 2.608),
    ("fine_early_high", -3.609, 2.808),
    ("fine_late_low", -3.489, 2.608),
    ("fine_late_high", -3.489, 2.808),
    ("earlier", -3.700, 2.708),
    ("later", -3.400, 2.708),
    ("lower_theta", -3.549, 2.400),
    ("higher_theta", -3.549, 2.950),
)


def main() -> None:
    output = EXPERIMENT / "results/integrated_joint_ede_shape_scan.json"
    cached_rows = {}
    if output.exists():
        old = json.loads(output.read_text(encoding="utf-8"))
        cached_rows = {
            (row["label"], row["log10_axion_ac"], row["theta_i"]): row
            for row in old.get("rows", [])
        }
    info, cosmology_names, _ = build_joint_info("ede3")
    parameters = starting_point("ede3")
    # This is a shape-only falsification scan: keep the validated fixed-shape
    # common/nuisance point, rather than importing an interrupted optimizer point.
    fixed = json.loads(
        (EXPERIMENT / "results/common_profile_comparison.json").read_text()
    )["models"]["fixed_shape_1pEDE"]["parameters"]
    parameters.update(
        {
            "H0": fixed["H0"],
            "omegabh2": fixed["omega_b"],
            "omegach2": fixed["omega_cdm"],
            "ln10_10_As": fixed["ln10_10_As"],
            "ns": fixed["n_s"],
            "tau_reio": fixed["tau_reio"],
            "fraction_axion_ac": fixed["f_ede"],
        }
    )
    rows = []
    started = time.time()
    with get_model(info) as model:
        names = list(model.parameterization.sampled_params())
        bounds = dict(zip(names, model.prior.bounds(0.999999)))
        cosmology_log_density = float(
            sum(-math.log(bounds[name][1] - bounds[name][0]) for name in cosmology_names)
        )
        for label, log10_ac, theta_i in POINTS:
            cache_key = (label, log10_ac, theta_i)
            if cache_key in cached_rows:
                row = {
                    key: value
                    for key, value in cached_rows[cache_key].items()
                    if key != "delta_vs_center"
                }
                row["cached"] = True
                rows.append(row)
                print(json.dumps(row), flush=True)
                continue
            point = dict(parameters)
            point.update({"log10_axion_ac": log10_ac, "theta_i": theta_i})
            tick = time.time()
            posterior = model.logposterior(point)
            objective = float(-2.0 * (posterior.logpost - cosmology_log_density))
            row = {
                "label": label,
                "log10_axion_ac": log10_ac,
                "theta_i": theta_i,
                "comparison_objective": objective,
                "finite": bool(np.isfinite(objective)),
                "seconds": time.time() - tick,
            }
            rows.append(row)
            print(json.dumps(row), flush=True)
    center = rows[0]["comparison_objective"]
    payload = {
        "scan_type": "conditional_shape_only",
        "fixed_fraction_axion_ac": parameters["fraction_axion_ac"],
        "fixed_common_and_nuisance_parameters": True,
        "rows": [row | {"delta_vs_center": row["comparison_objective"] - center} for row in rows],
        "center_is_lower_than_all_neighbors": all(
            center < row["comparison_objective"] for row in rows[1:]
        ),
        "elapsed_seconds": time.time() - started,
    }
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
