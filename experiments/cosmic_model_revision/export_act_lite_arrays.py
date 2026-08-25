#!/usr/bin/env python3
"""Export the reduced ACT CMB-lite SACC payload for the joint Py3.11 fit."""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np


WORKSPACE = Path(__file__).resolve().parents[2]
if str(WORKSPACE) not in sys.path:
    sys.path.insert(0, str(WORKSPACE))

from experiments.cosmic_model_revision.evaluate_act_lite import load_likelihood


def main() -> None:
    experiment = Path(__file__).resolve().parent
    metadata, vector, inverse = load_likelihood(
        experiment / "data/v1.0/dr6_data_cmbonly.fits"
    )
    arrays: dict[str, np.ndarray] = {
        "data_vector": vector,
        "inverse_covariance": inverse,
        "n_blocks": np.asarray(len(metadata)),
    }
    for index, item in enumerate(metadata):
        arrays[f"polarization_{index}"] = np.asarray(item["polarization"])
        arrays[f"indices_{index}"] = item["indices"]
        arrays[f"window_ell_{index}"] = item["window_ell"]
        arrays[f"window_{index}"] = item["window"]
    output = experiment / "data/v1.0/act_dr6_cmb_lite_ell600_6500.npz"
    np.savez_compressed(output, **arrays)
    print(output)


if __name__ == "__main__":
    main()
