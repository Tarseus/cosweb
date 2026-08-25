#!/usr/bin/env python3
"""Run the official unWISExLens single-point test with a SciPy compatibility shim."""

from __future__ import annotations

import argparse
import inspect
import os
from pathlib import Path


WORKSPACE = Path(__file__).resolve().parents[2]
EXPERIMENT = Path(__file__).resolve().parent
REPOSITORY = WORKSPACE / "repositories/unWISExLens_lklh"
CACHE = EXPERIMENT / "results/unwise_smoke_cache"
XDG_CONFIG = CACHE / "xdg_config"
XDG_CACHE = CACHE / "xdg_cache"
MATPLOTLIB_CACHE = CACHE / "matplotlib"
for directory in (XDG_CONFIG, XDG_CACHE, MATPLOTLIB_CACHE):
    directory.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("XDG_CONFIG_HOME", str(XDG_CONFIG))
os.environ.setdefault("XDG_CACHE_HOME", str(XDG_CACHE))
os.environ.setdefault("MPLCONFIGDIR", str(MATPLOTLIB_CACHE))

# scipy.integrate.cumtrapz was removed after a long deprecation. The pinned
# likelihood only needs its identically behaving replacement.
import scipy.integrate as integrate

if not hasattr(integrate, "cumtrapz"):
    integrate.cumtrapz = integrate.cumulative_trapezoid

from cobaya.run import run
from cobaya.yaml import yaml_load_file


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repository", type=Path, default=REPOSITORY)
    parser.add_argument("--data-base", type=Path)
    parser.add_argument("--output", default="unwise_official_point")
    args = parser.parse_args()

    repository = args.repository.resolve()
    info = yaml_load_file(str(repository / "test_unWISExLens_lklh.yaml"))
    camb_args = info["theory"]["camb"]["extra_args"]
    import camb

    set_for_lmax_args = inspect.signature(camb.CAMBparams.set_for_lmax).parameters
    if (
        "lens_margin" not in set_for_lmax_args
        and "lens_margin" in camb_args
        and "lens_output_margin" not in camb_args
    ):
        camb_args["lens_output_margin"] = camb_args.pop("lens_margin")
    if args.data_base is not None:
        import unWISExLens_lklh

        path_key = (
            "data_base_path"
            if hasattr(unWISExLens_lklh, "__data_version__")
            else "path"
        )
        data_base = str(args.data_base.resolve())
        info["theory"]["unWISExLens_lklh.unWISExLensTheory"] = {
            path_key: data_base
        }
        info["likelihood"]["unWISExLens_lklh.ThreeXTwoACTPlanck"] = {
            path_key: data_base
        }
    info["output"] = str(EXPERIMENT / f"results/{args.output}")
    run(info, force=True)


if __name__ == "__main__":
    main()
