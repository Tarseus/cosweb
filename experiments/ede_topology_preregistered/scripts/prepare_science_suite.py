#!/usr/bin/env python3
"""Materialize the frozen 128^3 matched-phase IC and SWIFT configurations."""

from __future__ import annotations

import json
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parents[1]
ROOT = EXPERIMENT.parents[1]
DESIGN = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())

COSMOLOGIES = {
    "lcdm": {
        "H0": 68.21,
        "h": 0.6821,
        "Omega_m": 0.3027445968798802,
        "Omega_b": 0.0483600141262825,
        "Omega_particle": 0.3013600141262825,
        "Omega_cdm": 0.253,
        "Omega_lambda": 0.6971777135755639,
        "A_s": 2.216e-9,
        "n_s": 0.9686,
        "ede": "",
    },
    "ede": {
        "H0": 72.19,
        "h": 0.7219,
        "Omega_m": 0.2950682981199947,
        "Omega_b": 0.0432321772662800,
        "Omega_particle": 0.2938321772662800,
        "Omega_cdm": 0.2506,
        "Omega_lambda": 0.7048623425976572,
        "A_s": 2.215e-9,
        "n_s": 0.9889,
        "ede": "fraction_axion_ac = 0.122\nlog10_axion_ac  = -3.562\ntheta_i         = 2.83\n",
    },
    "shifted_lcdm": {
        "H0": 72.19,
        "h": 0.7219,
        "Omega_m": 0.2950682981199947,
        "Omega_b": 0.0432321772662800,
        "Omega_particle": 0.2938321772662800,
        "Omega_cdm": 0.2506,
        "Omega_lambda": 0.7048623425976572,
        "A_s": 2.215e-9,
        "n_s": 0.9889,
        "ede": "",
    },
}


IC_TEMPLATE = """[setup]
GridRes         = {particle_grid}
BoxLength       = {box_length_mpc_h:.12g}
zstart          = {initial_redshift}
LPTorder        = {lpt_order}
DoBaryons       = no
DoBaryonVrel    = no
DoFixing        = no
DoInversion     = no
DoRemoveCornerModes = yes
ParticleLoad    = sc

[cosmology]
ParameterSet    = none
H0              = {H0}
Omega_m         = {Omega_m:.16g}
Omega_b         = {Omega_b:.16g}
Omega_particle  = {Omega_particle:.16g}
Omega_L         = {Omega_lambda:.16g}
A_s             = {A_s:.8g}
n_s             = {n_s}
k_p             = 0.05
Tcmb            = 2.7255
YHe             = 0.2454
N_ur            = 2.0328
m_nu1           = 0.06
m_nu2           = 0.0
m_nu3           = 0.0
w_0             = -1.0
w_a             = 0.0
ZeroRadiation   = false
transfer        = CLASS
TransferComponent = matter
ztarget         = 0.0
{ede}
[random]
generator       = NGENIC
seed            = {seed}

[execution]
NumThreads      = 28

[output]
format          = SWIFT
filename        = {ic_path}
UseLongids      = true
"""


SWIFT_TEMPLATE = """MetaData:
  run_name: ede-topology-{model}-seed-{seed}

InternalUnitSystem:
  UnitMass_in_cgs:     1.98841e43
  UnitLength_in_cgs:   3.08567758e24
  UnitVelocity_in_cgs: 1e5
  UnitCurrent_in_cgs:  1
  UnitTemp_in_cgs:     1

Cosmology:
  h:             {h}
  a_begin:       0.01
  a_end:         1.0
  Omega_cdm:     {Omega_cdm}
  Omega_b:       {Omega_b:.16g}
  Omega_lambda:  {Omega_lambda:.16g}
  T_nu_0:        1.9517578050
  N_ur:          2.0328
  N_nu:          1
  M_nu_eV:       0.06
  deg_nu:        1.0

TimeIntegration:
  dt_min: 1e-10
  dt_max: 1e-2

Gravity:
  eta:                         0.025
  MAC:                         adaptive
  theta_cr:                    0.7
  epsilon_fmm:                 0.001
  use_tree_below_softening:    0
  mesh_side_length:            {particle_grid}
  comoving_DM_softening:       {comoving_softening:.12g}
  max_physical_DM_softening:   {physical_softening:.12g}
  comoving_nu_softening:       {comoving_softening:.12g}
  max_physical_nu_softening:   {physical_softening:.12g}

Snapshots:
  basename:       snapshot
  output_list_on: 1
  output_list:    {output_list}
  compression:    4

Statistics:
  scale_factor_first: 0.01
  delta_time:         1.05

Restarts:
  onexit:      1
  stop_steps:  25
  delta_hours: 4.0

Neutrino:
  use_model_none: 1

Scheduler:
  max_top_level_cells: 16
  cell_split_size:     100

InitialConditions:
  file_name: {ic_path}
  periodic:  1
"""


def main() -> None:
    output_list = EXPERIMENT / "config/science/output_redshifts.txt"
    output_list.write_text("# Redshift\n99.0\n1.0\n0.5\n0.0\n")
    grid = int(DESIGN["particle_grid"])
    box = float(DESIGN["box_size_mpc"])
    comoving_softening = box / grid / 25.0
    physical_softening = comoving_softening / 4.0
    manifest = {"design": DESIGN, "runs": []}
    for model, cosmology in COSMOLOGIES.items():
        for seed in DESIGN["seeds"]:
            config_dir = EXPERIMENT / "config/science/generated" / model / str(seed)
            run_dir = EXPERIMENT / "runs/science" / model / str(seed)
            config_dir.mkdir(parents=True, exist_ok=True)
            run_dir.mkdir(parents=True, exist_ok=True)
            ic_path = run_dir / "initial_conditions.hdf5"
            values = {
                **DESIGN,
                **cosmology,
                "model": model,
                "seed": seed,
                "box_length_mpc_h": box * cosmology["h"],
                "ic_path": ic_path,
                "output_list": output_list,
                "comoving_softening": comoving_softening,
                "physical_softening": physical_softening,
            }
            ic_config = config_dir / "monofonic.conf"
            swift_config = config_dir / "swift.yml"
            ic_config.write_text(IC_TEMPLATE.format(**values))
            swift_config.write_text(SWIFT_TEMPLATE.format(**values))
            manifest["runs"].append(
                {
                    "model": model,
                    "seed": seed,
                    "ic_config": str(ic_config.relative_to(EXPERIMENT)),
                    "swift_config": str(swift_config.relative_to(EXPERIMENT)),
                    "run_dir": str(run_dir.relative_to(EXPERIMENT)),
                }
            )
    (EXPERIMENT / "config/science/generated_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    print(f"Prepared {len(manifest['runs'])} frozen runs")


if __name__ == "__main__":
    main()
