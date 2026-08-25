#!/usr/bin/env python3
"""Black-box audit of velocity substitutions between source surveys and CF4."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from analyze_cf4_2026_bins import C_KM_S, read_table2, sky_vectors


def summarize(rows: list[dict]) -> dict:
    d_ind = np.asarray([r["cf4_minus_individual_km_s"] for r in rows])
    has_group = np.asarray([np.isfinite(r["group_velocity_km_s"]) for r in rows])
    d_group = np.asarray([r["cf4_minus_group_km_s"] for r in rows])
    directions = sky_vectors(np.asarray([r["ra_deg"] for r in rows]), np.asarray([r["dec_deg"] for r in rows]))
    design = np.column_stack((np.ones(len(rows)), directions))
    fit = np.linalg.lstsq(design, d_ind, rcond=None)[0]
    closer_group = has_group & (np.abs(d_group) < np.abs(d_ind))
    return {
        "n": len(rows),
        "n_with_distinct_group_velocity": int(has_group.sum()),
        "median_cf4_minus_individual_km_s": float(np.median(d_ind)),
        "mad_cf4_minus_individual_km_s": float(np.median(np.abs(d_ind - np.median(d_ind)))),
        "p95_abs_cf4_minus_individual_km_s": float(np.quantile(np.abs(d_ind), 0.95)),
        "max_abs_cf4_minus_individual_km_s": float(np.max(np.abs(d_ind))),
        "fraction_within_10_km_s_of_individual": float(np.mean(np.abs(d_ind) <= 10)),
        "fraction_within_100_km_s_of_individual": float(np.mean(np.abs(d_ind) <= 100)),
        "fraction_group_closer_among_grouped": float(closer_group.sum() / has_group.sum()) if has_group.any() else None,
        "individual_residual_dipole_km_s": {"x": float(fit[1]), "y": float(fit[2]), "z": float(fit[3]), "amplitude": float(np.linalg.norm(fit[1:]))},
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cf4", type=Path, required=True)
    parser.add_argument("--sdss", type=Path, required=True)
    parser.add_argument("--sixdf", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cf4 = read_table2(args.cf4)
    by_pgc = {int(pgc): i for i, pgc in enumerate(cf4["pgc"])}
    result: dict[str, list[dict]] = {"SDSS": [], "6dFGS": []}

    with args.sdss.open() as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            c = line.split(); pgc = int(c[0])
            if pgc not in by_pgc:
                continue
            i = by_pgc[pgc]; individual = C_KM_S * float(c[24]); n_group = int(c[28]); group = C_KM_S * float(c[29]) if n_group > 1 else np.nan
            result["SDSS"].append({"survey": "SDSS", "pgc": pgc, "survey_id": c[1], "ra_deg": cf4["ra"][i], "dec_deg": cf4["dec"][i], "cf4_velocity_km_s": cf4["vcmb"][i], "individual_velocity_km_s": individual, "group_velocity_km_s": group, "cf4_minus_individual_km_s": cf4["vcmb"][i]-individual, "cf4_minus_group_km_s": cf4["vcmb"][i]-group if np.isfinite(group) else np.nan})

    names=[]; ra=[]; dec=[]; galaxy=[]; group=[]
    with gzip.open(args.sixdf, "rt") as stream:
        for line in stream:
            names.append(line[0:15].strip()); ra.append(float(line[16:25])); dec.append(float(line[26:34])); galaxy.append(float(line[35:40])); gv=float(line[41:46]); group.append(gv if gv >= 0 else np.nan)
    tree = cKDTree(sky_vectors(np.asarray(ra), np.asarray(dec)))
    chord, index = tree.query(sky_vectors(cf4["ra"], cf4["dec"]))
    separation = np.rad2deg(2*np.arcsin(np.clip(chord/2,0,1)))*3600
    for i in np.flatnonzero(separation < 1):
        j=int(index[i]); individual=galaxy[j]; gv=group[j]
        result["6dFGS"].append({"survey": "6dFGS", "pgc": int(cf4["pgc"][i]), "survey_id": names[j], "ra_deg": cf4["ra"][i], "dec_deg": cf4["dec"][i], "cf4_velocity_km_s": cf4["vcmb"][i], "individual_velocity_km_s": individual, "group_velocity_km_s": gv, "cf4_minus_individual_km_s": cf4["vcmb"][i]-individual, "cf4_minus_group_km_s": cf4["vcmb"][i]-gv if np.isfinite(gv) else np.nan})

    args.output.mkdir(parents=True, exist_ok=True)
    all_rows = result["SDSS"] + result["6dFGS"]
    with (args.output/"catalog_calibration_audit.csv").open("w", newline="") as stream:
        writer=csv.DictWriter(stream, fieldnames=list(all_rows[0])); writer.writeheader(); writer.writerows(all_rows)
    summary={survey:summarize(rows) for survey,rows in result.items()}
    (args.output/"catalog_calibration_audit.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__ == "__main__":
    main()
