#!/usr/bin/env python3
"""Build a small, reproducible raw-spectrum download manifest for CF4 targets."""

from __future__ import annotations

import argparse
import csv
import gzip
from decimal import Decimal
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from analyze_cf4_2026_bins import A_MAG, C_KM_S, background, read_table2, sky_vectors


def decode_specobjid(value: str) -> tuple[int, int, int]:
    packed = int(Decimal(value))
    return packed >> 50, ((packed >> 24) & 0x3FFF) + 50000, (packed >> 38) & 0xFFF


def read_sdss(path: Path) -> dict[int, tuple[str, str, int]]:
    result = {}
    with path.open() as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            columns = line.split()
            pgc, specobjid, listed_plate = int(columns[0]), columns[3], int(columns[4])
            plate, mjd, fiber = decode_specobjid(specobjid)
            if plate != listed_plate:
                raise ValueError(f"specObjID plate mismatch for PGC {pgc}: {plate} != {listed_plate}")
            result[pgc] = (columns[1], specobjid, mjd << 12 | fiber)
    return result


def read_sixdf(path: Path) -> tuple[list[str], np.ndarray, np.ndarray]:
    names, ra, dec = [], [], []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for line in stream:
            names.append(line[0:15].strip())
            ra.append(float(line[16:25]))
            dec.append(float(line[26:34]))
    return names, np.asarray(ra), np.asarray(dec)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cf4", type=Path, required=True)
    parser.add_argument("--sdss", type=Path, required=True)
    parser.add_argument("--sixdf", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--per-survey", type=int, default=10)
    args = parser.parse_args()

    data = read_table2(args.cf4)
    z = np.clip(data["vcmb"] / C_KM_S, 0, None)
    dc, k = background(z)
    radius = 0.6766 * dc
    error = np.sqrt((k * A_MAG * data["edm"]) ** 2 + 100.0**2)
    eligible = np.isfinite(error + radius + data["ra"] + data["dec"])
    eligible &= (data["vcmb"] > 4000) & (data["edm"] > 0) & (radius >= 120) & (radius < 160)

    sdss = read_sdss(args.sdss)
    sixdf_names, sixdf_ra, sixdf_dec = read_sixdf(args.sixdf)
    tree = cKDTree(sky_vectors(sixdf_ra, sixdf_dec))
    chord, sixdf_index = tree.query(sky_vectors(data["ra"], data["dec"]))
    separation = np.rad2deg(2 * np.arcsin(np.clip(chord / 2, 0, 1))) * 3600

    rows = []
    for survey in ("SDSS", "6dFGS"):
        candidates = []
        for i in np.flatnonzero(eligible):
            pgc = int(data["pgc"][i])
            if survey == "SDSS" and pgc not in sdss:
                continue
            if survey == "6dFGS" and separation[i] >= 1.0:
                continue
            candidates.append(i)
        candidates.sort(key=lambda i: error[i])
        for i in candidates[: args.per_survey]:
            pgc = int(data["pgc"][i])
            row = {
                "survey": survey, "pgc": pgc, "ra_deg": data["ra"][i], "dec_deg": data["dec"][i],
                "vcmb_km_s": data["vcmb"][i], "radius_hinv_mpc": radius[i], "edm_mag": data["edm"][i],
                "velocity_error_km_s": error[i], "survey_id": "", "plate": "", "mjd": "", "fiber": "",
                "download_url": "",
            }
            if survey == "SDSS":
                coord, specobjid, packed = sdss[pgc]
                plate, mjd, fiber = decode_specobjid(specobjid)
                row.update(survey_id=coord, plate=plate, mjd=mjd, fiber=fiber,
                           download_url=f"https://dr17.sdss.org/sas/dr17/sdss/spectro/redux/26/spectra/{plate:04d}/spec-{plate:04d}-{mjd}-{fiber:04d}.fits")
            else:
                name = sixdf_names[int(sixdf_index[i])]
                row["survey_id"] = name
                row["download_url"] = f"http://www-wfau.roe.ac.uk/6dFGS/dr3_fits/fits/{name[1:3]}/{name}.fits"
            rows.append(row)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} targets to {args.output}")


if __name__ == "__main__":
    main()
