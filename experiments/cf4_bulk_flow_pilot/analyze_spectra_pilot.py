#!/usr/bin/env python3
"""Validate the downloaded SDSS/6dFGS spectra and summarize redshift consistency."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from astropy.io import fits

C_KM_S = 299792.458


def sdss_catalog(path: Path) -> dict[int, float]:
    values = {}
    with path.open() as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            columns = line.split()
            values[int(columns[0])] = float(columns[22])
    return values


def sixdf_catalog(path: Path) -> dict[str, float]:
    values = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for line in stream:
            values[line[0:15].strip()] = float(line[35:40]) / C_KM_S
    return values


def robust_snr(flux: np.ndarray, variance: np.ndarray) -> float:
    valid = np.isfinite(flux + variance) & (variance > 0)
    return float(np.nanmedian(np.abs(flux[valid]) / np.sqrt(variance[valid])))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--sdss-catalog", type=Path, required=True)
    parser.add_argument("--sixdf-catalog", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    with args.manifest.open() as stream:
        manifest = list(csv.DictReader(stream))
    sdss_z = sdss_catalog(args.sdss_catalog)
    sixdf_z = sixdf_catalog(args.sixdf_catalog)
    rows = []
    for target in manifest:
        survey, pgc = target["survey"], int(target["pgc"])
        if survey == "SDSS":
            filename = f"spec-{int(target['plate']):04d}-{int(target['mjd'])}-{int(target['fiber']):04d}.fits"
            path = args.data_root / "sdss" / filename
            if not path.exists():
                continue
            with fits.open(path) as hdus:
                spectrum, obj = hdus[1].data, hdus[2].data[0]
                z_fits, z_reference = float(obj["Z"]), sdss_z[pgc]
                valid = np.isfinite(spectrum["flux"] + spectrum["ivar"]) & (spectrum["ivar"] > 0)
                snr = float(np.nanmedian(np.abs(spectrum["flux"][valid]) * np.sqrt(spectrum["ivar"][valid])))
                quality = int(obj["ZWARNING"])
                secondary_z = np.nan
        else:
            path = args.data_root / "6dfgs" / f"{target['survey_id']}.fits"
            if not path.exists():
                continue
            with fits.open(path) as hdus:
                vr = hdus[7]
                z_fits = float(vr.header["Z_HELIO"])
                secondary_z = float(vr.header.get("Z_ABS", np.nan))
                # The 6dFGSv catalogue supplies CMB-frame cz; the FITS header
                # supplies heliocentric z, so their difference includes the
                # known sky-dependent solar-frame correction.
                z_reference = sixdf_z[target["survey_id"]]
                snr = robust_snr(vr.data[0], vr.data[1])
                quality = int(vr.header["QUALITY"])
        rows.append({
            "survey": survey, "pgc": pgc, "filename": path.name, "z_fits_helio": z_fits,
            "z_reference": z_reference, "delta_cz_km_s": C_KM_S * (z_fits - z_reference),
            "cf4_vcmb_km_s": float(target["vcmb_km_s"]),
            "cf4_minus_reference_km_s": float(target["vcmb_km_s"]) - C_KM_S * z_reference,
            "z_abs_6dfgs": secondary_z, "delta_abs_helio_km_s": C_KM_S * (secondary_z - z_fits) if np.isfinite(secondary_z) else np.nan,
            "median_pixel_snr_proxy": snr, "quality_flag": quality,
        })

    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "spectra_pilot_metrics.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    summary = {"files_analyzed": len(rows), "by_survey": {}}
    for survey in ("SDSS", "6dFGS"):
        group = [r for r in rows if r["survey"] == survey]
        delta = np.asarray([r["delta_cz_km_s"] for r in group])
        snr = np.asarray([r["median_pixel_snr_proxy"] for r in group])
        summary["by_survey"][survey] = {
            "n": len(group), "median_delta_cz_km_s": float(np.median(delta)),
            "max_abs_delta_cz_km_s": float(np.max(np.abs(delta))),
            "median_pixel_snr_proxy": float(np.median(snr)),
        }
        if survey == "6dFGS":
            internal = np.asarray([r["delta_abs_helio_km_s"] for r in group])
            cf4_delta = np.asarray([r["cf4_minus_reference_km_s"] for r in group])
            summary["by_survey"][survey]["median_abs_minus_adopted_km_s"] = float(np.nanmedian(internal))
            summary["by_survey"][survey]["max_abs_abs_minus_adopted_km_s"] = float(np.nanmax(np.abs(internal)))
            summary["by_survey"][survey]["median_cf4_minus_6dfgsv_cmb_km_s"] = float(np.median(cf4_delta))
            summary["by_survey"][survey]["max_abs_cf4_minus_6dfgsv_cmb_km_s"] = float(np.max(np.abs(cf4_delta)))
    (args.output / "spectra_pilot_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
