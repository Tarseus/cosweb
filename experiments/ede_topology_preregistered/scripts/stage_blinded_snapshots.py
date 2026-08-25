#!/usr/bin/env python3
"""Hard-link completed snapshots under frozen labels without exposing models."""

from __future__ import annotations

import json
import os
from pathlib import Path

import h5py


EXPERIMENT = Path(__file__).resolve().parents[1]


def scalar_attribute(value) -> float:
    return float(value.flat[0] if hasattr(value, "flat") else value)


def main() -> None:
    key = json.loads((EXPERIMENT / "runs/blinding/model_key.json").read_text())["mapping"]
    design = json.loads((EXPERIMENT / "config/science/frozen_design.json").read_text())
    records = []
    for label in design["blinded_labels"]:
        model = key[label]
        for seed in design["seeds"]:
            source_dir = EXPERIMENT / "runs/science" / model / str(seed)
            snapshots = sorted(source_dir.glob("snapshot_*.hdf5"))
            found = {}
            for source in snapshots:
                with h5py.File(source, "r") as handle:
                    redshift = scalar_attribute(handle["Header"].attrs["Redshift"])
                canonical = min(design["snapshot_redshifts"], key=lambda z: abs(z - redshift))
                if abs(canonical - redshift) > 1e-8:
                    continue
                destination_dir = EXPERIMENT / "runs/blinded" / label / str(seed)
                destination_dir.mkdir(parents=True, exist_ok=True)
                destination = destination_dir / f"z{format(canonical, 'g')}.hdf5"
                if destination.exists():
                    if not os.path.samefile(source, destination):
                        raise RuntimeError(f"Refusing to replace {destination}")
                else:
                    os.link(source, destination)
                found[canonical] = destination
                records.append(
                    {
                        "label": label,
                        "seed": seed,
                        "redshift": canonical,
                        "path": str(destination.relative_to(EXPERIMENT)),
                    }
                )
            missing = set(design["snapshot_redshifts"]) - set(found)
            if missing:
                raise RuntimeError(f"{label}/{seed}: missing redshifts {sorted(missing)}")
    manifest = {
        "note": "Contains labels only; semantic key remains embargoed.",
        "snapshots": records,
    }
    path = EXPERIMENT / "runs/blinded/manifest.json"
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(manifest, indent=2) + "\n")
    temporary.replace(path)
    print(f"Staged {len(records)} blinded snapshots")


if __name__ == "__main__":
    main()
