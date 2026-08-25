#!/usr/bin/env python3
"""Create a deterministic SHA-256 manifest for the compact evidence record."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path


EXPERIMENT = Path(__file__).resolve().parents[1]
OUTPUT = EXPERIMENT / "runs/reporting/evidence_sha256.json"


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def selected(path: Path) -> bool:
    relative = path.relative_to(EXPERIMENT)
    if path == OUTPUT or not path.is_file():
        return False
    if relative.parts[0] in {"analysis", "config", "scripts", "tests"}:
        return path.suffix in {".py", ".sh", ".yaml", ".ini", ".json", ".txt"}
    if len(relative.parts) == 1:
        return path.suffix == ".md"
    if relative.parts[:2] == ("runs", "version_capture"):
        return True
    if relative.parts[:2] == ("runs", "topology"):
        return path.suffix == ".json"
    if relative.parts[:2] in {
        ("runs", "primary"),
        ("runs", "secondary"),
        ("runs", "reporting"),
    }:
        return path.suffix in {".json", ".csv", ".pdf", ".png", ".md"}
    return relative.as_posix() in {
        "runs/science/ic_validation.json",
        "runs/science/output_validation.json",
        "runs/analysis_smoke/validation.json",
        "runs/blinding/model_key.json",
        "runs/blinded/manifest.json",
    }


def main() -> None:
    primary = EXPERIMENT / "runs/primary/unblinded_primary_result.json"
    if not primary.exists():
        raise RuntimeError("Evidence manifest is allowed only after primary unblinding")
    paths = sorted(path for path in EXPERIMENT.rglob("*") if selected(path))
    records = [
        {
            "path": path.relative_to(EXPERIMENT).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": digest(path),
        }
        for path in paths
    ]
    report = {
        "algorithm": "sha256",
        "scope": "compact reproducibility evidence; raw ICs/snapshots/logs excluded",
        "file_count": len(records),
        "files": records,
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    temporary = OUTPUT.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(OUTPUT)
    print(f"Hashed {len(records)} evidence files -> {OUTPUT}")


if __name__ == "__main__":
    main()
