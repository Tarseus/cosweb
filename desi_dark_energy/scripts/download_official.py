#!/usr/bin/env python3
"""Download the minimal official DESI DR2 chain-level reproduction products."""

from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import ProxyHandler, Request, build_opener


PROJECT_DIR = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = PROJECT_DIR / "config" / "datasets.json"
DEFAULT_OUTPUT = PROJECT_DIR / "data" / "official"
METADATA_FILES = ("chain.input.yaml", "chain.updated.yaml", "chain.margestats")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--proxy",
        default=os.environ.get("HTTPS_PROXY") or os.environ.get("https_proxy"),
        help="HTTP(S) proxy URL; defaults to HTTPS_PROXY/https_proxy",
    )
    return parser.parse_args()


def make_opener(proxy: str | None):
    proxies = {"http": proxy, "https": proxy} if proxy else {}
    return build_opener(ProxyHandler(proxies))


def download(opener, url: str, destination: Path, expected_size: int | None) -> int:
    if destination.exists():
        size = destination.stat().st_size
        if size > 0 and (expected_size is None or size == expected_size):
            print(f"reuse {destination} ({size} bytes)")
            return size

    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_suffix(destination.suffix + ".part")
    print(f"download {url}")
    target_size = expected_size
    for attempt in range(1, 21):
        offset = partial.stat().st_size if partial.exists() else 0
        headers = {
            "User-Agent": "cosweb-desi-dr2-reproduction/1.0",
            "Accept-Encoding": "identity",
        }
        if offset:
            headers["Range"] = f"bytes={offset}-"
        request = Request(url, headers=headers)
        try:
            with opener.open(request, timeout=120) as response:
                status = getattr(response, "status", response.getcode())
                resumed = offset > 0 and status == 206
                if offset > 0 and not resumed:
                    offset = 0
                response_length = response.headers.get("Content-Length")
                if target_size is None and response_length:
                    target_size = offset + int(response_length)
                encoding = response.headers.get("Content-Encoding", "").lower()
                if resumed and encoding == "gzip":
                    raise RuntimeError("server returned gzip for a Range response")
                source = gzip.GzipFile(fileobj=response) if encoding == "gzip" else response
                mode = "ab" if resumed else "wb"
                with partial.open(mode) as output:
                    shutil.copyfileobj(source, output, length=1024 * 1024)
        except Exception as error:
            print(f"attempt {attempt}/20 failed for {url}: {error}", file=sys.stderr)

        size = partial.stat().st_size if partial.exists() else 0
        if target_size is not None and size == target_size:
            partial.replace(destination)
            return size
        if target_size is not None and size > target_size:
            partial.open("wb").close()
        print(
            f"attempt {attempt}/20 incomplete for {url}: {size}/{target_size or '?'} bytes",
            file=sys.stderr,
        )

    if partial.exists():
        print(f"partial download retained at {partial}", file=sys.stderr)
    raise RuntimeError(f"download did not complete after 20 attempts: {url}")


def main() -> None:
    args = parse_args()
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    base_url = manifest["base_url"].rstrip("/")
    opener = make_opener(args.proxy)
    receipt: dict[str, object] = {
        "release": manifest["release"],
        "paper": manifest["paper"],
        "downloaded_at_utc": datetime.now(timezone.utc).isoformat(),
        "proxy_used": bool(args.proxy),
        "files": [],
    }

    for dataset in manifest["datasets"]:
        dataset_id = dataset["id"]
        slug = dataset["slug"]
        dataset_dir = args.output_dir / dataset_id
        chain_root = f"{base_url}/cobaya/base_w_wa/{slug}"

        for number, expected_size in enumerate(dataset["chain_sizes"], start=1):
            name = f"chain.{number}.txt"
            url = f"{chain_root}/{name}"
            destination = dataset_dir / "cobaya" / name
            size = download(opener, url, destination, expected_size)
            receipt["files"].append({"url": url, "path": str(destination), "size": size})

        for name in METADATA_FILES:
            url = f"{chain_root}/{name}"
            destination = dataset_dir / "cobaya" / name
            size = download(opener, url, destination, None)
            receipt["files"].append({"url": url, "path": str(destination), "size": size})

        for model in ("base", "base_w_wa"):
            url = f"{base_url}/iminuit/{model}/{slug}/bestfit.minimum.txt"
            destination = dataset_dir / "iminuit" / model / "bestfit.minimum.txt"
            size = download(opener, url, destination, None)
            receipt["files"].append({"url": url, "path": str(destination), "size": size})

    receipt_path = args.output_dir / "download_receipt.json"
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {receipt_path}")


if __name__ == "__main__":
    main()
