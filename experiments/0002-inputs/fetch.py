"""Fetch public data once. Preserve each raw file and reject snapshot drift."""
import argparse
import gzip
import hashlib
import json
import subprocess
import tempfile
from datetime import datetime, timezone
from pathlib import Path

RAW = Path("data/raw")
SNAPSHOT = Path("data/snapshots/2026-12-12")
MANIFEST = Path("data/manifests/downloads.json")


def fetch(name, url, records):
    dest = RAW / name
    expected = records.get(name)
    if expected and expected["url"] != url:
        raise ValueError(f"Use a new snapshot name for a new URL: {name}")
    with tempfile.TemporaryDirectory(dir=RAW) as directory:
        file = dest if dest.exists() else Path(directory) / name
        archive = SNAPSHOT / (name + ".gz")
        if file != dest and archive.is_file():
            file.write_bytes(gzip.decompress(archive.read_bytes()))
        elif file != dest:
            subprocess.run(["curl", "--fail", "--silent", "--show-error", "--location",
                            "--proto", "=https", "--retry", "2", "--max-time", "240",
                            "--output", str(file), url], check=True)
        data = file.read_bytes()
        if not data or data.lstrip().startswith(b"<") or data.startswith(b"ERROR"):
            raise ValueError(f"Unexpected payload for {name}")
        digest = hashlib.sha256(data).hexdigest()
        if expected and expected["sha256"] != digest:
            raise ValueError(f"Snapshot drift for {name} ({digest}). Preserve as a new version.")
        if file != dest:
            file.replace(dest)
        if not expected:
            records[name] = dict(url=url, sha256=digest, bytes=len(data),
                                 acquired_utc=datetime.now(timezone.utc).isoformat())
            temp = MANIFEST.with_suffix(".tmp")
            temp.write_text(json.dumps(records, indent=2, sort_keys=True) + "\n",
                            encoding="utf-8", newline="\n")
            temp.replace(MANIFEST)
        print(name, len(data), digest, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--sepkoski-only", action="store_true", help="Only inputs for the range pilot")
    args = parser.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    records = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    failed = []
    for name, url in json.loads(Path("configs/0002-sources.json").read_text()).items():
        if args.sepkoski_only and name not in ("sepkoski_raw.rda", "sepkoski.rda", "interval_table.csv"):
            continue
        try:
            fetch(name, url, records)
        except (ValueError, subprocess.CalledProcessError) as exc:
            print(exc, flush=True)
            failed.append(name)
    if failed:
        raise SystemExit(f"Unavailable or changed snapshots: {failed}")
