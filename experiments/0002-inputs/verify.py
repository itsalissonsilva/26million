"""Offline integrity check for a checkout and any locally held immutable downloads."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path


def verify(require_raw=False):
    raw = Path("data/raw")
    archive = Path("data/snapshots/2026-12-12")
    missing, failures = set(), []
    checks = 0
    reports = sorted(Path("results").glob("*/manifest.json"))
    if not reports:
        raise FileNotFoundError("Run from the repository root")
    for path in reports:
        manifest = json.loads(path.read_text(encoding="utf-8"))
        for name, expected in manifest["input_and_code_sha256"].items():
            file = Path(name)
            targets = []
            if file.exists():
                targets.append((file, file.read_bytes()))
            if file.parent == raw:
                gz = archive / (file.name + ".gz")
                if gz.exists():
                    targets.append((gz, gzip.decompress(gz.read_bytes())))
                elif file.name.startswith("pbdb-"):
                    failures.append(str(gz))
                if not file.exists():
                    missing.add(file.name)
            elif not targets:
                failures.append(str(file))
            for target, data in targets:
                checks += 1
                if hashlib.sha256(data).hexdigest() != expected:
                    failures.append(f"{path} vs {target}")
    print(f"{len(reports)} manifests, {checks} SHA-256 comparisons")
    if missing:
        print("Absent local raw files:", ", ".join(sorted(missing)))
    if failures or (require_raw and missing):
        raise SystemExit("Missing files or digest differences. Inspect before reuse. " + str(failures))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--require-raw", action="store_true")
    verify(parser.parse_args().require_raw)
