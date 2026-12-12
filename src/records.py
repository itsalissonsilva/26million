"""Input integrity and reproducible run metadata. Commands run from the project root."""
import hashlib
import json
import platform
import subprocess
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

import pandas as pd


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False,
                                     default=lambda x: x.item()) + "\n",
                          encoding="utf-8", newline="\n")


def events(path):
    sources = read_json("data/manifests/events.json")
    key = next(k for k, spec in sources.items() if spec["file"] == path)
    spec = sources[key]
    if digest(path) != spec["sha256"]:
        raise ValueError(f"Unexpected input bytes for {key}")
    table = pd.read_csv(path)
    if (len(table) != spec["rows"] or table.isna().any().any()
            or not table.event_id.is_unique or not table.source_id.eq(key).all()):
        raise ValueError(f"Incomplete or inconsistent event table for {key}")
    return table


class Run:
    def __init__(self, name):
        self.start = perf_counter()
        self.folder = Path("results") / name
        self.folder.mkdir(parents=True, exist_ok=True)
        self.config_path = Path("configs") / (name + ".json")
        self.config = read_json(self.config_path)
        self.name = name

    def finish(self, metrics, inputs, extra_packages=()):
        write_json(self.folder / "metrics.json", metrics)
        git = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True)
        packages = ("numpy", "scipy", "pandas", "matplotlib", *extra_packages)
        scripts = [Path("experiments") / self.name / "run.py", *sorted(Path("src").glob("*.py"))]
        paths = [*scripts, self.config_path, *map(Path, inputs)]
        manifest = {
            "command": f"python -m experiments.{self.name}.run",
            "commit": git.stdout.strip() or None,
            "seed": self.config.get("seed"),
            "elapsed_seconds": round(perf_counter() - self.start, 3),
            "finished_utc": datetime.now(timezone.utc).isoformat(),
            "python": platform.python_version(),
            "dependencies": {k: version(k) for k in packages},
            "input_and_code_sha256": {p.as_posix(): digest(p) for p in paths},
        }
        write_json(self.folder / "manifest.json", manifest)
        print((self.folder / "metrics.json").read_text())
