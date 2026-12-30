"""Check saved benchmark CSVs against the layout snapshot."""
import csv
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def verify(section):
    with (ROOT / "reference.csv").open(newline="") as stream:
        expected = {
            row["path"]: row["sha256"] for row in csv.DictReader(stream)
            if row["path"].startswith(f"results_benchmarking/{section}/")
            and row["path"].endswith(".csv")
        }
    if not expected:
        raise ValueError(f"No reference CSVs for {section}")
    changed = [name for name, digest in expected.items()
               if not (ROOT / name).is_file() or sha256((ROOT / name).read_bytes()).hexdigest() != digest]
    if changed:
        raise ValueError("Missing or changed CSVs: " + ", ".join(changed))
    print(f"{section}: {len(expected)} CSVs match reference.csv")
