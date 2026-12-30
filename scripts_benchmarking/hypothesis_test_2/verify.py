"""Check the saved H2 tables without recalculating them."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _verify_reference import verify


if __name__ == "__main__":
    verify("h2")
