"""Validate all BCIFeatR 0.4.1 results. Pass an optional results directory."""
import runpy
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
protocol = runpy.run_path(str(ROOT.parent / "defaults" / "verify.py"))
SPLITS = protocol["SPLITS"]

if __name__ == "__main__":
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python3 verify.py [RESULT_DIRECTORY]")
    protocol["verify"](Path(sys.argv[1]) if len(sys.argv) == 2 else ROOT, "0.4.1")
