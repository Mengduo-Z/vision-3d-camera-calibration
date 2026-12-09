"""Reproduce the independent speckle tracking comparison on the 2526 g dataset."""
from pathlib import Path
import subprocess
import sys


here = Path(__file__).resolve().parent
rectified = here.parent / "rectified"
tracker = here.parents[1] / "water_analysis" / "validation" / "validate_water_displacement.py"

if __name__ == "__main__":
    subprocess.run([sys.executable, str(tracker), "--rectified", str(rectified),
                    "--roi", str(rectified / "roi.csv"),
                    "--output", str(here / "optical_flow_validation.csv")], check=True)
