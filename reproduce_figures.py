"""Run the plotting script from the original command line."""
from pathlib import Path
import runpy

if __name__ == "__main__":
    runpy.run_path(str(Path(__file__).with_name("figures.py")), run_name="__main__")
