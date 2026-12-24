"""Run the weight-57, fixed-minor and finite tests in a shared rational resolution."""

from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    here = Path(__file__).resolve().parent
    fixed = run_path(str(here / "fixed.py"))
    fixed["inter"](6)
    fixed["main"]()
    run_path(str(here / "finite.py"))["main"](fixed)
