"""Test the two distinguished slots with the shared stage solver."""
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "three"))
from replay import replay

if __name__ == "__main__":
    replay(here, (7, 8))
