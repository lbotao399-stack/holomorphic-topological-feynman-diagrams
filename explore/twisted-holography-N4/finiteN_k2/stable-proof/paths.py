"""Path setup: repository code on sys.path, native kernel compiled into this folder."""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "code"))
sys.path.insert(0, str(HERE.parent / "stable-lift"))
sys.path.insert(0, str(HERE.parent / "threshold"))
from holography import bg_fast  # noqa: E402

bg_fast.BIN = str(HERE / "bgk")
bg_fast.build = lambda force=False: None
