"""Replay the repository's epsilon2_sign.derive() without writing into the repository.

Compares the freshly derived data with the committed epsilon2_sign.json.
Run with PYTHONDONTWRITEBYTECODE=1 and python-flint on PYTHONPATH.
"""
import json
import sys
from pathlib import Path

REPO = Path(__import__('os').environ.get('HTP_ROOT') or next(str(p) for p in Path(__file__).resolve().parents if (p / '.htp-root').exists()))
HERE = REPO / "explore/taxonomy/higher-order-completion"
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
import epsilon2_sign  # noqa: E402

data = json.loads(json.dumps(epsilon2_sign.derive(), sort_keys=True))
stored = json.loads((HERE / "epsilon2_sign.json").read_text())
print("derive() completed: all asserts in epsilon2_sign.py passed")
print("fresh == committed epsilon2_sign.json:", data == stored)
for key in ("epsilon2", "gkw_density", "htk_density", "conversion", "zero_loop_calibration"):
    print(" ", key, "=", data[key])
print("  unequal-time controls:", len(data["unequal_time_original_graph_controls"]))
