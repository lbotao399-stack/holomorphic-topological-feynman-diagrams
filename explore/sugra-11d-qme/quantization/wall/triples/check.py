"""Ordinary multiplicities of the three-row factor at eighteen letters."""

import os
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
root = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path.insert(0, str(root / "kernel"))
import characters as k

assert __debug__
expected = {
    k.label(s): t
    for s, t in k.char(lambda p: k.extra((5, 5, 5), p), 18).items()
    if len(s) <= 8
}
print("three rows", len(expected), "types", sum(expected.values()), "copies")
for line in (here / "columns.txt").read_text().splitlines():
    name, t, *cols = line.split()
    assert len(cols) == int(t) == expected.pop(name)
assert not expected
