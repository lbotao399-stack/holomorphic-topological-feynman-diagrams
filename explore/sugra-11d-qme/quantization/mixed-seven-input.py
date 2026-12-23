"""Two exterior letters in the lower inputs for the degree-seven insertion."""

from pathlib import Path
from runpy import run_path

symbol = run_path(str(Path(__file__).with_name("mixed-symbol.py")))

for w in range(4, 44):
    d = (37 + w + 5) // 6
    pivots, n = symbol["pairs"](w, d)
    assert len(pivots) == n

for w in (35, 40, 45):
    d0 = w // 5 + 3
    pivots, n = symbol["pairs"](w, d0 + 1, True)
    slots = [(j, l) for j in range(1, 5) for l in range(j, d0 + 2 - j)]
    symbol["triples"](w, d0, pivots, n, slots)
