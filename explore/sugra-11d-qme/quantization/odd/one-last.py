"""Character calculation for the two-linear-excess test."""
from pathlib import Path
from runpy import run_path

mp = run_path(str(Path(__file__).with_name("one-image.py")))["mp"]
for name, a, b, weight, order, expected in (
    ("quartic determinant", 10, 1, (8, 8, 8, 8), 4, 5),
    ("linear", 11, 0, (9, 8, 8, 8), 0, 1),
    ("divergence", 11, 1, (8, 8, 8, 8), 1, 1),
    ("middle", 11, 1, (9, 8, 8, 8), 2, 7),
    ("quartic derivative", 9, 2, (8, 7, 7, 5), 4, 100),
    ("quartic rho", 9, 1, (8, 7, 7, 7), 4, 2),
    ("quadratic derivative", 10, 1, (9, 7, 7, 5), 0, 3),
    ("quadratic rho", 10, 0, (9, 7, 7, 7), 0, 0),
):
    result = mp(a, b, weight, order)
    print(name, a, b, weight, order, result)
    assert result == expected
