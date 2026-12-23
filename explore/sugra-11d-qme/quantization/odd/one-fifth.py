"""Fourth-length characters at ordinary degree fifteen."""
from pathlib import Path
from runpy import run_path

mp = run_path(str(Path(__file__).with_name("one-image.py")))["mp"]
for name, a, b, weight, order, expected in (
    ("quartic radial", 11, 2, (8, 7, 7, 7), 0, 0),
    ("fifth derivative", 9, 3, (7, 7, 7, 5), 5, 79),
    ("fifth rho", 9, 2, (7, 7, 7, 7), 5, 1),
    ("fifth radial", 11, 3, (7, 7, 7, 6), 0, 1),
):
    result = mp(a, b, weight, order)
    print(name, a, b, weight, order, result)
    assert result == expected
