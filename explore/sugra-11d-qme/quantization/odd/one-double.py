"""Horizontal-strip multiplicities for a pair of quartic tests."""
from pathlib import Path
from runpy import run_path

source = run_path(str(Path(__file__).with_name("one-image.py")))
mp, mon, vec = (source[k] for k in ("mp", "mon", "vec"))


def sympair(a, b, w):
    # Sym^2(Sym^4) = S_(8) + S_(6,2) + S_(4,4).
    pieces = []
    for j in range(5):
        d = 0
        for p in mon(j):
            z = vec(w, p, -1)
            if all(z[i] >= w[i + 1] for i in range(3)):
                d += mp(a, b, z, 8 - j)
        pieces.append(d)
    result = sum((-1) ** i * v for i, v in enumerate(pieces))
    print("derivative", a, b, w, pieces, result)
    return result


dimension = sympair(8, 3, (7, 7, 7, 5)) - sympair(8, 2, (7, 7, 7, 7))
radial = mp(10, 3, (7, 7, 7, 7), 4)
print("derivative_dimension", dimension, "radial_dimension", radial)
assert (dimension, radial) == (486, 9)
