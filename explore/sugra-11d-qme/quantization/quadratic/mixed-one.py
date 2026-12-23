"""Check the degree-one ideal brackets and the residual shear dimensions."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
br = run_path(str(here / "../../curvature-coupling/fourth-order/pencils/mixed.py"))[
    "br"
]
data = run_path(str(here / "mixed-translations.py"))


def brackets():
    U = ("H", 0, 1)
    S = ("T", 0, 1)
    V = ("V", 1, 0)
    C = [("H", 2 - j, j) for j in range(3)]
    W = [("T", 1, j) for j in range(28)]
    assert br(U, V) == (-1, C[0])
    assert br(U, C[0]) == (4, C[1])
    assert br(U, C[1]) == (Fraction(3, 2), C[2])
    assert not br(U, C[2])[0]
    assert not br(S, V)[0]
    assert br(S, C[0]) == (6, W[0])
    assert br(S, C[1]) == (9, W[1])
    assert br(S, C[2]) == (12, W[2])
    for j in range(27):
        assert br(U, W[j]) == (-3 - j, W[j + 1])
        assert br(("T", 0, j + 2), V) == (-(j + 1) * (j + 2), W[j])
    print("degree one ideal brackets checked through W_27")


def dimensions(T, d, F, H):
    E, e = 7 * T - 3 * (d - 11) + 1, 5 * T - (d - 11) + 3
    out = Counter()
    for (a, b, c), v in H.items():
        j = a // 2 - 3
        for m in [-4, 0]:
            out[j, m] += v * F[E - a, e - b, m - c]
    assert all(n >= 0 for n in out.values())
    if d == T + 12:
        print(T, d, "weights +1,-1", out.total() // 2)
        assert all(out[j, 0] == out[j, -4] for j in range(31))
    else:
        left = [out[j, 0] - out[j, -4] for j in range(31)]
        assert min(left) >= 0
        print(T, d, "weight -1", sum(out[j, 0] for j in range(31)), "kernel", sum(left))
        print("by Hessian order", *(f"{j}:{n}" for j, n in enumerate(left) if n))


if __name__ == "__main__":
    brackets()
    F, H = data["forms"](64), data["hessian"](64)
    for T in [7, 9, 11]:
        for d in [T + 8, T + 12]:
            dimensions(T, d, F, H)
