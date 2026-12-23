"""Rational Witt tests at planar cohomological degree seven, with all low weights."""

from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

from sympy import Matrix, expand, factor, symbols

here = Path(__file__).resolve().parent
witt = run_path(str(here / "plane-witt.py"), init_globals={"rational": True})
ops = witt["operators"]
weights = witt["gon"]
plane = run_path(str(here.parent / "planar-chains.py"))
D, A, B = symbols("D A B")


def single(q, k, end, slope, shift):
    result = 0
    for word, c in ops(q, k)[end].items():
        degree = D - k
        for j in reversed(word):
            c *= degree + slope * (j + 1) + shift
            degree += j
        assert degree == D - end
        result += c
    return factor(result)


def pair(terms, k, end, r):
    # At current Witt weight n, b represents x^(D-n-b) y^b.
    out = {}
    for word, c in terms.items():
        vector = {r: c}
        n = k
        for j in reversed(word):
            nxt = {}
            for b, v in vector.items():
                nxt[b] = nxt.get(b, 0) + v * (D - n - b + j + 3)
                nxt[b + j] = nxt.get(b + j, 0) + v * (b + j + 3)
            n -= j
            vector = nxt
        assert n == end
        for b, v in vector.items():
            out[b] = out.get(b, 0) + v
    return {b: expand(v) for b, v in out.items()}


def labels(q):
    return [(k, r) for k in weights(q) for r in range(9 - k)]


def matrix(q):
    cols, rows = labels(q), labels(q - 1)
    m = Matrix.zeros(len(rows), len(cols))
    for col, (k, r) in enumerate(cols):
        for end, terms in ops(q, k).items():
            for b, v in pair(terms, k, end, r).items():
                m[rows.index((end, b)), col] = v
    return m


def rational_tests():
    for q in (2, 3):
        for k in weights(q):
            witt["compose"](q, k)
    print("rational transfer, squared differential checked at 5 7 12 15")
    total = D + B
    expected = (
        (2 * A + total - 1)
        * (4 * A**2 + 4 * A * total - 4 * A + total**2 - 5 * total)
        / 2
    )
    assert expand(single(2, 5, 2, A, B) - expected) == 0
    for a, b in [(1, 2), (1, 3), (-1, 2)]:
        print("5 to 2", a, b, single(2, 5, 2, a, b))
    pivot = single(3, 12, 7, 1, 2)
    assert expand(330 * pivot - (D - 4) * (D - 2) * (D + 1) * (D + 2) * (D + 3)) == 0
    print("12 to 7", 1, 2, pivot)
    first, second = matrix(1), matrix(2)
    assert first.shape == (9, 15) and second.shape == (15, 6)
    assert (first * second).applyfunc(expand).is_zero_matrix
    d1 = factor(first[:, :9].det(method="domain-ge"))
    d2 = factor(second[:6, :].det(method="domain-ge"))
    assert expand(d1 - 1663200 * (D + 3) * (D + 6)) == 0
    expected = D**2 * (D - 3) * (D - 2) * (D - 1) ** 2 * (D + 1) ** 2
    expected *= (D + 2) * (D + 3) * (D + 4) * (D + 5) * (D + 6) ** 2
    assert expand(2 * d2 - 693 * expected) == 0
    print("two tails, 9 15 6")
    print("first nine columns", d1)
    print("first six rows", d2)


def small_weights(exe):
    for weight in range(2, 25, 2):
        a, b, c = [plane["dimensions"](weight, t) for t in range(3)]
        middle = [c[n] - b[n] - b[n - 1] + a[n - 1] + a[n - 2] for n in range(9)]
        assert not any(middle[:5])
        incoming = middle[6] - middle[5]
        outgoing = min(middle[7] - incoming, middle[8])
        if outgoing:
            v = plane["evaluate"](exe, 5, weight, middle[7], outgoing, 8563)
            assert (v["weight"], v["h"], v["mod"], v["target"]) == (
                weight,
                5,
                31,
                outgoing,
            )
        defect = middle[7] - incoming - outgoing
        print(
            "weight",
            weight,
            "middle",
            *middle[5:],
            "ranks",
            incoming,
            outgoing,
            "H7",
            defect,
        )
        assert defect == int(weight == 8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    rational_tests()
    with TemporaryDirectory() as tmp:
        small_weights(plane["build"](tmp, "planar-waves"))
