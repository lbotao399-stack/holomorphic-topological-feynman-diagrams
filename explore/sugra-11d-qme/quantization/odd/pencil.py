"""Relative degree fifteen at principal weight twenty, invertible pencil."""

import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "curvature-coupling"
        / "fourth-order"
        / "pencils"
    ),
)
from pencils import P, dimension_and_incoming


def planar(total):
    """Positive Hamiltonian chains, including length three for the outgoing test."""
    letters = [(h, i) for h in range(3, total + 3) for i in range(h + 1)]
    pieces = defaultdict(list)

    def build(start, left, word, charge):
        if left == 0 and len(word) >= 3 and 0 <= charge <= 3:
            pieces[len(word), charge].append(word)
        for j in range(start, len(letters)):
            h, i = letters[j]
            if h - 2 > left or left < (3 - len(word)) * (h - 2):
                break
            build(j + 1, left - h + 2, word + (letters[j],), charge + h - 2 * i)

    build(0, total, (), 0)
    return pieces


def cases():
    for b in range(3):
        for j in range(3 - b):
            for k in range(b + 1):
                for a in range(3 * (b + j), 7):
                    for h in range(5):
                        for n in range(19 + 1):
                            r = 14 + 2 * b - k - n - h
                            if r < max(n, 2 * n - 4) or bool(r) != bool(n):
                                continue
                            e = 10 - 2 * b - 3 * j + a - 2 * r + n
                            assert 3 * r + e + h + k + 3 * j - a == 24
                            if e < max(h, 3 * h - 2) or (e - h) % 2:
                                continue
                            if (r + a + j + k) % 2:
                                continue
                            yield b, j, k, a, h, n, r, e


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    terms = list(cases())
    assert len(terms) == 31
    small = [t for t in terms if t[5] <= 4]
    assert small == [
        (0, 0, 0, 5, 1, 4, 9, 1),
        (0, 0, 0, 6, 0, 4, 10, 0),
        (0, 0, 0, 6, 2, 4, 8, 4),
    ]
    print("traceless candidates", len(terms), "prime", P)
    print("length four", small)
    print("n r charge quotient dim in out")
    for n, r in sorted({(x[5], x[6]) for x in terms}):
        pieces = planar(r)
        t = r % 2
        quotient = n == 4
        dim, inc = dimension_and_incoming(pieces, n, t, quotient)
        _, out = dimension_and_incoming(pieces, n - 1, t, quotient)
        print(n, r, t, int(quotient), dim, inc, out)
        assert dim == inc + out


if __name__ == "__main__":
    main()
