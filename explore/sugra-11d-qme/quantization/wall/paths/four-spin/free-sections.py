"""Torsion-free sections of the open-degree quotients, by spatial type."""

from fractions import Fraction
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

# Isolate the open words of lattice.py. Closures and constant currents
# are excluded on this associated term.
m = run_path(str(Path(__file__).with_name("lattice.py")))
ops = m["mats"].__globals__
ops["lengths"] = ops["lengths"][:9]


@cache
def joins(w):
    out = {}
    for i, j in combinations(range(len(w)), 2):
        g, c = m["merge"](w, i, j)
        if c:
            m["add"](out, g, c)
    return out


ops["cap"] = joins


def principal_parts(B, A, axis):
    """Coefficients of all principal parts at one root in the local frame."""
    for w, F in B.items():
        if w in A:
            continue
        image = m["pt"](F, lambda u: m["project"](u, axis))
        coords = m["open_projection"](image, A)
        # The pole of each term equals the number of joins used.
        for j in range(sum(m["kind"](x) == 0 for x in w)):
            yield {
                (u, len(w) - len(u) - j): x * Fraction(1, 2 ** (len(w) - len(u)))
                for u, x in coords.items()
                if len(w) - len(u) > j
            }


def check(mu):
    B = m["bases"](mu)
    A = {w: F for w, F in B.items() if not w or m["kind"](w[0])}
    if not A:
        return 0, 0, 0
    p = [m["rank"](principal_parts(B, A, i)) for i in range(3)]
    assert len(set(p)) == 1
    R = m["rank"](a for c, a, _, _ in m["mats"](mu) if c != -1)
    dim = 2 * sum(p) - R
    q = sum(mu)
    assert dim >= 0
    assert dim == 0 or (q >= 9 and sum(mu[:2]) <= 2 * q - 12)
    print(
        mu,
        "words",
        len(A),
        "poles per root",
        p[0],
        "connecting rank",
        R,
        "sections",
        dim,
    )
    return p[0], R, dim


if __name__ == "__main__":
    assert __debug__
    for q in range(11):
        counts = [0] * 3
        for w in combinations(range(q + 5), 5):
            mu = tuple(reversed([v - j for j, v in enumerate(w)]))
            if sum(mu) == q and mu[0] <= q // 2:
                counts = [a + b for a, b in zip(counts, check(mu))]
        print("open letters", q, "totals", *counts)
