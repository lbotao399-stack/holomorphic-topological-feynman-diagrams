"""Grounded incidence and full projective edge minor, H=2 and T=0."""

from flint import ctx
from flint import fmpq_mat as Matrix

if not __debug__:
    raise ValueError("Assertions must be enabled")
ctx.threads = 1


def parity(k):
    return -1 if k % 2 else 1


def bracket(a, b):
    return a[0] * b[1] - a[1] * b[0]


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def times(a, t):
    return tuple(x * t for x in a)


def diagonal(values):
    n = len(values)
    return Matrix(
        [[v if i == j else 0 for j in range(n)] for i, v in enumerate(values)]
    )


def kirchhoff(edges, t, sources, reverse=False):
    """Return edge currents and K density against i_E prod dt in the given order."""
    n = (len(edges) - 1) // 2
    h = n + 1
    assert len(t) == len(edges) == 2 * n + 1 and len(sources) == h
    assert all(v > 0 for v in t)
    nodes = list(range(h + 1))
    tree = []
    for e in reversed(range(len(edges))) if reverse else range(len(edges)):
        u, v = edges[e]
        a, b = nodes[u], nodes[v]
        if a != b:
            nodes = [a if x == b else x for x in nodes]
            tree.append(e)
    assert len(tree) == h
    chords = [i for i in range(len(edges)) if i not in tree]
    incidence = [[int(u == j) - int(v == j) for j in range(h)] for u, v in edges]
    B = Matrix(incidence)
    c = diagonal([1 / x for x in t])
    y = c * B * (B.transpose() * c * B).solve(Matrix(sources))
    currents = [(y[i, 0], y[i, 1]) for i in range(len(edges))]
    if n == 0:
        return currents, 1 / t[0]
    block = (
        -Matrix([incidence[i] for i in chords])
        * Matrix([incidence[i] for i in tree]).inv()
    )
    C = Matrix(n, len(edges))
    for i, e in enumerate(chords):
        C[i, e] = 1
        for j, f in enumerate(tree):
            C[i, f] = block[i, j]
    assert not (C * B)
    U = (C * diagonal(t) * C.transpose()).det()
    assert U > 0
    rows = [
        [C[r, e] * y[e, i] for e in range(2 * n)] for i in range(2) for r in range(n)
    ]
    return currents, Matrix(rows).det() / (t[-1] * U**2)


def llc_sign(n):
    return parity(n * (n + 1) // 2)
