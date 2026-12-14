"""Stereographic gauge. Reproduce the exact profile and the beta checks."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from importlib import import_module
from math import comb, prod
from pathlib import Path
import json, sys

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "notes/reviews"))
h = import_module("2026-12-13-ball-horn")


@cache
def rising(a, n):
    if n < 0:
        return Q(1) / rising(a + n, -n)
    return prod(a + j for j in range(n))


@cache
def first(H, B, marked):
    assert not B % 2
    b = B // 2
    l = 5 - marked
    return sum(
        Q(comb(l, j), 2 ** (5 + marked))
        * rising(Q(1, 2), (H + j) // 2)
        * rising(Q(15, 2), b + marked)
        / rising(8, b + marked + (H + j) // 2)
        for j in range(H % 2, l + 1, 2)
    )


@cache
def direct(q, g, d, b, h):
    """Signed moment z^h(1-z²)^b of ((1+z)/2)^g ((1-z)/2)^d."""
    return 4**b * sum(
        Q(comb(h, a) * 2**a * (-1) ** (h - a))
        * rising(q, g + a + b)
        * rising(q, d + b)
        / rising(2 * q, g + d + a + 2 * b)
        for a in range(h + 1)
    )


def triangle(g):
    # Average z1=w*z2+sqrt((1-w²)(1-z2²))*t over t uniform on [-1,1].
    # The two chord denominators shift the beta law by one at each end.
    q = Q(3, 2)
    return (1 + g) * sum(
        Q(comb(g, j) * comb(j, 2 * b), 2 ** (g + 2) * (2 * b + 1))
        * direct(q, 0, -1, b, j - 2 * b)
        * direct(q, g, -1, b, j - 2 * b)
        for j in range(g + 1)
        for b in range(j // 2 + 1)
    )


def profile(E):
    flags = []
    for q in range(13):
        rest = tuple(e for e in E if q not in e)
        x, y, path = h.choose(rest)
        flags.append((18 + x, 18 + y, q, path))
    return min(flags)


def check_cycle(E, g):
    # Independent rank-two tensor moment on each occupied trivalent cycle.
    V = set(range(13)) - {g}
    R = tuple(e for e in E if g not in e)
    C = max(h.cycles(V, R), key=lambda k: (len(k), k))
    i = C[0][0]
    sub = list(h.components(set(sum(C, ())), C))
    assert all(x == 2 for x in Counter(sum(C, ())).values())
    # Additional z factors on the edges incident to the ground.
    powers = Counter()
    for j, e in enumerate(x for x in E if g in x):
        powers[sum(e) - g] += 1 + j

    def val(v, k, b):
        return direct(Q(15, 2), 5, int(v == i), b, k + powers[v])

    want = prod(val(v, 0, 0) for v in V - set(sum(C, ())))
    for W in sub:
        want *= prod(val(v, 2, 0) for v in W) + 15 * prod(val(v, 0, 1) / 15 for v in W)
    actual = 0
    # A residual power one must follow the full cycle at those vertices.
    for mask in range(1 << len(sub)):
        residual = set().union(*(S for k, S in enumerate(sub) if (mask >> k) & 1))
        J = tuple((a, b, int((a, b) in C and a in residual)) for a, b in R)
        angular = h.branch(J, 15)
        actual += angular * prod(
            first(
                powers[v] + (2 if v in sum(C, ()) and v not in residual else 0),
                2 * int(v in residual),
                int(v == i),
            )
            for v in V
        )
    assert actual == want > 0
    return str(want), len(sub)


def run(source):
    raw = source.read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads(Path(__file__).with_name("shift.json").read_bytes())[
            "outputs_sha256"
        ]
    )
    checks = 0
    for n in range(43):
        for b in range(17):
            for d in (0, 1):
                assert first(n, 2 * b, d) == direct(Q(15, 2), 5, d, b, n) > 0
                checks += 1
    triangles = [str(triangle(g)) for g in range(13)]
    assert triangles == ["4"] * 13
    digest = sha256()
    counts = Counter()
    for row in raw.splitlines():
        j, c, m, *_ = json.loads(row)
        E = h.graph(c, m)
        x, y, g, path = profile(E)
        assert x <= 47 and y <= 24
        counts[x, y] += 1
        test = check_cycle(E, g)
        digest.update(json.dumps([j, x, y, g, path, test]).encode() + b"\n")
    assert sum(counts.values()) == 1293
    return dict(
        beta_checks=checks,
        triangle_factors=triangles,
        plans_and_moments=digest.hexdigest(),
        profiles=[[*k, v] for k, v in sorted(counts.items())],
        common_series=12 * sum((1 << y) * n for (x, y), n in counts.items()),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2))
