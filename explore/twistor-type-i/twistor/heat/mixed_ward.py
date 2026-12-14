"""Unrestricted polarizations of the curved box and its two tree corrections."""

from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys
from flint import fmpz_mpoly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "auxiliary"))
from generating import Jet, determinant, plus, z

I = range(3)
ctx = fmpz_mpoly_ctx.get(["v" + str(j) for j in range(76)])
variables = iter(ctx.gens())


def jet():
    x = next(variables)
    d = [next(variables) for i in I]
    h = {ij: next(variables) for ij in combinations_with_replacement(I, 2)}
    return Jet(x, d, [[h[tuple(sorted((i, j)))] for j in I] for i in I])


U, H = [[jet() for i in I] for a in range(2)]
T = jet()
a = [next(variables) for i in I]
p = [next(variables) for i in I]
assert next(variables, None) is None
zero = [0] * 3
q = [1, 0, 0]


def value(c, X):
    # d log(1+c.y) applied to X, through the second jet.
    denominator = Jet(1, [-j for j in c], [[2 * u * v for u in c] for v in c])
    return denominator * plus(Jet(c[i], zero, [zero] * 3) * X[i] for i in I)


def div(X):
    return plus(X[j].diff(j) for j in I)


def delta(X):
    return div(X) - value(q, X) * z(0) - value(q, X)


def action(X, f):
    return plus(X[i] * f.diff(i) for i in I)


def bracket(X, Y):
    return [action(X, y) - action(Y, x) for x, y in zip(X, Y)]


def pair(c, d):
    return determinant(c, d, a)


def correction(X, Y, metric):
    # One ordered placement of a Lie derivative on the disk,
    # and the scalar variation at fixed weighted vector. Twice (4).
    if metric:
        row = [q[j] - 2 * p[j] for j in I]

        def h(V):
            return delta(V) + value(q, V) - value(p, V) - value(p, V)

        def op(V):
            return value(q, V) - value(p, V) - value(p, V)

    else:
        row = [-T.d[j] - q[j] for j in I]

        def h(V):
            return value(q, V)

        def op(V):
            return -action(V, T) - value(q, V)

    scalar = 0 if metric else -pair((delta(X) - action(X, T)).d, h(Y).d)
    lie = pair(op(X).d, h(Y).d) + pair(row, action(X, h(Y)).d)
    insertion = -pair(row, h(bracket(X, Y)).d)
    return scalar, lie, insertion


def assemble(metric):
    s, t, c = correction(U, H, metric)
    u, v, r = correction(H, U, metric)
    assert c == -r
    return s - u, t - v, c


def hessian(X, i, j, c):
    # Second jet after projective recentering. Expand the numerator
    # (1-c.y) (X^i(y/(1-c.y))-y_i c.X(y/(1-c.y))).
    r = sum(c[k] * X[k].x for k in I)
    row = [sum(c[k] * X[k].d[v] for k in I) for v in I]
    return [
        X[i].h[j][b] - (i == j) * (row[b] - c[b] * r) - (i == b) * (row[j] - c[j] * r)
        for b in I
    ]


def box(c):
    return -sum(pair(hessian(U, i, j, c), hessian(H, j, i, c)) for i in I for j in I)


def digest(x):
    t = x.to_dict()
    for k in t:
        assert sum(k[:30]) == sum(k[30:60]) == sum(k[70:73]) == 1
    return dict(
        terms=len(t),
        l1=sum(abs(int(v)) for v in t.values()),
        sha256=sha256(
            "".join(f"{bytes(k).hex()}:{t[k]}\n" for k in sorted(t)).encode()
        ).hexdigest(),
    )


if __name__ == "__main__":
    flat = box(zero)
    curved = box(p)
    hol = assemble(False)
    metric = assemble(True)
    assert not metric[0]
    diff = (
        pair(div(U).d, value(q, H).d)
        - pair(div(H).d, value(q, U).d)
        - 2 * pair(value(q, U).d, value(q, H).d)
    )
    assert sum(hol) == -diff
    assert sum(metric) == diff - 2 * (curved - flat)
    assert 2 * curved + sum(hol) + sum(metric) == 2 * flat
    print(
        json.dumps(
            dict(
                flat=digest(flat),
                curved=digest(curved),
                holomorphic=[digest(x) for x in hol],
                metric=[digest(x) for x in metric[1:]],
                total=digest(2 * (flat - curved)),
            ),
            indent=2,
        )
    )
